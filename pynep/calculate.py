"""ASE calculators for NEP models."""

import os

import numpy as np
from ase.calculators.calculator import Calculator, all_changes

from .backends.cpu import CpuNEP

# Preserve imports used by callers of the original calculator module.
from ase.calculators.calculator import PropertyNotImplementedError
from .nep import NepCalculator


class NEP(Calculator):
    """ASE calculator for NEP (see https://github.com/brucefan1983/GPUMD)
    supported properties: energy, forces, stress, descriptor, latent descriptor

    Examples:

    Use C_2022_NEP3.txt to calculate properties of diamond
    (from https://github.com/brucefan1983/GPUMD/tree/master/potentials/nepCalculate)

    energy, forces and stress:

    >>> calc = NEP('C_2022_NEP3.txt')
    >>> atoms = bulk('C', 'diamond', cubic=True)
    >>> atoms.set_calculator(calc)
    >>> energy = atoms.get_potential_energy()
    >>> forces = atoms.get_forces()
    >>> stress = atoms.get_stress()

    descriptor and latent descriptor:

    >>> des = calc.get_property('descriptor', atoms)
    >>> lat = calc.get_property('latent', atoms)
    """

    implemented_properties = [
        "energy",
        "energies",
        "forces",
        "stress",
        "descriptor",
        "latent",
        "B_projection",
    ]

    def __init__(self, model_file="nep.txt", *, device="cpu", **kwargs) -> None:
        """Initialize calculator

        Args:
            model_file (str, optional): filename of nep model. Defaults to "nep.txt".
            device: "cpu" (default), or "cuda" for FP64 descriptors and B_projection.
                The ASE energy, stress and force methods continue using the CPU.
        """
        Calculator.__init__(self, **kwargs)
        if device not in ("cpu", "cuda"):
            raise ValueError("device must be 'cpu' or 'cuda'")
        self.device = device
        self._gpu = None
        model_file = os.fspath(model_file)
        if device == "cuda":
            from .backends.cuda import CudaNEP
            self._gpu = CudaNEP(model_file)
        # Energy, forces, stress, latent and coordinate gradients always use CPU.
        self._cpu = CpuNEP(model_file)
        self._backend = self._gpu if self._gpu is not None else self._cpu

    # Keep existing scripts that access or replace these attributes in sync
    # with the backend that actually uses them.
    @property
    def calc(self):
        return self._cpu.calc

    @calc.setter
    def calc(self, value):
        self._cpu.calc = value

    @property
    def type_dict(self):
        return self._cpu.type_dict

    @type_dict.setter
    def type_dict(self, value):
        self._cpu.type_dict = value

    def __repr__(self):
        info = dict(self.calc.info)
        ret = "NEP {} calculator with {} symbols: ".format(
            info["version"], len(self.type_dict)
        )
        info.pop("version")
        for key in self.type_dict:
            ret += key + " "
        ret += "\n" + "-" * 30
        for key, value in info.items():
            ret += "\n  {}: {}".format(key.ljust(20, " "), value)
        ret += "\n" + "-" * 30 + "\n"
        return ret

    def _prepare(self, atoms, properties=None, system_changes=None):
        if self.results and self.check_state(atoms):
            self.results.clear()
        Calculator.calculate(self, atoms, properties, system_changes)

    def get_descriptor(self, atoms):
        # Failed device calls must leave the previous ASE geometry intact.
        if self._gpu is not None:
            descriptor = self._gpu.descriptor(atoms)
            self._prepare(atoms)
            return descriptor
        self._prepare(atoms)
        return self._cpu.descriptor(atoms)

    def get_descriptors_batch(self, frames):
        """Return scaled descriptors in frame/atom order, as NumPy or CuPy rows."""
        return self._backend.descriptors(frames)

    def get_B_projection_batch(self, frames):
        """Return FP64 ANN parameter gradients, one row per atom, on this backend."""
        return self._backend.gradients(frames)

    def project_descriptors(self, q, types=None):
        """Compute B for scaled FP64 q. CUDA NEP4 uses zero-based model type IDs."""
        return self._backend.project(q, types)

    def get_descriptor_grad(self, atoms, df_dq):
        """Accept (N, dim) weights or the legacy flat descriptor-major vector."""
        weights = self._cpu.descriptor_weights(atoms, df_dq)
        self._prepare(atoms)
        return self._cpu.descriptor_grad(atoms, weights)

    def calculate(
        self,
        atoms=None,
        properties=None,
        system_changes=all_changes,
    ):
        if properties is None:
            properties = self.implemented_properties

        if atoms is None:
            atoms = self.atoms
        self._prepare(atoms, properties, system_changes)

        if self._gpu is not None:
            accelerated = ("descriptor", "B_projection")
            if any(key in properties for key in accelerated):
                self._gpu.evaluate(atoms, properties, self.results)
                properties = [key for key in properties if key not in accelerated]
                if not properties:
                    return
        self._cpu.evaluate(atoms, properties, self.results)


class JointCalculator(Calculator):
    implemented_properties = [
        "energy",
        "forces",
        "stress",
    ]

    def __init__(self, *args, **kwargs) -> None:
        Calculator.__init__(self, **kwargs)
        self.calc_list = args

    def calculate(
        self,
        atoms=None,
        properties=None,
        system_changes=all_changes,
    ):
        if properties is None:
            properties = self.implemented_properties

        if atoms is None:
            atoms = self.atoms
        if self.results and self.check_state(atoms):
            self.results.clear()
        Calculator.calculate(self, atoms, properties, system_changes)

        results = {"energy": 0.0, "forces": np.zeros((len(atoms), 3))}
        if "stress" in properties:
            results["stress"] = np.zeros(6)
        for calc in self.calc_list:
            results["energy"] += calc.get_potential_energy(self.atoms)
            results["forces"] += calc.get_forces(self.atoms)
            if "stress" in properties:
                results["stress"] += calc.get_stress(self.atoms)
        self.results.update(results)
