import numpy as np
import os, contextlib
from ase.calculators.calculator import (
    Calculator,
    all_changes,
    PropertyNotImplementedError,
)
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
        with open(os.devnull, "w") as devnull:
            with contextlib.redirect_stdout(devnull), contextlib.redirect_stderr(
                devnull
            ):
                self.calc = NepCalculator(model_file)
        self.type_dict = {e: i for i, e in enumerate(self.calc.info["element_list"])}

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

    def _set_cpu_atoms(self, atoms):
        """Embed only nonperiodic directions in a box wider than any interaction."""
        if not len(atoms):
            raise ValueError("Empty structure")
        pbc = atoms.pbc
        cell = atoms.cell.array
        positions = atoms.positions
        if not np.isfinite(cell).all() or not np.isfinite(positions).all():
            raise ValueError("Nonfinite cell or coordinates")
        if pbc.all():
            if abs(np.linalg.det(cell)) <= 1e-12:
                raise ValueError("Singular periodic cell")
        else:
            # Orthogonal vacuum directions cannot be cancelled by adding any
            # periodic translation, even for a skew slab or a tilted wire.
            periodic = cell[pbc]
            if len(periodic) and np.linalg.matrix_rank(periodic) != len(periodic):
                raise ValueError("Dependent periodic vectors")
            axes = np.linalg.qr(periodic.T, mode="complete")[0][:, len(periodic):].T
            extent = np.ptp(positions @ axes.T, axis=0)
            padding = 2 * self.calc.info["radial_cutoff"]
            cell = cell.copy()
            cell[~pbc] = axes * (extent + padding)[:, None]
        types = [self.type_dict[s] for s in atoms.get_chemical_symbols()]
        self.calc.setAtoms_array(types, np.ascontiguousarray(cell.T),
                                 np.ascontiguousarray(positions.T))

    def get_descriptor(self, atoms):
        if self._gpu is not None:
            # Commit the ASE state only after the device call succeeds.
            descriptor = self.get_descriptors_batch([atoms]).get()
            if self.results and self.check_state(atoms):
                self.results.clear()
            Calculator.calculate(self, atoms, None, None)
            return descriptor
        if self.results and self.check_state(atoms):
            self.results.clear()
        Calculator.calculate(self, atoms, None, None)
        self._set_cpu_atoms(atoms)
        return self.calc.getDescriptors_array().reshape(-1, len(atoms)).T

    def get_descriptors_batch(self, frames):
        """Return scaled descriptors in frame/atom order, as NumPy or CuPy rows."""
        if self._gpu is not None:
            return self._gpu.descriptors(frames)
        return self._cpu_rows(frames, False)

    def get_B_projection_batch(self, frames):
        """Return FP64 ANN parameter gradients, one row per atom, on this backend."""
        if self._gpu is not None:
            return self._gpu.gradients(frames)
        return self._cpu_rows(frames, True)

    def _cpu_rows(self, frames, projection):
        frames = tuple(frames)
        if not frames:
            raise ValueError("Expected a nonempty batch")
        count = sum(map(len, frames))
        offset = 0
        for atoms in frames:
            self._set_cpu_atoms(atoms)
            if projection:
                block = self.calc.getB_projection_array().reshape(len(atoms), -1)
            else:
                block = self.calc.getDescriptors_array().reshape(-1, len(atoms)).T
            if offset == 0:
                out = np.empty((count, block.shape[1]), dtype=np.float64)
            out[offset:offset+len(atoms)] = block
            offset += len(atoms)
        return out

    def project_descriptors(self, q, types=None):
        """Compute B for scaled FP64 q. CUDA NEP4 uses zero-based model type IDs."""
        if self._gpu is not None:
            return self._gpu.project(q, types)
        if types is not None:
            raise NotImplementedError("CPU descriptor-only projection is single-element")
        # get_descriptor transposes descriptor-major storage. Check alignment
        # before copying its output into the native projection's row order.
        if isinstance(q, np.ndarray) and q.ndim == 2 and q.dtype == np.float64:
            if not q.flags.aligned:
                raise ValueError("Scaled descriptors must be aligned for double precision")
            if q.flags.f_contiguous and not q.flags.c_contiguous:
                q = np.ascontiguousarray(q)
        return self.calc.getProjectionFromDescriptors_array(q)

    def get_descriptor_grad(self, atoms, df_dq):
        """Accept (N, dim) weights or the legacy flat descriptor-major vector."""
        weights = np.asarray(df_dq, dtype=np.float64)
        shape = (len(atoms), self.calc.info["num_node"])
        if weights.shape == shape:
            weights = weights.T.ravel()
        elif weights.shape != (shape[0] * shape[1],):
            raise ValueError(f"Expected descriptor weights of shape {shape} or a flat vector")
        if self.results and self.check_state(atoms):
            self.results.clear()
        Calculator.calculate(self, atoms, None, None)
        self._set_cpu_atoms(atoms)
        forces, virial = self.calc.getDescriptorsGrad(weights)
        forces = np.array(forces).reshape(3, -1).transpose(1, 0)
        virial = np.array(virial).reshape(3, 3, -1).sum(axis=2)
        stress = -0.5 * (virial + virial.T) / atoms.get_volume()
        stress = stress.flat[[0, 4, 8, 5, 2, 1]]
        return forces, stress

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
        if self._gpu is not None:
            if "descriptor" in properties or "B_projection" in properties:
                q, types = self._gpu._descriptors([atoms])
                if "descriptor" in properties:
                    self.results["descriptor"] = q.get()
                if "B_projection" in properties:
                    self.results["B_projection"] = self._gpu.project(q, types).get()
                properties = [k for k in properties if k not in ("descriptor", "B_projection")]
                if not properties:
                    return
        self._set_cpu_atoms(atoms)
        if any(p in properties for p in ("energy", "energies", "forces", "stress")):
            self.calc.calculate()
            self.results["energy"] = np.sum(self.calc.getPotentialEnergy())
            self.results["energies"] = np.array(self.calc.getPotentialEnergy())
            self.results["forces"] = (
                np.array(self.calc.getForces()).reshape(3, -1).transpose(1, 0)
            )

            if "stress" in properties:
                virial = np.array(self.calc.getVirials()).reshape(3, 3, -1).sum(axis=2)
                if sum(atoms.get_pbc()) > 0:
                    stress = -0.5 * (virial + virial.T) / atoms.get_volume()
                    self.results["stress"] = stress.flat[[0, 4, 8, 5, 2, 1]]
                else:
                    raise PropertyNotImplementedError

        if "descriptor" in properties:
            self.results["descriptor"] = self.calc.getDescriptors_array().reshape(-1, len(atoms)).T

        if "latent" in properties:
            self.results["latent"] = (
                np.array(self.calc.getLatent()).reshape(-1, len(atoms)).transpose(1, 0)
            )

        if "B_projection" in properties:
            self.results["B_projection"] = self.calc.getB_projection_array().reshape(len(atoms), -1)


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
