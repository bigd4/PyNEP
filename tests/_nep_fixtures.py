"""Shared deterministic NEP models and geometry for the backend tests."""
from pathlib import Path
import tempfile
import unittest

from ase import Atoms
import numpy as np

from pynep.calculate import NEP


def write_model(path, version, species):
    """Generate an untrained potential with independent weights and positive scales."""
    dim, hidden = 55, 50
    networks = len(species) if version == 4 else 1
    ann = networks * hidden * (dim + 2) + 1
    coefficients = len(species) ** 2 * (11 * 11 + 11 * 11)
    rng = np.random.default_rng(37 + version)
    header = [f"nep{version} {len(species)} {' '.join(species)}", "cutoff 5 5 80 80",
              "n_max 10 10", "basis_size 10 10", "l_max 4 0 0", f"ANN {hidden} 0"]
    values = np.r_[rng.uniform(-0.15, 0.15, ann + coefficients), rng.uniform(0.7, 1.4, dim)]
    path.write_text("\n".join(header + [f"{x:.17g}" for x in values]) + "\n", encoding="utf-8")


class SyntheticSi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.model = Path(tmp.name) / "nep.txt"
        write_model(cls.model, 3, ["Si"])
        a = 5.43
        fcc = np.array([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]])
        primitive = Atoms("Si2", cell=a * fcc, scaled_positions=[[0] * 3, [0.25] * 3], pbc=True)
        sites = np.vstack(([0.0] * 3, fcc))
        cubic = Atoms("Si8", cell=[a] * 3, scaled_positions=np.vstack((sites, sites + 0.25)),
                      pbc=True)
        cls.frames = [primitive, cubic, primitive.repeat((2, 2, 1))]
        rng = np.random.default_rng(19)
        for frame in cls.frames:
            frame.positions += rng.uniform(-0.055, 0.055, frame.positions.shape)

    def check_descriptor_geometry(self, calc):
        a, b = self.frames[:2]
        expected = NEP(self.model).get_potential_energy(b)
        previous = calc.get_potential_energy(a)
        self.assertNotAlmostEqual(previous, expected)
        calc.get_descriptors_batch([b])
        self.assertAlmostEqual(calc.get_potential_energy(), previous)
        calc.get_descriptor(b)
        self.assertAlmostEqual(calc.get_potential_energy(), expected)
        self.assertAlmostEqual(calc.get_potential_energy(b), expected)
        return expected


class CudaSi(SyntheticSi):
    @classmethod
    def setUpClass(cls):
        try:
            import cupy as cp
        except ImportError:
            raise unittest.SkipTest("No CuPy")
        try:
            if not cp.cuda.runtime.getDeviceCount():
                raise unittest.SkipTest("No CUDA GPU")
        except cp.cuda.runtime.CUDARuntimeError as exc:
            raise unittest.SkipTest(str(exc))
        cls.cp = cp
        super().setUpClass()
