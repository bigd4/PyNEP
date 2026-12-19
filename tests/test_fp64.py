"""Regression tests for the native CPU path and the optional device backend."""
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


class HostTest(SyntheticSi):
    def test_legacy_and_cpu_arrays(self):
        calc = NEP(self.model)
        self.assertEqual(repr(calc), repr(calc))
        q = calc.get_descriptors_batch(self.frames)
        b = calc.get_B_projection_batch(self.frames)
        np.testing.assert_array_equal(q, np.vstack([calc.get_descriptor(f) for f in self.frames]))
        reference = np.vstack([calc.get_property("B_projection", f) for f in self.frames])
        np.testing.assert_array_equal(b, reference)
        np.testing.assert_allclose(calc.project_descriptors(q), b, rtol=2e-13, atol=2e-13)
        self.assertEqual((q.dtype, b.dtype), (np.float64, np.float64))
        with self.assertRaises(ValueError):
            calc.get_descriptors_batch([])
        unaligned = np.ndarray(q.shape, dtype=q.dtype, buffer=bytearray(q.nbytes+1), offset=1)
        with self.assertRaises(ValueError):
            calc.project_descriptors(unaligned)

    def test_project_single_frame_descriptors(self):
        calc = NEP(self.model)
        atoms = self.frames[1]
        q = calc.get_descriptor(atoms)
        expected = calc.get_B_projection_batch([atoms])
        np.testing.assert_allclose(calc.project_descriptors(q), expected, rtol=2e-13, atol=2e-13)
        with self.assertRaises(TypeError):
            calc.project_descriptors(q.astype(np.float32, order="F"))
        unaligned = np.ndarray(q.shape, dtype=q.dtype, order="F",
                               buffer=bytearray(q.nbytes + 1), offset=1)
        with self.assertRaises(ValueError):
            calc.project_descriptors(unaligned)

    def test_model_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "势函数.txt"
            path.write_text("# comment\n\n" + self.model.read_text(encoding="utf-8"), encoding="utf-8")
            calc = NEP(path)
            np.testing.assert_array_equal(calc.get_descriptor(self.frames[0]),
                                          NEP(self.model).get_descriptor(self.frames[0]))
            path.write_text("nep3 1 Si\n")
            with self.assertRaises(ValueError):
                NEP(path)

    def test_batch_result_ownership(self):
        calc = NEP(self.model)
        calc.get_descriptor(self.frames[0])
        q = calc.calc.getDescriptors_array()
        b = calc.calc.getB_projection_array()
        refq, refb = q.copy(), b.copy()
        calc.get_B_projection_batch(self.frames[1:])
        del calc
        np.testing.assert_array_equal(q, refq)
        np.testing.assert_array_equal(b, refb)


class DeviceTest(SyntheticSi):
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

    def test_batch_stream_and_periodic_images(self):
        cp = self.cp
        flipped = self.frames[0].copy()
        flipped.set_cell(flipped.cell.array[[1, 0, 2]])
        frames = [self.frames[2], flipped, self.frames[1], self.frames[0]]
        cpu = NEP(self.model)
        q0 = cpu.get_descriptors_batch(frames)
        b0 = cpu.get_B_projection_batch(frames)
        gpu = NEP(self.model, device="cuda")
        with cp.cuda.Stream(non_blocking=True):
            q = gpu.get_descriptors_batch(iter(frames))
            b = gpu.project_descriptors(q)
            b2 = gpu.get_B_projection_batch(frames)
            self.assertIsInstance(b, cp.ndarray)
            self.assertEqual(q.dtype, cp.float64)
            self.assertEqual(b.dtype, cp.float64)
            np.testing.assert_array_equal(b.get(), b2.get())
            np.testing.assert_allclose(q.get(), q0, atol=2e-12, rtol=2e-12)
            np.testing.assert_allclose(b.get(), b0, atol=2e-12, rtol=2e-12)

    def test_nep4_two_species(self):
        model = self.model.with_name("nep4.txt")
        write_model(model, 4, ["Si", "Ge"])
        frames = [frame.copy() for frame in self.frames]
        for frame in frames:
            frame.numbers[::2] = 32  # Ge
        cpu, gpu = NEP(model), NEP(model, device="cuda")
        type_ids = np.concatenate([f.numbers == 32 for f in frames])
        types = self.cp.asarray(type_ids, dtype=self.cp.int32)
        q = gpu.get_descriptors_batch(frames)
        from_q = gpu.project_descriptors(q, types).get()
        b = cpu.get_B_projection_batch(frames)
        np.testing.assert_allclose(q.get(), cpu.get_descriptors_batch(frames), atol=2e-12, rtol=2e-12)
        np.testing.assert_allclose(from_q, b, atol=2e-12, rtol=2e-12)
        np.testing.assert_array_equal(gpu.get_B_projection_batch(frames).get(), from_q)
        with self.assertRaises(ValueError):
            gpu.project_descriptors(q)

    def test_ase_property_cache(self):
        cpu, gpu = NEP(self.model), NEP(self.model, device="cuda")
        gpu.get_potential_energy(self.frames[0])
        gpu.calculate(self.frames[1], ["B_projection"])
        self.assertNotIn("energy", gpu.results)
        for key in ("energy", "forces", "stress", "descriptor", "B_projection"):
            np.testing.assert_allclose(gpu.get_property(key, self.frames[1]),
                                       cpu.get_property(key, self.frames[1]), atol=2e-12, rtol=2e-12)

    def test_implicit_energy_after_single_descriptor(self):
        a, b = self.frames[:2]
        expected = NEP(self.model).get_potential_energy(b)
        for device in ("cpu", "cuda"):
            with self.subTest(device=device):
                calc = NEP(self.model, device=device)
                previous = calc.get_potential_energy(a)
                self.assertNotAlmostEqual(previous, expected)
                calc.get_descriptors_batch([b])
                self.assertAlmostEqual(calc.get_potential_energy(), previous)
                calc.get_descriptor(b)
                self.assertAlmostEqual(calc.get_potential_energy(), expected)
                self.assertAlmostEqual(calc.get_potential_energy(b), expected)
                if device == "cuda":
                    invalid = a.copy()
                    invalid.pbc = False
                    with self.assertRaises(ValueError):
                        calc.get_descriptor(invalid)
                    self.assertAlmostEqual(calc.get_potential_energy(), expected)

    def test_invalid_batch(self):
        gpu = NEP(self.model, device="cuda")
        for field in ("pbc", "overlap", "type"):
            frame = self.frames[0].copy()
            if field == "pbc":
                frame.pbc = False
            elif field == "type":
                frame[0].symbol = "C"
            else:
                frame.positions[1] = frame.positions[0]
            with self.assertRaises(ValueError):
                gpu.get_descriptors_batch([frame])
        with self.assertRaises(ValueError):
            gpu.project_descriptors(self.cp.zeros((2, 55), dtype=self.cp.float32))


if __name__ == "__main__":
    unittest.main()
