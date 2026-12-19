"""Native CPU results, projection and compatibility with the ASE calculator."""
from pathlib import Path
import tempfile

import numpy as np

from pynep.calculate import NEP, NepCalculator
from _nep_fixtures import SyntheticSi, write_model


class CpuTest(SyntheticSi):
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

    def test_native_model_metadata(self):
        model = self.model.with_name("nep4.txt")
        write_model(model, 4, ["Si", "Ge"])
        calc = NEP(model)
        self.assertIsInstance(calc.calc, NepCalculator)
        self.assertEqual(calc.type_dict, {"Si": 0, "Ge": 1})
        other = NEP(self.model)
        other.calc, other.type_dict = calc.calc, calc.type_dict
        mixed = self.frames[1].copy()
        mixed[0].symbol = "Ge"
        np.testing.assert_array_equal(other.get_descriptor(mixed), calc.get_descriptor(mixed))

    def test_implicit_energy_after_single_descriptor(self):
        self.check_descriptor_geometry(NEP(self.model))
