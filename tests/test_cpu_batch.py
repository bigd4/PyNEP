"""In-place CPU projection into the final, atom-major batch allocation."""
import numpy as np

from pynep.calculate import NEP
from _nep_fixtures import SyntheticSi, write_model


class CpuBatchTests(SyntheticSi):
    def test_projection_order_and_ownership(self):
        model = self.model.with_name("nep4.txt")
        write_model(model, 4, ["Si", "Ge"])
        calc = NEP(model)
        mixed = self.frames[1].copy()
        mixed.numbers[1::2] = 32
        frames = [mixed, self.frames[0], self.frames[2]]
        reference = np.vstack([calc.get_property("B_projection", f) for f in frames])
        batch = calc.get_B_projection_batch(iter(frames))
        self.assertTrue(batch.flags.c_contiguous and batch.flags.owndata)
        self.assertEqual(batch.dtype, np.float64)
        single = calc.get_B_projection_batch([mixed])
        np.testing.assert_array_equal(single, reference[:len(mixed)])
        single.fill(np.nan)
        np.testing.assert_array_equal(batch, reference)
        with self.assertRaises(ValueError):
            calc.get_B_projection_batch([])

    def test_projection_writes_only_the_requested_rows(self):
        calc = NEP(self.model)
        atoms = self.frames[0]
        calc.get_descriptor(atoms)
        expected = np.array(calc.calc.getB_projection()).reshape(len(atoms), -1)
        output = np.full((len(atoms) + 2, expected.shape[1]), np.nan)
        calc.calc._projection_into(output[1:-1])
        np.testing.assert_array_equal(output[1:-1], expected)
        self.assertTrue(np.isnan(output[[0, -1]]).all())

    def test_reject_invalid_projection_buffers(self):
        calc = NEP(self.model)
        atoms = self.frames[0]
        calc.get_descriptor(atoms)
        rows = calc.calc.getB_projection_array().reshape(len(atoms), -1)
        write = calc.calc._projection_into
        unaligned = np.ndarray(rows.shape, dtype=rows.dtype,
                               buffer=bytearray(rows.nbytes + 1), offset=1)
        for invalid in (rows.ravel(), rows[:1], rows.reshape(1, -1), np.empty((len(atoms), 1)), unaligned):
            with self.assertRaises(ValueError):
                write(invalid)
        for invalid in (rows.astype(np.float32), rows[:, ::-1], np.asfortranarray(rows)):
            with self.assertRaises(TypeError):
                write(invalid)
        rows.flags.writeable = False
        with self.assertRaises(ValueError):
            write(rows)
