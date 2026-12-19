"""CUDA host cell reuse and validation at the projection API boundary."""
import unittest
from unittest.mock import patch

import numpy as np

from pynep.backends.cuda.backend import CudaNEP, _pack_cells
from pynep.backends.cuda.model import _model
from pynep.calculate import NEP
from _nep_fixtures import CudaSi, SyntheticSi, write_model


class CudaModelTests(SyntheticSi):
    def _typewise_model(self, factors):
        path = self.model.with_name("typewise.txt")
        text = self.model.read_text()
        path.write_text(text.replace("cutoff 5 5 80 80", f"cutoff 5 5 80 80 {factors}"))
        return path

    def test_typewise_cutoff_is_valid_but_unsupported(self):
        for factors in ("1.5 1.0 0", "0 0 0"):
            with self.subTest(factors=factors):
                path = self._typewise_model(factors)
                NEP(path)  # CPU accepts this model.
                with self.assertRaisesRegex(NotImplementedError, "typewise"):
                    _model(path)

    def test_enabled_typewise_cutoff_requires_positive_angular_factor(self):
        for angular in (0, -1):
            with self.subTest(angular=angular):
                path = self._typewise_model(f"1.5 {angular} 0")
                with self.assertRaisesRegex(ValueError, "angular cutoff factor"):
                    _model(path)

    def test_malformed_cutoffs_and_truncated_models_are_errors(self):
        path = self.model.with_name("invalid.txt")
        text = self.model.read_text()
        for args in ("5 5 80 80 1 1", "5 5 80 80 1 nan 0", "5 5 x 80 1 1 0", "4 5 80 80 1 1 0"):
            with self.subTest(args=args), self.assertRaises(ValueError):
                path.write_text(text.replace("cutoff 5 5 80 80", f"cutoff {args}"))
                _model(path)
        path.write_text(text.replace("cutoff 5 5 80 80", "cutoff 5 5 80 80 1 1 0").rsplit("\n", 2)[0])
        with self.assertRaises(ValueError):
            _model(path)


class CellPreparationTests(unittest.TestCase):
    def test_host_cache_tracks_values_and_frame_layout(self):
        # Only the host packing step is needed, including on CPU-only installs.
        backend = CudaNEP.__new__(CudaNEP)
        backend.rr = 5.0
        backend._cell_cache = None
        cells = np.array([6 * np.eye(3), 7 * np.eye(3)])
        counts = np.array([2, 8], dtype=np.int64)

        def check():
            packed = backend._cell_data(cells, counts)
            for actual, expected in zip(packed, _pack_cells(cells, backend.rr, counts)):
                np.testing.assert_array_equal(actual, expected)
            self.assertIs(backend._cell_data(cells.copy(), counts.copy()), packed)

        check()
        counts[:] = [8, 2]
        check()
        cells[1, 0, 1] = 0.25
        check()
        backend.rr = 2.0
        check()
        for invalid in (0.0, np.nan):
            cells[0, 0, 0] = invalid
            for _ in range(2):
                with self.assertRaises(ValueError):
                    backend._cell_data(cells, counts)
        cells[0, 0, 0] = 6.0
        check()


class CudaPreparationTests(CudaSi):
    def test_projection_validation_and_fresh_inputs_on_cache_hits(self):
        model = self.model.with_name("nep4.txt")
        write_model(model, 4, ["Si", "Ge"])
        cpu, gpu = NEP(model), NEP(model, device="cuda")
        atoms = self.frames[0].copy()
        q = gpu.get_descriptors_batch([atoms])
        for invalid in (-1, 2):
            types = self.cp.asarray([0, invalid], dtype=self.cp.int32)
            with self.assertRaisesRegex(ValueError, "model type indices"):
                gpu.project_descriptors(q, types)

        # Both geometry paths already know the valid model indices. Changing
        # streams, positions and species must only reuse the host cell data.
        with patch.object(gpu._gpu, "project", side_effect=AssertionError("revalidated types")):
            for i in range(2):
                atoms.positions[i, 0] += 0.01
                atoms.numbers[i] = 32
                expected = cpu.get_B_projection_batch([atoms])
                with self.cp.cuda.Stream(non_blocking=True):
                    batch = gpu.get_B_projection_batch([atoms]).get()
                    gpu.calculate(atoms, ["B_projection"])
                np.testing.assert_allclose(batch, expected, rtol=2e-12, atol=2e-12)
                np.testing.assert_array_equal(gpu.results["B_projection"], batch)
