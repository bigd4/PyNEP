"""CUDA device handling and source bundle checks for CPU-only installations."""

import hashlib
import json
import unittest

from pynep.backends.cuda import CudaNEP
from pynep.backends.cuda.source import ROOT, cuda_source
from pynep import gpu
from pynep.calculate import NEP
from _nep_fixtures import CudaSi


class CudaSourceTest(unittest.TestCase):
    def test_legacy_imports(self):
        self.assertIs(gpu.CudaNEP, CudaNEP)
        self.assertIs(gpu.cuda_source, cuda_source)
        self.assertIs(gpu._source.cuda_source, cuda_source)

    def test_runtime_sources(self):
        upstream = ROOT / "upstream"
        lock = json.loads((upstream / "gpumd.lock.json").read_text(encoding="utf-8"))
        for name, expected in lock["sha256"].items():
            with self.subTest(name=name):
                content = (upstream / "gpumd" / name).read_bytes()
                self.assertEqual(hashlib.sha256(content).hexdigest(), expected)
        source = cuda_source({"NT": 1})
        self.assertIn("#define NT 1", source)
        self.assertIn("void descriptors(", source)
        self.assertIn("void projection(", source)


class CudaTest(CudaSi):
    def test_descriptor_updates_geometry_only_on_success(self):
        calc = NEP(self.model, device="cuda")
        expected = self.check_descriptor_geometry(calc)
        invalid = self.frames[0].copy()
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
