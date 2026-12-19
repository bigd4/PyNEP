"""Verify the CUDA source bundle even on CPU-only installations."""

import hashlib
import json
import unittest

from pynep.backends.cuda import CudaNEP
from pynep.backends.cuda.source import ROOT, cuda_source
from pynep import gpu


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
