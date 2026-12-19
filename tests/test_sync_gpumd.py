"""Offline tests. Run with python tests/test_sync_gpumd.py."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import sync_gpumd as sync


class SnapshotTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        base = Path(folder.name)
        self.out = base / "gpumd"
        self.lock = base / "gpumd.lock.json"
        self.root = "src/foo/start.cuh"
        self.data = {
            self.root: b'#include "next.cuh"\n#include <cmath>\n',
            "src/foo/next.cuh": b'#include "util/end.cuh"\n',
            "src/util/end.cuh": b'#include "foo/start.cuh"\n',
            **{k: b"license\n" for k in sync.LICENSES},
        }
        self.lock.write_text(json.dumps({
            "commit": "1" * 40, "roots": [self.root],
            "sha256": {k: sync.digest(v) for k, v in self.data.items()}
        }))
        patcher = patch.multiple(sync, BASE=base, OUT=self.out, LOCK=self.lock)
        patcher.start()
        self.addCleanup(patcher.stop)
        network = patch.object(sync, "get", side_effect=self.remote)
        self.get = network.start()
        self.addCleanup(network.stop)

    def remote(self, url):
        if url.endswith("/commits/main"):
            return json.dumps({"sha": "1" * 40}).encode()
        if url.endswith("/git/commits/" + "1" * 40):
            return json.dumps({"sha": "1" * 40, "tree": {"sha": "2" * 40}}).encode()
        if url.endswith("/git/trees/" + "2" * 40 + "?recursive=1"):
            tree = [{"type": "blob", "path": k} for k in self.data]
            return json.dumps({"sha": "2" * 40, "tree": tree + [
                {"type": "blob", "path": "src/unrelated.cu"}]}).encode()
        return self.data[url.split("1" * 40 + "/")[1]]

    def run_cli(self, *args):
        with patch.object(sys, "argv", ["sync_gpumd.py", *args]):
            sync.main()

    def test_includes(self):
        self.assertEqual(sync.resolve("1" * 40, [self.root]), self.data)
        self.data["src/util/end.cuh"] = b'#include "not_found.cuh"\n'
        with self.assertRaisesRegex(ValueError, "Unresolved"):
            sync.resolve("1" * 40, [self.root])

    def test_restore_and_protect(self):
        self.run_cli()
        self.get.reset_mock()
        self.run_cli("--check")
        self.run_cli()
        local = self.out / self.root
        local.write_bytes(b"my changes")
        with self.assertRaisesRegex(ValueError, "Modified"):
            self.run_cli("--update", "master")
        self.assertEqual(local.read_bytes(), b"my changes")
        self.get.assert_not_called()

    def test_bad_download_does_not_install(self):
        self.data[self.root] += b"wrong"
        with self.assertRaisesRegex(ValueError, "Unexpected download"):
            self.run_cli()
        self.assertFalse(self.out.exists())

    def test_new_entry_and_failed_update(self):
        self.run_cli()
        self.run_cli("--update", "main")
        extra = "src/extra.cu"
        self.data[extra] = b'#include "foo/start.cuh"'
        self.run_cli("--add", extra)
        old = self.lock.read_bytes()
        self.assertEqual((self.out / extra).read_bytes(), self.data[extra])
        with self.assertRaisesRegex(ValueError, "Missing upstream"):
            self.run_cli("--add", "src/missing.cuh")
        self.assertEqual(old, self.lock.read_bytes())
        self.run_cli("--check")


if __name__ == "__main__":
    unittest.main()
