"""GPUMD labels on ASE frames, one-way conversion and API migration."""
from io import StringIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
import warnings

import numpy as np
from ase import Atoms
from ase.calculators.emt import EMT
from ase.io import read, write

from pynep.io import Proc_block, dump_nep, gpumd_header, load_nep, normalize_gpumd


CONVERTER = Path(__file__).resolve().parents[1] / "tools" / "convert_legacy_nep.py"
FRAME = ('1\nLattice="-2 0 0 0 3 0 0 0 4" Properties=species:S:1:pos:R:3:force:R:3:group:I:1 '
         'energy=2 weight=0.5 virial="-24 12 6 12 -48 3 6 3 -72" pbc="T F T"\n'
         'C 0 1 2 3 4 5 7\n')


def parse(text=FRAME):
    return read(StringIO(text), format="extxyz", parallel=False)


class AseIOTests(unittest.TestCase):
    def test_normalize_and_write_with_ase(self):
        frame = parse()
        self.assertIs(normalize_gpumd(frame), frame)
        calc = frame.calc
        normalize_gpumd(frame)
        self.assertIs(frame.calc, calc)
        self.assertNotIn("force", frame.arrays)
        self.assertEqual(frame.info, {"weight": .5})
        xyz = StringIO()
        write(xyz, frame, format="extxyz")
        for atoms in (frame, parse(xyz.getvalue())):
            np.testing.assert_array_equal(atoms.pbc, [True, False, True])
            np.testing.assert_array_equal(atoms.arrays["group"], [7])
            self.assertEqual(atoms.get_potential_energy(), 2.)
            np.testing.assert_array_equal(atoms.get_forces(), [[3., 4., 5.]])
            np.testing.assert_allclose(atoms.get_stress(), [1., 2., 3., -.125, -.25, -.5])

    def test_standard_frames_unchanged(self):
        a = parse(FRAME.replace(":force:", ":forces:").replace("virial=", "stress="))
        calc = a.calc
        self.assertIs(normalize_gpumd(a).calc, calc)
        bare = Atoms("Si")
        self.assertIsNone(normalize_gpumd(bare).calc)

    def test_alternate_spelling_and_virial_precedence(self):
        text = FRAME.replace("energy=", "Energy=").replace(":force:", ":Force:")
        text = text.replace("virial=", 'stress="1 0 0 0 1 0 0 0 1" Virial=')
        a = normalize_gpumd(parse(text))
        self.assertEqual(a.get_potential_energy(), 2.)
        np.testing.assert_array_equal(a.get_forces(), [[3., 4., 5.]])
        np.testing.assert_allclose(a.get_stress(), [1., 2., 3., -.125, -.25, -.5])
        self.assertEqual(a.info, {"weight": .5})

    def test_mixed_case_structure_headers_before_ase_parses_rows(self):
        text = FRAME.replace("Lattice", "lattice").replace("Properties", "properties")
        text = text.replace("pbc=", "PBC=").replace("-2 0 0 0 3", "-2 0 0 1 3")
        with self.assertRaisesRegex(ValueError, "gpumd_header"):
            normalize_gpumd(parse(text))
        a = read(StringIO(text), format="extxyz", properties_parser=gpumd_header)
        normalize_gpumd(a)
        np.testing.assert_array_equal(a.pbc, [True, False, True])
        np.testing.assert_array_equal(a.cell, [[-2, 0, 0], [1, 3, 0], [0, 0, 4]])
        np.testing.assert_array_equal(a.arrays["group"], [7])
        np.testing.assert_array_equal(a.get_forces(), [[3., 4., 5.]])

    def test_add_force_without_losing_other_results(self):
        a = parse('1\nProperties=species:S:1:pos:R:3:force:R:3:magmoms:R:1 energy=3\n'
                  'Fe 0 0 0 1 2 3 2.2\n')
        normalize_gpumd(a)
        np.testing.assert_allclose(a.get_magnetic_moments(), [2.2])
        np.testing.assert_array_equal(a.get_forces(), [[1., 2., 3.]])
        self.assertNotIn("stress", a.calc.results)

    def test_conflict_or_invalid_volume_does_not_modify_input(self):
        a = parse(FRAME.replace(":force:", ":forces:"))
        a.new_array("force", np.zeros((1, 3)))
        before = a.calc
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            normalize_gpumd(a)
        self.assertIs(a.calc, before)
        self.assertIn("force", a.arrays)
        self.assertIn("virial", a.info)
        a = parse(FRAME.replace("0 0 4", "0 0 0"))
        with self.assertRaisesRegex(ValueError, "volume"):
            normalize_gpumd(a)
        self.assertIn("force", a.arrays)
        self.assertIn("virial", a.info)

    def test_dont_merge_stale_or_model_labels(self):
        a = parse()
        a.positions[0, 0] += .1
        with self.assertRaisesRegex(ValueError, "geometry"):
            normalize_gpumd(a)
        a.calc = EMT()
        with self.assertRaisesRegex(ValueError, "calculator"):
            normalize_gpumd(a)
        self.assertFalse(a.calc.results)

    def test_asymmetric_virial_is_not_silently_reduced(self):
        a = parse(FRAME.replace("-24 12", "-24 18"))
        with self.assertRaisesRegex(ValueError, "asymmetric"):
            normalize_gpumd(a)
        self.assertIn("virial", a.info)
        self.assertIn("force", a.arrays)

    def test_deprecation_once_per_public_call(self):
        with TemporaryDirectory() as folder, warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always", DeprecationWarning)
            path = Path(folder) / "frames.xyz"
            path.write_text(FRAME * 2)
            frames = load_nep(path)
            self.assertEqual(len(frames), 2)
            self.assertEqual(Proc_block(FRAME.splitlines()).info["energy"], 2.)
            dump_nep(path, frames, dvi_virial=True)
            self.assertTrue(path.with_name("has_virial_frames.xyz").exists())
        messages = [w for w in seen if str(w.message).startswith("pynep.io.")]
        self.assertEqual(len(messages), 3)
        for w, name in zip(messages, ("load_nep", "Proc_block", "dump_nep")):
            self.assertIs(w.category, DeprecationWarning)
            self.assertIn(name, str(w.message))
            self.assertEqual(Path(w.filename).name, Path(__file__).name)

    def test_standalone_conversion(self):
        with TemporaryDirectory() as folder:
            src, dst = (Path(folder) / name for name in ("train.in", "train.xyz"))
            src.write_text("2\n1 1\n1 0\n2 -24 -48 -72 12 3 6\n-2 0 0 0 3 0 0 0 4\n"
                           "C 0 0 0 0.123456789123 0 0\n4\n5 0 0 0 5 0 0 0 5\nSi 1 2 3 4 5 6\n")
            cmd = [sys.executable, str(CONVERTER), str(src), str(dst)]
            subprocess.run(cmd, check=True)
            a, b = read(str(dst), index=":", format="extxyz")
            self.assertEqual(a.get_forces()[0, 0], .123456789123)
            np.testing.assert_allclose(a.get_stress(), [1., 2., 3., -.125, -.25, -.5])
            self.assertEqual(b.get_potential_energy(), 4.)
            self.assertNotIn("stress", b.calc.results)
            before = dst.read_bytes()
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertEqual(dst.read_bytes(), before)
            dst.unlink()
            src.write_text("1\n1 0\n2\n")
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertFalse(dst.exists())
