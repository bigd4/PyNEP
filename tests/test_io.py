import tempfile
import unittest
import warnings
from pathlib import Path
from unittest.mock import patch

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import read, write

from pynep.io import dump_nep, load_nep


class NEPIOTests(unittest.TestCase):
    def setUp(self):
        # The public warnings are checked separately in test_ase_io.
        capture = warnings.catch_warnings()
        capture.__enter__()
        self.addCleanup(capture.__exit__, None, None, None)
        warnings.filterwarnings("ignore", r"pynep\.io\.", DeprecationWarning)
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "frames.xyz"

    def frame(self, energy=-1.012345678901234, stress=None):
        atoms = Atoms("SiH", positions=[[0, 0, 0], [0.12345678901234568, 1, 2]],
                      cell=[[-3., 0, 0], [.25, 4., 0], [1., 2., 5.]], pbc=True)
        forces = [[.12345678901234568, 1e-14, 0], [.2, 0, .3]]
        atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces, stress=stress)
        return atoms

    def test_double_precision_and_signed_cell_round_trip(self):
        atoms = self.frame(stress=[1., 2., 3., 4., 5., 6.])
        for ftype in ("exyz", "nep"):
            with self.subTest(ftype=ftype):
                dump_nep(self.path, [atoms], ftype=ftype)
                result, = load_nep(self.path, ftype=ftype)
                np.testing.assert_array_equal(result.positions, atoms.positions)
                np.testing.assert_array_equal(result.cell, atoms.cell)
                np.testing.assert_array_equal(result.get_forces(), atoms.get_forces())
                np.testing.assert_allclose(result.get_stress(), atoms.get_stress(), rtol=1e-15)
                self.assertEqual(result.get_potential_energy(), atoms.get_potential_energy())
                self.assertEqual(atoms.info, {})

    def test_ase_stress_partial_pbc_and_metadata(self):
        atoms = self.frame(stress=[1., 2., 3., 4., 5., 6.])
        atoms.pbc = [True, False, True]
        atoms.calc = SinglePointCalculator(atoms, energy=1., forces=np.zeros((2, 3)),
                                           stress=[1., 2., 3., 4., 5., 6.])
        atoms.info["weight"] = 0.5
        atoms.new_array("group", np.array([10, 20]))
        write(self.path, atoms, format="extxyz")
        lines = self.path.read_text().splitlines()
        lines[1] += ' config_type="user slab"'
        self.path.write_text("\n".join(lines) + "\n")
        loaded, = load_nep(self.path)
        np.testing.assert_array_equal(loaded.pbc, atoms.pbc)
        np.testing.assert_array_equal(loaded.get_stress(), atoms.get_stress())
        dump_nep(self.path, [loaded])
        self.assertNotIn("_pynep_reference_geometry", self.path.read_text())
        exported = read(self.path, format="extxyz")
        np.testing.assert_array_equal(exported.pbc, atoms.pbc)
        np.testing.assert_array_equal(exported.get_forces(), atoms.get_forces())
        np.testing.assert_array_equal(exported.arrays["group"], [10, 20])
        self.assertEqual(exported.info["config_type"], "user slab")
        self.assertEqual(exported.info["weight"], 0.5)
        with self.assertRaisesRegex(ValueError, "PBC"):
            dump_nep(self.path, [loaded], ftype="nep")

    def test_gpumd_keys_virial_precedence_and_optional_forces(self):
        self.path.write_text(
            '1\nlattice="2 0 0 0 3 0 0 0 4" properties=species:S:1:pos:R:3 '
            'Energy=3 Virial="24 0 0 0 48 0 0 0 72" stress="9 0 0 0 9 0 0 0 9"\nH 0 0 0\n')
        result, = load_nep(self.path)
        np.testing.assert_array_equal(result.pbc, [True] * 3)
        np.testing.assert_allclose(result.get_stress(), [-1., -2., -3., 0, 0, 0])
        self.assertNotIn("forces", result.calc.results)
        self.assertEqual(result.info["energy"], 3.)
        dump_nep(self.path, [result])
        reread, = load_nep(self.path)
        self.assertNotIn("forces", reread.calc.results)

    def test_each_rank_parses_its_own_frames(self):
        self.path.write_text("1\nenergy=2\nHe 0 0 0\n1\nenergy=3\nLi 1 0 0\n")
        with patch("ase.parallel.world", size=2, rank=1), \
                patch("ase.parallel.broadcast", side_effect=AssertionError("Unexpected broadcast")):
            frames = load_nep(self.path)
        self.assertEqual([a[0].symbol for a in frames], ["He", "Li"])
        self.assertEqual([a.get_potential_energy() for a in frames], [2., 3.])

    def test_reference_labels_and_changed_coordinates(self):
        atoms = self.frame()
        dump_nep(self.path, [atoms])
        old = self.path.read_bytes()
        loaded, = load_nep(self.path)
        copied = loaded.copy()
        copied.positions[1, 2] += 0.5
        with self.assertRaisesRegex(ValueError, "different geometry"):
            dump_nep(self.path, [copied])
        loaded.calc = SinglePointCalculator(loaded, energy=7., forces=np.zeros((2, 3)))
        dump_nep(self.path, [loaded])
        self.assertEqual(load_nep(self.path)[0].get_potential_energy(), atoms.get_potential_energy())
        loaded.positions[0, 0] = 0.25
        with self.assertRaisesRegex(ValueError, "different geometry"):
            dump_nep(self.path, [loaded])
        loaded.calc = SinglePointCalculator(loaded, energy=8., forces=np.ones((2, 3)))
        dump_nep(self.path, [loaded])
        self.assertEqual(load_nep(self.path)[0].get_potential_energy(), 8.)
        self.assertNotEqual(self.path.read_bytes(), old)

    def test_calculator_replaces_untracked_force_and_virial(self):
        self.path.write_text(
            '1\nLattice="4 0 0 0 4 0 0 0 4" Properties=species:S:1:pos:R:3:force:R:3 '
            'energy=1 virial="-64 0 0 0 0 0 0 0 0"\nH 1 0 0 2 0 0\n')
        atoms = read(self.path, format="extxyz")
        atoms.positions[0, 0] += 1.
        atoms.calc = SinglePointCalculator(atoms, energy=10., forces=[[20., 0., 0.]],
                                           stress=[8., 0., 0., 0., 0., 0.])
        for ftype in ("exyz", "nep"):
            with self.subTest(ftype=ftype):
                dump_nep(self.path, [atoms], ftype=ftype)
                result, = load_nep(self.path, ftype=ftype)
                self.assertEqual(result.get_potential_energy(), 10.)
                np.testing.assert_array_equal(result.get_forces(), atoms.get_forces())
                np.testing.assert_allclose(result.get_stress(), atoms.get_stress())

    def test_reference_labels_are_not_backfilled_from_predictions(self):
        source = self.frame(energy=1.)
        dump_nep(self.path, [source])
        atoms, = load_nep(self.path)
        atoms.calc = SinglePointCalculator(atoms, energy=10., forces=np.ones((2, 3)),
                                           stress=np.ones(6))
        with patch.object(atoms.calc, "get_property", side_effect=AssertionError):
            dump_nep(self.path, [atoms], dvi_virial=True)
        self.assertEqual(load_nep(self.path.with_name("has_virial_frames.xyz")), [])
        saved, = load_nep(self.path.with_name("no_virial_frames.xyz"))
        self.assertEqual(saved.get_potential_energy(), 1.)
        np.testing.assert_array_equal(saved.get_forces(), source.get_forces())
        self.assertNotIn("stress", saved.calc.results)

        atoms.positions[0, 0] += 1.
        atoms.calc = SinglePointCalculator(atoms, energy=5.)
        dump_nep(self.path, [atoms])
        saved, = load_nep(self.path)
        self.assertEqual(set(saved.calc.results), {"energy"})
        self.assertEqual(saved.get_potential_energy(), 5.)
        with self.assertRaisesRegex(ValueError, "force"):
            dump_nep(self.path, [atoms], ftype="nep")

    def test_untracked_virial_does_not_fill_missing_stress(self):
        atoms = self.frame()
        atoms.info["virial"] = np.eye(3)
        with self.assertWarnsRegex(UserWarning, "untracked stress"):
            dump_nep(self.path, [atoms])
        saved, = load_nep(self.path)
        self.assertNotIn("stress", saved.calc.results)
        self.assertIn("virial", atoms.info)

    def test_mixed_case_gpumd_labels_follow_frame_source(self):
        self.path.write_text(
            '1\nLattice="4 0 0 0 4 0 0 0 4" Energy=1 Virial="-64 0 0 0 -64 0 0 0 -64"\n'
            'H 1 0 0\n')
        atoms = read(self.path, format="extxyz")
        atoms.calc = None
        dump_nep(self.path, [atoms])
        saved, = load_nep(self.path)
        self.assertEqual(saved.get_potential_energy(), 1.)
        np.testing.assert_allclose(saved.get_stress(), [1., 1., 1., 0., 0., 0.])

        atoms.positions[0, 0] += 1.
        atoms.calc = SinglePointCalculator(atoms, energy=10., forces=[[20., 0., 0.]])
        with self.assertWarnsRegex(UserWarning, "untracked stress"):
            dump_nep(self.path, [atoms])
        self.assertNotIn("Energy=", self.path.read_text())
        saved, = load_nep(self.path)
        self.assertEqual(saved.get_potential_energy(), 10.)
        self.assertNotIn("stress", saved.calc.results)

    def test_auxiliary_results_do_not_select_reference_labels(self):
        self.path.write_text("1\nProperties=species:S:1:pos:R:3:charge:R:1\nH 0 0 0 0.1\n")
        atoms, = load_nep(self.path)
        atoms.calc = SinglePointCalculator(atoms, energy=10., forces=[[20., 0., 0.]])
        dump_nep(self.path, [atoms])
        saved, = load_nep(self.path)
        self.assertEqual(saved.get_potential_energy(), 10.)
        np.testing.assert_array_equal(saved.get_forces(), atoms.get_forces())

    def test_split_order_and_failed_export_preserve_outputs(self):
        frames = [self.frame(1.), self.frame(2., stress=np.zeros(6)), self.frame(3.)]
        dump_nep(self.path, iter(frames))
        self.assertEqual([a.info["energy"] for a in load_nep(self.path)], [1, 2, 3])
        dump_nep(self.path, iter(frames), dvi_virial=True)
        has = self.path.with_name("has_virial_frames.xyz")
        missing = self.path.with_name("no_virial_frames.xyz")
        self.assertEqual([a.info["energy"] for a in load_nep(has)], [2])
        self.assertEqual([a.info["energy"] for a in load_nep(missing)], [1, 3])
        before = [p.read_bytes() for p in (self.path, has, missing)]
        bad = self.frame()
        bad.positions[0, 0] = 1.
        for ftype, split in (("nep", False), ("exyz", False), ("exyz", True)):
            with self.subTest(ftype=ftype, split=split), self.assertRaises(ValueError):
                dump_nep(self.path, [frames[0], bad], ftype=ftype, dvi_virial=split)
        self.assertEqual(before, [p.read_bytes() for p in (self.path, has, missing)])
        import os
        replace = os.replace

        def fail_second(source, target):
            if target == missing:
                raise PermissionError("second target busy")
            replace(source, target)

        with patch("pynep._legacy_io.os.replace", side_effect=fail_second), self.assertRaises(PermissionError):
            dump_nep(self.path, [], dvi_virial=True)
        self.assertEqual(before, [p.read_bytes() for p in (self.path, has, missing)])

    def test_bad_input_reports_an_error(self):
        self.path.write_text('1\nLattice="1 0 0 0 1 0 0 0 1" Properties=species:S:1:pos:R:3\n')
        with self.assertRaises(ValueError):
            load_nep(self.path)
        self.path.write_text('1\nLattice="0 0 0 0 0 0 0 0 0" virial="0 0 0 0 0 0 0 0 0"\nH 0 0 0\n')
        with self.assertRaisesRegex(ValueError, "nonzero cell volume"):
            load_nep(self.path)
        with self.assertRaises(ValueError):
            dump_nep(self.path, [], ftype="unknown")


if __name__ == "__main__":
    unittest.main()
