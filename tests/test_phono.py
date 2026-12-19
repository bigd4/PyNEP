"""Small phonon calculations with ASE EMT, without a fitted potential file."""
import os
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock

import numpy as np
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.cell import Cell
from ase.units import kJ, mol


HAVE_PHONOPY = all(find_spec(name) is not None for name in ("phonopy", "spglib"))
if HAVE_PHONOPY:
    from pynep.phono import PhonoCalc, ase2phono, phono2ase


@unittest.skipUnless(HAVE_PHONOPY, "Install phonopy and spglib for phonon tests")
class PhononTests(unittest.TestCase):
    def setUp(self):
        self.atoms = bulk("Al", "fcc", a=4.05)
        self.calc = PhonoCalc(EMT(), dim=(2, 2, 2), mesh=(4, 4, 4), t_max=30)

    def test_mixed_isotopes_survive_primitive_cell_reduction(self):
        atoms = bulk("Al", "fcc", a=4.05, cubic=True)
        atoms.set_masses([27., 27., 29., 29.])
        restored = phono2ase(ase2phono(atoms))
        np.testing.assert_array_equal(restored.numbers, atoms.numbers)
        np.testing.assert_allclose(restored.cell.array, atoms.cell.array)
        np.testing.assert_allclose(restored.positions, atoms.positions)
        np.testing.assert_array_equal(restored.get_masses(), atoms.get_masses())
        self.calc.get_force_constants(atoms)
        np.testing.assert_array_equal(self.calc.phonon.primitive.masses, atoms.get_masses())

    def test_zero_point_energy_scales_with_mass(self):
        energies = []
        for mass in (27., 29.):
            self.atoms.set_masses([mass])
            result = self.calc.calculate(self.atoms, properties=["ZPE"])
            self.assertNotIn("tp_dict", result.info)
            energies.append(result.info["ZPE"])
        self.assertGreater(energies[0], 0)
        self.assertAlmostEqual(energies[0] / energies[1], np.sqrt(29 / 27), places=8)

    @unittest.skipUnless(find_spec("matplotlib"), "Band plotting requires matplotlib")
    def test_complete_calculation(self):
        import yaml

        cwd = Path.cwd()
        with TemporaryDirectory() as directory:
            try:
                os.chdir(directory)
                result = self.calc.calculate(self.atoms)
                self.assertGreater(Path("phono.png").stat().st_size, 0)
            finally:
                os.chdir(cwd)

        self.assertIs(result, self.atoms)
        info = result.info
        self.assertEqual(info["force_constants"].shape, (8, 8, 3, 3))
        self.assertTrue(np.isfinite(info["force_constants"]).all())
        self.assertIn("force_constants", yaml.safe_load(info["phono_info"]))
        bands = info["band_dict"]
        points = Cell(self.calc.phonon.primitive.cell).bandpath().special_points
        for row, label in zip((0, -1), bands["labels_path"][0][:2]):
            np.testing.assert_allclose(bands["qpoints"][0][row], points[label], atol=1e-12)
        self.assertTrue(np.isfinite(bands["frequencies"]).all())
        for key, field in (("dos_dict", "total_dos"), ("pdos_dict", "projected_dos")):
            values = info[key][field]
            self.assertEqual(values.shape[-1], len(info[key]["frequency_points"]))
            self.assertTrue(np.isfinite(values).all())
        thermal = info["tp_dict"]
        np.testing.assert_array_equal(thermal["temperatures"], [0., 10., 20., 30.])
        self.assertAlmostEqual(info["ZPE"], thermal["free_energy"][0] * kJ / mol)

    def test_failure_invalidates_old_results_and_preserves_user_metadata(self):
        self.atoms.info.update(ZPE=42., band_dict={}, label="original")
        self.calc.calc = Mock()
        self.calc.calc.get_forces.side_effect = RuntimeError("force evaluation failed")
        with self.assertRaisesRegex(RuntimeError, "force evaluation failed"):
            self.calc.calculate(self.atoms, properties=["ZPE"])
        self.assertEqual(self.atoms.info, {"label": "original"})
        self.assertIsNone(self.calc.phonon)

    def test_nonfinite_forces_are_rejected(self):
        self.calc.calc = Mock()
        self.calc.calc.get_forces.return_value = np.full((8, 3), np.nan)
        with self.assertRaisesRegex(ValueError, "finite forces"):
            self.calc.calculate(self.atoms, properties=[])
        self.assertNotIn("force_constants", self.atoms.info)


if __name__ == "__main__":
    unittest.main()
