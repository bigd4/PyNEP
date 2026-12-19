"""Reuse native energy, force and virial results for identical inputs only."""
import numpy as np

from pynep.calculate import NEP
from _nep_fixtures import SyntheticSi, write_model


class CpuReuseTests(SyntheticSi):
    def test_delayed_stress_reuses_native_results(self):
        atoms = self.frames[0].copy()
        atoms.calc = calc = NEP(self.model)
        energy = atoms.get_potential_energy()
        forces = atoms.get_forces()
        self.assertNotIn("stress", calc.results)

        # Both the array and the original list setter must retain a valid hit.
        calc.get_descriptor(atoms.copy())
        native = calc.calc
        self.assertTrue(native._has_efs)
        native.setAtoms(len(atoms), [0] * len(atoms), atoms.cell.array.T.ravel().tolist(),
                        atoms.positions.T.ravel().tolist())
        self.assertTrue(native._has_efs)
        self.assertNotIn("stress", calc.results)
        calc.results["forces"].fill(np.nan)
        np.testing.assert_array_equal(atoms.get_stress(), NEP(self.model).get_stress(atoms))
        np.testing.assert_array_equal(atoms.get_forces(), forces)
        np.testing.assert_array_equal(native.getForces(), forces.T.ravel())
        self.assertEqual(atoms.get_potential_energy(), energy)

    def test_each_native_input_invalidates_results(self):
        model = self.model.with_name("nep4.txt")
        write_model(model, 4, ["Si", "Ge"])
        calc = NEP(model)
        atoms = self.frames[0]
        mixed, moved, resized = (atoms.copy() for _ in range(3))
        mixed[0].symbol = "Ge"
        moved.positions[0, 0] = np.nextafter(moved.positions[0, 0], np.inf)
        resized.cell[0, 1] *= 1.01
        for changed in (mixed, moved, resized, self.frames[1]):
            calc._cpu.set_atoms(atoms)
            calc.calc.calculate()
            self.assertTrue(calc.calc._has_efs)
            calc._cpu.set_atoms(changed)
            self.assertFalse(calc.calc._has_efs)
            fresh = NEP(model)
            np.testing.assert_array_equal(calc.calc.getForces(), fresh.get_forces(changed).T.ravel())
            np.testing.assert_array_equal(calc.calc.getVirials(), fresh.calc.getVirials())

    def test_batch_switch_and_failed_updates(self):
        calc = NEP(self.model)
        atoms, other = self.frames[:2]
        forces = calc.get_forces(atoms)
        native = calc.calc
        # Rejected input must leave the last successful structure intact.
        with self.assertRaises(ValueError):
            native.setAtoms(1, [-1], [0.] * 9, [0.] * 3)
        self.assertTrue(native._has_efs)
        np.testing.assert_array_equal(native.getForces(), forces.T.ravel())

        # A batch changes the native structure without changing ASE's cache.
        calc.get_descriptors_batch([other])
        self.assertFalse(native._has_efs)
        native.calculate()
        np.testing.assert_array_equal(calc.get_stress(atoms), NEP(self.model).get_stress(atoms))

        bad = atoms.copy()
        bad.positions[1] = bad.positions[0]
        with self.assertRaises(ValueError):
            calc.get_forces(bad)
        self.assertFalse(native._has_efs)
        with self.assertRaises(ValueError):
            native.getVirials()
        np.testing.assert_array_equal(calc.get_forces(atoms), forces)
