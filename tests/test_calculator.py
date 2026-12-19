"""Numerical and ASE regressions using small deterministic potentials."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
from ase import Atoms
from ase.build import bulk

from pynep.calculate import JointCalculator, NEP


class CalculatorTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "nep.txt"
        self.atoms = bulk("Si", "diamond", a=5.43, cubic=True)
        self.atoms.positions[0] += [0.17, 0.03, -0.04]

    def model(self, version=3, species="Si", shift=None):
        dim, nh = 55, 5
        nt = len(species.split())
        count = (nh * (dim + 2) + int(version == 5)) * (1 if version == 3 else nt)
        rng = np.random.default_rng(41)
        values = rng.uniform(-0.15, 0.15, count + 1 + 242 * nt**2 + dim)
        values[-dim:] = 1.
        if shift is not None:
            idx, delta = shift
            values[idx] += delta
        header = [f"nep{version} {nt} {species}", "cutoff 5 5 80 80", "n_max 10 10",
                  "basis_size 10 10", "l_max 4 0 0", "ANN 5 0"]
        self.path.write_text("\n".join(header + list(map(str, values))) + "\n")
        return NEP(self.path)

    def test_nep5_projection_finite_differences(self):
        for species in ("Si", "Si Ge"):
            atoms = self.atoms.copy()
            if species == "Si Ge":
                atoms.numbers[1::2] = 32
            calc = self.model(5, species)
            b = calc.get_property("B_projection", atoms)
            np.testing.assert_array_equal(calc.get_B_projection_batch([atoms]), b)
            if species == "Si":
                np.testing.assert_allclose(calc.project_descriptors(calc.get_descriptors_batch([atoms])), b,
                                           rtol=1e-12, atol=1e-12)
            for t, symbol in enumerate(species.split()):
                for column, param in [(0, 0), (55, 275), (56, 280)]:
                    idx = 286 * t + param
                    ep, em = [self.model(5, species, (idx, dx)).get_potential_energy(atoms)
                              for dx in (1e-5, -1e-5)]
                    self.assertAlmostEqual(b[atoms.symbols == symbol, column].sum(),
                                           (ep - em) / 2e-5, places=8)

    def test_stress_after_energy(self):
        calc = self.model()
        joint = JointCalculator(calc, self.model())
        joint.get_potential_energy(self.atoms)
        self.assertNotIn("stress", joint.results)
        np.testing.assert_allclose(joint.get_stress(self.atoms), 2 * calc.get_stress(self.atoms))

    def test_vacuum_invariance(self):
        atoms = Atoms("Si2", positions=[[0, 0, 1.2], [0, 0, 10.8]],
                      cell=[12, 12, 12], pbc=[True, True, False])
        calc = self.model()
        np.testing.assert_allclose(calc.get_forces(atoms), 0, atol=1e-14)
        q = calc.get_descriptor(atoms)
        atoms.cell[2] = [1, 2, 24]
        np.testing.assert_allclose(calc.get_descriptors_batch([atoms]), q)
        atoms.set_cell([12, 12, 12])
        atoms.pbc = True
        self.assertGreater(abs(calc.get_forces(atoms)[0, 2]), 1e-5)
        atoms.cell[2] = atoms.cell[1]
        with self.assertRaises(ValueError):
            calc.get_forces(atoms)

    def test_molecule_and_tilted_wire(self):
        atoms = Atoms("Si2", positions=[[0, 0, 0], [0, 0, 2.4]])
        calc = self.model()
        expected = calc.get_forces(atoms)
        atoms.cell[0] = [12, 2, 1]
        atoms.pbc = [True, False, False]
        np.testing.assert_allclose(calc.get_forces(atoms), expected, atol=1e-12)
        atoms.set_cell([22, 22, 22])
        atoms.pbc = True
        np.testing.assert_allclose(calc.get_forces(atoms), expected, atol=1e-12)

    def test_descriptor_gradient_layout(self):
        calc = self.model()
        atoms = self.atoms
        weights = np.random.default_rng(51).normal(size=calc.get_descriptor(atoms).shape)
        forces, _ = calc.get_descriptor_grad(atoms, weights)
        np.testing.assert_array_equal(forces, calc.get_descriptor_grad(atoms, weights.T.ravel())[0])
        def observable(dx):
            frame = atoms.copy()
            frame.positions[0, 0] += dx
            return (calc.get_descriptor(frame) * weights).sum()
        self.assertAlmostEqual(forces[0, 0], (observable(-1e-5) - observable(1e-5)) / 2e-5, places=7)
        with self.assertRaises(ValueError):
            calc.get_descriptor_grad(atoms, weights[:-1])
        with self.assertRaises(ValueError):
            calc.calc.getDescriptorsGrad([1.])

    def test_model_errors_raise(self):
        self.model()
        text = self.path.read_text()
        for old, new in [("nep3", "unknown"), ("n_max", "n_unknown"), ("5 0", "999 0"),
                         ("Si", "Unknown"), ("cutoff 5", "cutoff nan")]:
            self.path.write_text(text.replace(old, new, 1))
            with self.assertRaises(ValueError):
                NEP(self.path)
        self.path.write_text(text.replace("nep3", "nep3_dipole", 1))
        with self.assertRaises(ValueError):
            NEP(self.path).get_potential_energy(self.atoms)

    def test_legacy_carbon(self):
        model = Path(__file__).resolve().parents[1] / "examples" / "C_2022_NEP3.txt"
        atoms = bulk("C", "diamond", a=3.57)
        self.assertTrue(np.isfinite(NEP(model).get_potential_energy(atoms)))
