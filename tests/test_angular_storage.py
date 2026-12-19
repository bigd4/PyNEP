"""Check packed angular channels against derivatives of the forward pass."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
from ase import Atoms

from pynep.calculate import NEP


class AngularStorageTest(unittest.TestCase):
    def model(self, order, four, five):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = Path(tmp.name) / "nep.txt"
        # Three channels make a wrong stride visible even at the lowest orders.
        dim = 3 + 3 * (order + bool(four) + bool(five))
        rng = np.random.default_rng(82)
        header = ["nep3 1 Si", "cutoff 5 4 80 80", "n_max 2 2", "basis_size 3 3",
                  f"l_max {order} {four} {five}", "ANN 5 0"]
        values = np.r_[rng.uniform(-0.3, 0.3, 5 * (dim + 2) + 1 + 2 * 3 * 4),
                       rng.uniform(0.7, 1.3, dim)]
        path.write_text("\n".join(header + list(map(str, values))) + "\n")
        return NEP(path)

    def test_angular_order_and_higher_body_terms(self):
        atoms = Atoms("Si4", positions=[[0, 0, 0], [2.1, 0.3, 0.1], [0.2, 2.3, 0.4],
                                       [0.5, 0.3, 2.2]], cell=[8, 9, 10], pbc=True)
        cases = [(order, 0, 0) for order in range(9)] + [(2, 2, 0), (2, 2, 1), (8, 2, 1)]
        for order, four, five in cases:
            with self.subTest(order=order, four=four, five=five):
                calc = self.model(order, four, five)
                weights = np.random.default_rng(13).normal(size=calc.get_descriptor(atoms).shape)
                force = calc.get_forces(atoms)
                grad_force, _ = calc.get_descriptor_grad(atoms, weights)
                h = 1e-5
                values = []
                for dx in (-h, h):
                    moved = atoms.copy()
                    moved.positions[1, 0] += dx
                    values.append([calc.get_potential_energy(moved),
                                   (weights * calc.get_descriptor(moved)).sum()])
                expected = (np.array(values[0]) - values[1]) / (2 * h)
                np.testing.assert_allclose([force[1, 0], grad_force[1, 0]], expected,
                                           atol=1e-8, rtol=1e-6)
