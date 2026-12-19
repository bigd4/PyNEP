"""Force calculations after forward-only calls on the same native calculator."""
import numpy as np

from pynep.calculate import NEP
from _nep_fixtures import SyntheticSi


class CpuWorkspaceTests(SyntheticSi):
    def check_efs(self, calc, atoms):
        reference = NEP(self.model)
        for model in (reference, calc):
            model.calculate(atoms, ["energy", "forces", "stress"])
        for key in ("energy", "energies", "forces", "stress"):
            np.testing.assert_array_equal(calc.results[key], reference.results[key])

    def test_first_force_after_forward_only(self):
        small, large = self.frames[:2]
        for key in ("descriptor", "latent", "B_projection"):
            for target in (small, large):
                with self.subTest(property=key, atoms=len(target)):
                    calc = NEP(self.model)
                    calc.calculate(large, [key])
                    self.assertEqual(set(calc.results), {key})
                    self.check_efs(calc, target)

    def test_gradient_after_forward_batch(self):
        small, large = self.frames[:2]
        for target in (small, large):
            with self.subTest(atoms=len(target)):
                calc = NEP(self.model)
                q = calc.get_descriptors_batch([small, large])
                calc.get_B_projection_batch([large])
                weights = np.linspace(-0.3, 0.2, len(target) * q.shape[1])
                expected = NEP(self.model).get_descriptor_grad(target, weights)
                actual = calc.get_descriptor_grad(target, weights)
                for value, reference in zip(actual, expected):
                    np.testing.assert_array_equal(value, reference)
                self.check_efs(calc, large)

    def test_forward_larger_than_existing_force_workspace(self):
        small, large = self.frames[:2]
        calc = NEP(self.model)
        self.check_efs(calc, small)
        keys = ["descriptor", "latent", "B_projection"]
        calc.calculate(large, keys)
        reference = NEP(self.model)
        reference.calculate(large, ["energy", *keys])
        for key in keys:
            np.testing.assert_array_equal(calc.results[key], reference.results[key])
        self.check_efs(calc, large)
