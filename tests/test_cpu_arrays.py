"""Array transfers must preserve the public list API and cached native values."""
import numpy as np

from pynep.calculate import NEP
from _nep_fixtures import SyntheticSi


class CpuArrayTests(SyntheticSi):
    def test_cached_results_and_ownership(self):
        calc = NEP(self.model)
        atoms = self.frames[0]
        calc._cpu.set_atoms(atoms)
        native = calc.calc
        arrays = (*native._get_efs_arrays(True), native._get_latent_array())
        getters = (native.getPotentialEnergy, native.getForces, native.getVirials, native.getLatent)
        expected = [getter() for getter in getters]
        for array, reference in zip(arrays, expected):
            self.assertIsInstance(reference, list)
            self.assertEqual(array.dtype, np.float64)
            self.assertTrue(array.flags.owndata)
            np.testing.assert_array_equal(array, reference)

        # Writes to a second set of results must not change the cache or the first set.
        for array in (*native._get_efs_arrays(True), native._get_latent_array()):
            array.fill(np.nan)
        for getter, reference in zip(getters, expected):
            np.testing.assert_array_equal(getter(), reference)
        self.assertIsNone(native._get_efs_arrays(False)[2])
        calc.calculate(self.frames[1], ["energy", "latent", "stress"])
        del getters, native, calc
        for array, reference in zip(arrays, expected):
            np.testing.assert_array_equal(array, reference)

    def test_ase_layout_and_stress_on_demand(self):
        calc = NEP(self.model)
        atoms = self.frames[1]
        calc.calculate(atoms, ["energy", "latent"])
        self.assertNotIn("stress", calc.results)
        native = calc.calc
        np.testing.assert_array_equal(calc.results["energies"], native.getPotentialEnergy())
        np.testing.assert_array_equal(calc.results["forces"].T.ravel(), native.getForces())
        np.testing.assert_array_equal(calc.results["latent"].T.ravel(), native.getLatent())
        v = np.array(native.getVirials()).reshape(3, 3, -1).sum(axis=2)
        stress = -0.5 * (v + v.T) / atoms.get_volume()
        np.testing.assert_array_equal(calc.get_stress(atoms), stress.flat[[0, 4, 8, 5, 2, 1]])

    def test_backend_converts_flat_gradient_weights(self):
        calc = NEP(self.model)
        atoms = self.frames[0]
        weights = np.arange(len(atoms) * calc.calc.info["num_node"], dtype=np.float64)
        expected = calc.get_descriptor_grad(atoms, weights)
        for values in (weights.astype(np.float32), weights.astype(">f8"), weights.astype(int).tolist()):
            with self.subTest(dtype=np.asarray(values).dtype):
                actual = calc._cpu.descriptor_grad(atoms, values)
                for array, reference in zip(actual, expected):
                    np.testing.assert_array_equal(array, reference)

    def test_gradient_arrays_and_strided_weights(self):
        calc = NEP(self.model)
        atoms = self.frames[0]
        calc.get_forces(atoms)
        native = calc.calc
        cached = native.getForces()
        n = len(atoms) * native.info["num_node"]
        weights = np.linspace(-1., 1., n)[::-1]
        expected = native.getDescriptorsGrad(weights.tolist())
        unaligned = np.ndarray(n, dtype=np.float64, buffer=bytearray(weights.nbytes + 1), offset=1)
        unaligned[:] = weights
        arrays = native._get_descriptor_grad_arrays(unaligned)
        for array, reference in zip(arrays, expected):
            self.assertIsInstance(reference, list)
            self.assertEqual(array.dtype, np.float64)
            self.assertTrue(array.flags.owndata)
            np.testing.assert_array_equal(array, reference)
        np.testing.assert_array_equal(native.getForces(), cached)
        with self.assertRaises(ValueError):
            native._get_descriptor_grad_arrays(unaligned[:-1])
        forces, _ = calc.get_descriptor_grad(atoms, weights)
        np.testing.assert_array_equal(forces.T.ravel(), expected[0])
        calc.get_forces(self.frames[1])
        for array, reference in zip(arrays, expected):
            np.testing.assert_array_equal(array, reference)
