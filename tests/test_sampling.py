import unittest
from unittest.mock import patch

from ase import Atoms
import numpy as np
from scipy.spatial.distance import cdist

from pynep.mutate import ChangeAtomType, Swap
from pynep.select import FarthestPointSample


def dense_order(candidates, references, metric, **params):
    """Direct full-matrix FPS, with one fixed distance function for every pair."""
    nearest = cdist(candidates, references, metric=metric, **params).min(axis=1)
    pairwise = cdist(candidates, candidates, metric=metric, **params)
    result = []
    for _ in candidates:
        i = int(nearest.argmax())
        result.append(i)
        nearest = np.minimum(nearest, pairwise[:, i])
        nearest[i] = -np.inf
    return result


class SamplingTests(unittest.TestCase):
    def test_independent_calls_and_limits(self):
        points = [[0.], [4.], [8.]]
        sampler = FarthestPointSample(min_distance=10.)
        empty = []
        self.assertEqual(sampler.select(points, empty), [0])
        self.assertEqual(empty, [])
        self.assertEqual(sampler.select(points), sampler.select(points))
        self.assertEqual(sampler.select(points, np.empty((0, 1)), min_distance=0), [0, 2, 1])
        self.assertEqual(sampler.select(points, max_select=0), [])
        self.assertEqual(sampler.select(points, min_select=3, max_select=1), [0])
        self.assertEqual(sampler.select(points, [[0]], min_select=0), [])
        self.assertEqual(sampler.select([]), [])

    def test_duplicate_candidates_and_ties(self):
        points = [[1], [1], [1]]
        sampler = FarthestPointSample()
        self.assertEqual(sampler.select(points, min_select=9), [0, 1, 2])
        self.assertEqual(sampler.select(points, [[1]], min_select=2), [0, 1])
        self.assertEqual(sampler.select(points, min_distance=-1), [0, 1, 2])
        with self.assertRaisesRegex(ValueError, "undefined"):
            FarthestPointSample(metric="cosine").select([[0.], [1.], [2.]], min_select=3)

    def test_metric_arguments_for_seeding_and_updates(self):
        x = np.array([[3., 0.], [2., 2.], [-1., 3.], [-2., -1.]])
        refs = np.zeros((1, 2))
        params = {"p": 1}
        sampler = FarthestPointSample(metric="minkowski", metric_para=params)
        params["p"] = 2
        self.assertEqual(sampler.select(x[:2], refs, max_select=1), [1])
        self.assertEqual(sampler.select(x, refs, min_select=len(x)), dense_order(x, refs, "minkowski", p=1))

        def directional(a, b, *, scale):
            return np.linalg.norm(a - b) * (1 + scale * abs(b[0]))

        fps = FarthestPointSample(metric=directional, metric_para={"scale": 2})
        self.assertEqual(fps.select(x, refs, min_select=len(x)), dense_order(x, refs, directional, scale=2))

    def test_blocking_and_global_metric_parameters(self):
        rng = np.random.default_rng(617)
        x, refs = rng.normal(size=(11, 3)), rng.normal(size=(7, 3))
        points = np.vstack((x, refs))
        with patch("pynep.select._DISTANCE_BLOCK", 3):
            with patch("pynep.select.cdist", wraps=cdist) as calls:
                FarthestPointSample().select(x, refs, max_select=1)
            self.assertGreater(len(calls.call_args_list), 1)
            for args, _ in calls.call_args_list:
                self.assertLessEqual(len(args[0]), 3)
                self.assertLessEqual(len(args[1]), 3)

            cases = [("s", {"V": points.var(axis=0, ddof=1)}),
                     ("mahalanobis", {"VI": np.linalg.inv(np.cov(points.T)).T})]
            for metric, params in cases:
                with self.subTest(metric=metric):
                    expected = dense_order(x, refs, metric, **params)
                    fps = FarthestPointSample(metric=metric)
                    self.assertEqual(fps.select(x, refs, min_select=len(x)), expected)
                    self.assertEqual(fps.metric_para, {})


class MutationTests(unittest.TestCase):
    def setUp(self):
        state = np.random.get_state()
        self.addCleanup(np.random.set_state, state)
        np.random.seed(0)

    def test_covalent_radii_after_species_changes(self):
        atoms = Atoms("HHCs", positions=[[0, 0, 0], [.7, 0, 0], [6, 0, 0]])
        self.assertIsNone(Swap(swap_probability=.01, attempt_number=1).mutate(atoms))
        changed = ChangeAtomType(change_probability=1., attempt_number=1).mutate(atoms)
        self.assertEqual(changed.get_chemical_symbols(), ["H", "H", "H"])
        self.assertEqual(atoms.get_chemical_symbols(), ["H", "H", "Cs"])

    def test_periodic_neighbours_and_custom_species_distances(self):
        atoms = Atoms("HHCs", positions=[[.2, 0, 0], [9.8, 0, 0], [5., 0, 0]], cell=[10]*3, pbc=True)
        cutoffs = {("H", "H"): .1, ("Cs", "Cs"): .1, ("H", "Cs"): 1., ("Cs", "H"): 1.}
        swap = Swap(swap_probability=.01, min_dis_mat=cutoffs, attempt_number=2)
        self.assertIsNone(swap.mutate(atoms))
        change = ChangeAtomType(change_probability=1., min_dis_mat=cutoffs, attempt_number=1)
        self.assertEqual(change.mutate(atoms).get_chemical_symbols(), ["H", "H", "H"])

    def test_accepted_swaps_and_per_atom_change_probability(self):
        atoms = Atoms("HHe", positions=[[0, 0, 0], [4, 0, 0]])
        self.assertEqual(Swap(attempt_number=1).mutate(atoms).get_chemical_symbols(), ["He", "H"])
        for probability, symbols in [(0., ["H", "He"]), (1., ["He", "H"])]:
            mutation = ChangeAtomType(change_probability=probability, attempt_number=1)
            self.assertEqual(mutation.mutate(atoms).get_chemical_symbols(), symbols)
        invalid = Atoms("HHe", positions=[[0, 0, 0], [.01, 0, 0]])
        self.assertIsNone(ChangeAtomType(change_probability=0.).mutate(invalid))


if __name__ == "__main__":
    unittest.main()
