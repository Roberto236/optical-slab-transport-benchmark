import unittest

import numpy as np

from slab_transport.solver import deterministic, refinement, walk


class RefinementTests(unittest.TestCase):
    def test_collision_balance(self):
        rows = refinement(3.0, 1.0, 0.75)
        for row in rows:
            self.assertAlmostEqual(row["absorbed"], 0.25 * row["expected_collisions"])
            self.assertAlmostEqual(row["left_exit"], row["right_exit"])
            self.assertLess(row["closure_error"], 1e-12)
        self.assertLess(rows[-1]["max_change"], rows[1]["max_change"])

    def test_optical_depth_invariance(self):
        a = deterministic(4, 31, 1, 0.8)
        b = deterministic(2, 31, 2, 0.8)
        np.testing.assert_allclose(a[2], b[2])

    def test_independent_walk(self):
        _, _, grid, _ = deterministic(3, 121, 1, 0.75)
        sample, lo, hi = walk(3, 1, 0.75, 50000, 194)
        np.testing.assert_allclose(sample, grid, atol=0.01)
        self.assertTrue(np.all((lo <= sample) & (sample <= hi)))

    def test_invalid_grids(self):
        for counts in ([15], [31, 15], [15, 16]):
            with self.assertRaises(ValueError):
                refinement(3, 1, 0.4, counts)
