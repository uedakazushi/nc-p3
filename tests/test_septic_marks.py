"""Genus-five fibers, using the elliptic quartic and the earlier relation test."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_marks import (bielliptic_count, configurations, equations, examples,
                          marks, orbit_sizes, rational_lift, smooth_branch)


class SepticMarkTests(unittest.TestCase):
    def test_marks(self):
        actual = []
        for name, L, Q in examples():
            self.assertTrue(smooth_branch(L, Q), name)
            pairs = marks(L, Q)
            actual.append((bielliptic_count(Q), sum(a.count for a in pairs)))
            # Changing the pencil basis of the squares, the diagonal
            # representative and the overall branch scale changes nothing.
            self.assertEqual(marks(L*sp.Matrix([[2, 1], [0, 3]]),
                                   -5*Q+equations(L)[1]), pairs)
        self.assertEqual(actual, [(1, 1), (1, 3), (1, 3), (2, 0), (1, 4), (3, 4), (5, 12)])

    def test_triangle_keys(self):
        for name, L, Q in examples():
            if name.startswith("triangle"):
                keys = {rational_lift(L, Q, mark).category_key() for mark in marks(L, Q)}
                self.assertEqual(len(keys), 3)

    def test_projective_choices(self):
        result = []
        for points in configurations():
            order, sizes = orbit_sizes(points)
            self.assertEqual(sum(sizes), 15 if len(points) == 5 else 6)
            self.assertTrue(all(order % n == 0 for n in sizes))
            result.append((order, len(sizes)))
        self.assertEqual(result, [(1, 15), (2, 9), (4, 5), (6, 4), (10, 3),
                                  (24, 1), (4, 2), (2, 3), (1, 6)])

    def test_exclusions(self):
        _, L, _ = next(examples())
        self.assertFalse(smooth_branch(L, sp.diag(1, 0, 0, 0)))
        with self.assertRaisesRegex(ValueError, "smooth"):
            marks(sp.ones(4, 2), sp.eye(4))
        with self.assertRaisesRegex(ValueError, "Dependent"):
            orbit_sizes([(0, 1), (1, 0), (1, 1), (2, 1), (-1, 1), (-2, 1)])


if __name__ == "__main__":
    unittest.main()
