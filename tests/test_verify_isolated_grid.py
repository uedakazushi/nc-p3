"""Regression tests for the common elliptic pencils of three categories."""

import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
import verify_isolated_grid as g


class IsolatedGridTests(unittest.TestCase):
    def test_matrix(self):
        self.assertNotEqual(g.reduce_polynomial(g.M.det()), 0)
        f = g.equation()
        self.assertEqual((sp.degree(f, g.x), sp.degree(f, g.v)), (2, 2))

    def test_branch(self):
        f = g.equation()
        dx = sp.discriminant(f, g.v)
        dv = sp.discriminant(f, g.x)
        self.assertEqual(g.reduce_polynomial(dx), 9*(4*g.x**3+1))
        self.assertEqual(g.reduce_polynomial(dv), (9*g.w*(4*g.v**3+1)).expand())

    def test_chord(self):
        self.assertEqual(g.chord(), [0, 0])
        self.assertEqual(g.substitution(), 0)

    def test_paths(self):
        self.assertEqual(g.minors(), [0]*6)

    def test_reversed_translation(self):
        self.assertTrue(any(g.minors(-1)))


if __name__ == "__main__":
    unittest.main()
