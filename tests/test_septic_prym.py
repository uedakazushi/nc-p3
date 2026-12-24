"""The four theta cones, branch cut, marked pairs and surface numbers."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from septic_prym import (X, W, Z, a, b, branch, cones, inverse, pairs,
                         q0, q1, surface, t, theta)


class SepticPrymTests(unittest.TestCase):
    def test_tangent_pencil(self):
        self.assertEqual(sp.expand(theta()-q0-t*q1), 0)
        self.assertEqual(sp.expand(cones()-4*(t**3+a*t+b)), 0)

    def test_sections(self):
        pts, _ = branch()
        self.assertEqual(len(set(pts)), 8)
        self.assertEqual(sp.expand(8*inverse(pts[::-1])),
                         8*W**2-42*X*W+29*X**2+42*X*Z+8*Z**2)

    def test_underdetermined(self):
        pts, _ = branch()
        with self.assertRaises(ValueError):
            inverse(pts[:6])

    def test_pairs(self):
        self.assertEqual(pairs(), 4)

    def test_numbers(self):
        self.assertEqual(surface(), (5, 28, 176, 112))


if __name__ == '__main__':
    unittest.main()
