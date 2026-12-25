"""The Klein quartic and all twenty-eight polar lines, the latter modulo 29."""

from itertools import combinations
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import plane_cayley_theta as ct


class KleinTests(unittest.TestCase):
    def test_vertex(self):
        self.assertEqual(sp.expand(ct.M.det()+4*ct.KLEIN), 0)
        self.assertEqual((ct.M*ct.VERTEX).applyfunc(sp.expand), sp.Matrix([0, 0, 0, ct.KLEIN]))

    def test_points(self):
        pts = ct.octad()
        self.assertEqual(len(pts), 8)
        for x, y, z, t in pts:
            self.assertEqual([(x*t-y*y) % 29, (y*t-z*z) % 29, (z*t-x*x) % 29], [0]*3)
        for frame in combinations(pts, 4):
            self.assertNotEqual(sp.Matrix(frame).det() % 29, 0)

    def test_polar(self):
        self.assertEqual(len(set(ct.lines().values())), 28)
        self.assertTrue(all(ct.split_contacts(row) for row in ct.lines().values()))

    def test_project(self):
        pts = ct.octad()
        for j in range(1, 8):
            x, y, z, _ = pts[j]
            self.assertEqual(ct.lines()[0, j], (1, y*pow(x, -1, 29) % 29,
                                                z*pow(x, -1, 29) % 29))
