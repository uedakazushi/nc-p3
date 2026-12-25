import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_projection import secant, centre, residual, t, r


class ProjectionTest(unittest.TestCase):
    def test_centre(self):
        s = sp.Matrix(2, 2, sp.symbols('s0:4'))
        a = centre(s)
        self.assertEqual(a.det(), s.det())
        self.assertEqual((a*s).applyfunc(sp.expand), centre(sp.eye(2))*s.det())

    def test_tangent(self):
        x, c = secant()
        self.assertEqual(c, centre(sp.eye(2)).reshape(4, 1))
        self.assertEqual((x.diff(t)-x.diff(r)).subs(r, t), c)
        self.assertEqual(c.reshape(2, 2).rank(), 2)

    def test_residual(self):
        self.assertEqual(residual(), (14, 1))
