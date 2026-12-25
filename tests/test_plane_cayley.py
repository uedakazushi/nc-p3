"""Trace normalization, changed pole and four-point permutations."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import plane_cayley as pc
from plane_cayley import X, t, x, y, z


class CayleyTests(unittest.TestCase):
    def test_simple_pole(self):
        self.assertEqual(pc.cube(), (8, 3))
        for f in ([x*x, y*y, z*z], [y*y, z*z, 0], [x*x, 2*x*y, 3*x*z], [x*y+z*z, 0, 0]):
            grad = pc.net(f).jacobian(X).subs({x: 0, y: 0, z: 0, t: 1})
            self.assertEqual(grad, sp.eye(3))

    def test_trace(self):
        f = sp.Matrix([y*y, z*z, 0])
        self.assertEqual(pc.centered(f + (x-2*y+3*z)*X), f)
        self.assertTrue(pc.central(f))
        self.assertFalse(pc.central([x*x, y*y, z*z]))

    def test_positive_base(self):
        self.assertEqual(pc.switch(), sp.zeros(3, 1))
        q = x*x + y*z
        f = sp.Matrix([q, 0, 0])
        invol = pc.net(f).subs({x: x-t, t: -t}, simultaneous=True)
        # The plane x,y,z at t=0 is fixed pointwise.
        self.assertEqual(invol.expand(), sp.diag(1, -1, -1)*pc.net(f))

    def test_four_points(self):
        self.assertEqual([pc.affine_orbits((0, 1, a))
                          for a in (3, -1, (1+sp.sqrt(-3))/2)], [3, 2, 1])
