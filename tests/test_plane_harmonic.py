"""Harmonic recognition in an arbitrary frame and degeneration tests."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_harmonic import elliptic, harmonic_points, identify, parameters, reconstruct


class HarmonicTests(unittest.TestCase):
    def test_change(self):
        change = sp.Matrix([[2,3,5],[1,2,4],[3,2,1]])
        self.assertNotEqual(change.det(),0)
        for r,s in [(2,3),(1,-1),(1,3),(-2,2),(1,6)]:
            z = harmonic_points(r,s)
            test = [(j+1)*change*z[j] for j in [5,4,1,3,2,6,0]]
            self.assertEqual(identify(test),parameters(r,s))
            self.assertEqual(identify(test),parameters(-sp.S.One/s,-sp.S.One/r))

    def test_reconstruction(self):
        for p in [(0,0),(0,2),(2,0),(2,3),(sp.Rational(4,3),sp.Rational(4,3))]:
            r,s = [v[1] for v in reconstruct(*p)[-2:]]
            self.assertTrue(all(sp.simplify(i-j)==0 for i,j in zip(p,parameters(r,s))))

    def test_elliptic(self):
        a,b = parameters(2,3)
        lam,h,j = elliptic(a,b)
        self.assertEqual((1-1/h,1-lam/h),(a,b))
        self.assertEqual(elliptic(b,a),(1/lam,h/lam,j))
        self.assertIsNone(elliptic(2,2))
        self.assertEqual(elliptic(0,2).j,1728)

    def test_outside(self):
        self.assertIsNone(identify([[1,i,i**3] for i in range(1,8)]))
        with self.assertRaises(ValueError):
            identify([[1,i,i**2] for i in range(1,8)])
        with self.assertRaises(ValueError):
            harmonic_points(2,sp.Rational(1,2))
        with self.assertRaises(ValueError):
            reconstruct(2,1)
