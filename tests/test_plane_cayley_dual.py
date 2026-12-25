"""Verify the secant expression and the two-torsion coordinates on a Kummer surface."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_dual import (
    QUINTIC, CUBIC, t, r, a, b, c, section, cotangent, nu, matrix,
    singular_count, gradient_check, symmetric,
)


class DualTest(unittest.TestCase):
    def test_homogeneous(self):
        self.assertEqual(symmetric(t+r, 3), a*a*b)
        self.assertEqual(symmetric(t**2*r+t*r**2, 4), a*a*b*c)

    def test_discriminant(self):
        q = sum(x*t**i for i, x in enumerate(sp.symbols('q:3')))
        for p in [QUINTIC, t**6+2*t**5-t**4+t**3+3*t-1]:
            B = nu(t).dot(matrix(p, q)*nu(r))
            f = section(p, q).subs({a: 1, b: t+r, c: t*r})
            self.assertEqual((B**2-p*p.subs(t, r)-(t-r)**2*f).expand(), 0)

    def test_nodes_and_branch(self):
        self.assertEqual(singular_count(), 16)
        self.assertTrue(gradient_check(section(QUINTIC, cotangent(QUINTIC, CUBIC)), (a, b, c)))
