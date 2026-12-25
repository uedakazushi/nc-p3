"""Verify the determinant identities used in the geometric monodromy proof."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_monodromy import X, collision, forms, hesse, parameter


class MonodromyTest(unittest.TestCase):
    def test_distinct_duals(self):
        x, y, z = X
        for a, lam in ((sp.Integer(2), sp.Rational(17, 12)),
                       (-sp.Rational(17, 24), sp.Rational(1999, 10404))):
            g, m = hesse(a)
            self.assertEqual(parameter(a), lam)
            self.assertNotEqual(lam**3, 1)
            self.assertEqual(sp.expand(m.det()+a**2*(x**3+y**3+z**3-3*lam*x*y*z)), 0)
            self.assertEqual(m*sp.Matrix(X), 2*g)
        h = hesse()[1].det()
        self.assertEqual(sp.hessian(h, X), -24*hesse(-sp.Rational(17, 24))[1])

    def test_quadratic_terms(self):
        self.assertEqual(forms().rank(), 6)

    def test_collisions(self):
        self.assertEqual(collision(), (0, 0))


if __name__ == '__main__':
    unittest.main()
