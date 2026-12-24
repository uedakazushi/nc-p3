"""The contact quartic, including the two smaller automorphism strata."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_contacts import x, y, z, contact, hesse, reconstruct, simple_branch


class ContactTests(unittest.TestCase):
    def test_flex_reconstruction(self):
        q = y*z+2*x*z+3*x*y
        ell = x-y+4*z
        for k in [0, 2, sp.Rational(-2, 3)]:
            d = contact(k, q, ell)
            self.assertEqual(reconstruct(k, 7*d-z*hesse(k)), (q, ell, sp.Rational(1, 7)))

    def test_zero_initial_pivots(self):
        for q in (2*x*y, -2*x*z+x*y):
            d = contact(0, q, z)
            a, b, scale = reconstruct(0, d)
            self.assertEqual(scale, sp.Rational(1, 4))
            self.assertEqual(contact(0, a, b), d/4)

    def test_scalar_and_involution(self):
        self.assertEqual(reconstruct(0, 0), (0, 0, 1))
        self.assertEqual(reconstruct(0, hesse(0)*x), (0, 0, 1))
        self.assertFalse(simple_branch(0, 0))
        self.assertEqual(reconstruct(0, 27*x*y*z*(x-y)), (0, x-y, 1))
        self.assertFalse(simple_branch(0, 27*x**2*y*z))

    def test_both_obstructions(self):
        with self.assertRaisesRegex(ValueError, 'squares'):
            reconstruct(0, x**3*y)
        with self.assertRaisesRegex(ValueError, 'rank'):
            reconstruct(0, contact(0, x*y, 0)+contact(0, y*z, 0))

    def test_invalid(self):
        for k, q, ell in ((1, 0, 0), (0.1, x*y, x), (0, x*y+1, 0), (2, 0, x**2)):
            with self.assertRaises(ValueError):
                contact(k, q, ell)
        for d in (x**3, 0.1*x**4, x**4+1, x**4*sp.sqrt(2)):
            with self.assertRaises(ValueError):
                reconstruct(2, d)


if __name__ == '__main__':
    unittest.main()
