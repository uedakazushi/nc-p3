"""The inverse formulas for the three-division construction."""

import unittest

from sympy import cancel, expand

from computations.verify_contact_division import quartic


class TestContactDivision(unittest.TestCase):
    def test_finite(self):
        (a, b, c, s), v, q, l = quartic()
        self.assertEqual(expand(v - q**2 - 64*l**3), 0)
        t = -q.coeff(s, 1)/32
        r = -l.subs(s, 0)/a
        n = a*(r - 7*t)
        m = (148*t**2 + 36*a**2*n - q.subs(s, 0))/4
        self.assertEqual(cancel(t), a**3)
        self.assertEqual(cancel(n), b*c)
        self.assertEqual(cancel(m), b**3 + c**3)

    def test_infinity(self):
        (a, b, c, s), v, _, _ = quartic()
        v = v.subs(a, 0)
        self.assertEqual(v.coeff(s, 1), 0)
        beta = v.coeff(s, 2)/2
        self.assertEqual(-beta/4, b**3 + c**3)
        self.assertEqual(expand((beta**2 - v.subs(s, 0))/64), (b*c)**3)
