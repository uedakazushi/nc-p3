import unittest

import sympy as sp
from computations import negative_period_divisors as divisors


class PeriodDivisors(unittest.TestCase):
    def test_equations(self):
        self.assertEqual([sp.cancel(g) for g in divisors.checks()], [0]*13)

    def test_mixed(self):
        p, t = divisors.p, divisors.t
        V, Z, N = divisors.incidence(0, t, p)
        self.assertEqual((V, Z, N), (p**2, p*t*(p+1)/2, t*(p+1)/2))
        self.assertEqual((V.subs(p, -1), N.subs(p, -1)), (1, 0))

    def test_stable(self):
        p, t = divisors.p, divisors.t
        self.assertEqual(divisors.incidence(1, t, p), (p*p, t*p*p, t))

    def test_unit(self):
        p = divisors.p
        self.assertEqual(divisors.incidence(divisors.r, 0, p), (p*p, 0, 0))
