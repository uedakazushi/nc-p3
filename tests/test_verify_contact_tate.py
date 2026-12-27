"""Three-direction quotient and the two exceptional elliptic bases."""

import unittest

from sympy import Rational, expand, symbols

from computations.verify_contact_tate import (
    cubic_residual, division, marked_discriminant,
)


class TestContactTate(unittest.TestCase):
    def test_equation(self):
        self.assertEqual(cubic_residual(), 0)

    def test_mark(self):
        self.assertEqual(marked_discriminant(), (0, 0))

    def test_quotients(self):
        a, b, x = symbols("a b x")
        self.assertEqual(expand(x**2*division(x, 0, b) - 3*x**3*(x**3+4*b)), 0)
        self.assertEqual(expand(x**2*division(x, a, 0) - x**2*(3*x**4+6*a*x**2-a**2)), 0)
        u = x-2*a/3
        q = expand(u**3 + 2*a*u**2 - a**2*u/3)
        self.assertEqual(q, x**3 - 5*a**2*x/3 + 22*a**3/27)
        c, d = Rational(-5, 3), Rational(22, 27)
        self.assertEqual(1728*4*c**3/(4*c**3+27*d**2), 54000)
