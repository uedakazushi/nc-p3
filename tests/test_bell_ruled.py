"""Projective invariance and the two axes of the ruled quartic."""
from unittest import TestCase

from sympy import cancel, symbols

from computations.bell_ruled import A, B, C, D, U, discriminant, join, transport


class BellQuartic(TestCase):
    def test_presentations(self):
        a, b = transport()
        self.assertEqual(a, 1)
        self.assertEqual(cancel(b-1/(U-1)**5), 0)

    def test_join(self):
        x, y = symbols("x y")
        for q in [join(), join(u=2), join(double=True)]:
            self.assertEqual(q, x**2*y**2)

    def test_axes(self):
        for q in [discriminant(), discriminant(2), discriminant(double=True)]:
            for var in [A, B, C, D]:
                self.assertEqual(q.diff(var).subs({A: 0, B: 0}), 0)
                self.assertEqual(q.diff(var).subs({C: 0, D: 0}), 0)
