"""Exact checks for the canonical equations of the secant surface."""
from itertools import combinations
import unittest

from sympy import Matrix, Poly, expand, symbols

from computations.verify_septic_secant import euler, pushforward, terms


class TestSecantSurface(unittest.TestCase):
    def test_pushforward(self):
        self.assertEqual(pushforward(), {
            (0, 0, 0, 0): 1,
            (2, 1, 2, -1): 3,
            (3, 1, 4, -1): 1,
            (3, 1, 2, -2): 1,
            (3, 1, 0, -3): 8,
            (4, 1, 2, -3): 3,
            (6, 2, 0, -6): 1,
        })

    def test_canonical_twists(self):
        self.assertEqual(terms(1), {(0, 0, 0): 10, (3, 1, 3): 5, (6, 2, 6): 1})
        self.assertEqual(terms(2), {(0, 0, 0): 50})

    def test_euler_and_duality(self):
        for t in range(-3, 5):
            self.assertEqual(euler(t), 6 + 22 * t * (t - 1))
            self.assertEqual(euler(t), euler(1 - t))

    def test_nonreduced_harmonic_star(self):
        """The star test must detect linear forms with nilpotent coefficients."""
        # The marked meeting in cor:septic-category-meeting has a double
        # line. Take the center (x,y,h,r,s)=(0,0,t,1,2) and directions r=0.
        t, u, v, x, y, h, s = symbols("t u v x y h s")
        X, Y, H, R, S = v*x, v*y, u*t + v*h, u, 2*u + v*s
        net = (X*Y - H**2, R*(X-Y), S*(X+Y))
        matrix = Matrix([[Poly(q, u, v).coeff_monomial(m) for m in (u**2, u*v, v**2)]
                         for q in net])
        minors = {(i, j): expand(matrix.extract(i, j).det())
                  for i in combinations(range(3), 2)
                  for j in combinations(range(3), 2)}

        # Modulo t^2 the star contains a basis over the ring, so its
        # vanishing linear forms are all zero. These points also span
        # the special fiber, ruling out any primitive equation mod t^3.
        basis = Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                        [1, 1, 1, 0], [0, 0, 0, 1]])
        self.assertEqual(basis.det(), 1)
        for row in basis.tolist():
            point = dict(zip((x, y, h, s), row))
            for minor in minors.values():
                value = expand(minor.subs(point))
                self.assertEqual(value.subs(t, 0), 0)
                self.assertEqual(value.coeff(t, 1), 0)

        # Modulo t^3 the center fails the first quadric, and two nonzero
        # polar minors give purely nilpotent linear equations on the star.
        self.assertEqual(matrix[0, 0], -t**2)
        self.assertEqual(minors[(0, 1), (0, 1)], expand(-t**2 * (x-y)))
        self.assertEqual(minors[(0, 2), (0, 1)], expand(-2*t**2 * (x+y)))
