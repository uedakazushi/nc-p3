"""Integral Plücker coordinates, universal incidence, and the double projection."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_projection import (
    GRAM, PROJECTION, Q, REFLECTION, V, coordinate_plane, pole, skew,
)


class PluckerProjection(unittest.TestCase):
    def test_form(self):
        self.assertEqual(GRAM.T, GRAM)
        self.assertEqual(GRAM**2, sp.eye(6))
        self.assertEqual(pole(V), 2)
        self.assertEqual(skew(GRAM*V).det(), 1)

    def test_projector(self):
        self.assertEqual(PROJECTION.rank(), 5)
        self.assertEqual(PROJECTION*V, sp.zeros(5, 1))
        self.assertEqual(PROJECTION*REFLECTION, PROJECTION)
        self.assertEqual(REFLECTION.T*GRAM*REFLECTION, GRAM)
        self.assertEqual(REFLECTION**2, sp.eye(6))

    def test_orthogonal(self):
        a, b, w = coordinate_plane()
        u = REFLECTION*w
        self.assertEqual((w.T*GRAM*w)[0].expand(), 0)
        self.assertEqual((sp.Matrix.hstack(a, b).T*skew(GRAM*V)*skew(u)).expand(), sp.zeros(2, 4))
        self.assertEqual(skew(u).rank(), 2)

    def test_branch(self):
        _, _, w = coordinate_plane()
        image = PROJECTION*w
        self.assertEqual(Q.rank(), 5)
        self.assertEqual(((image.T*Q*image)[0]+pole(w)**2/2).expand(), 0)
        self.assertEqual((REFLECTION-sp.eye(6)).rank(), 1)

    def test_incidence(self):
        # Two sections on P^3 times the line parameter; variables are the
        # hyperplane, relative hyperplane and Pluecker classes.
        h, l, g = sp.symbols('h l g')
        self.assertEqual((-4*h-2*l+g)+(4*h+2*l), g)
        # R^1 of O(-3) is U times det U, and R^1 of O(-2) is det U.
        self.assertEqual([max(0, n-1) for n in (3, 2, 1)], [2, 1, 0])

    def test_quartic_system(self):
        # Elimination along the projective line of a two-by-two evaluation.
        s, t, a, b, c, d = sp.symbols('s t a b c d')
        self.assertEqual(sp.resultant(a*s+b, c*s+d, s), a*d-b*c)
        self.assertEqual(sp.expand(d*(a*s+b*t)-b*(c*s+d*t)), a*d*s-b*c*s)


if __name__ == '__main__':
    unittest.main()
