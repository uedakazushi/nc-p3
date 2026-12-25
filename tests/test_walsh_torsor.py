"""A second calculation with the incidence and normalized Poincare bundle."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_torsor import (
    degree_shift, incidence_intersection, intertwiner_rank_pairs,
    normalized_direct_image, torsors,
)


class Torsors(unittest.TestCase):
    def test_incidence(self):
        h, l, x, y = sp.symbols('h l x y')
        mixed = sp.Poly((x*h+y*l)**4*(8*h**2+4*h*l+l**2), h, l)
        self.assertEqual(mixed.coeff_monomial(h**3*l**3), incidence_intersection(x, y))

    def test_fiber_degrees(self):
        t = sp.Symbol('t')
        self.assertEqual(incidence_intersection(t, 1).expand().coeff(t), 32)
        self.assertEqual(incidence_intersection(1, t).expand().coeff(t), 4)
        self.assertEqual(incidence_intersection(1, 1), 60)

    def test_intertwiner(self):
        self.assertEqual(list(intertwiner_rank_pairs(4)), [(0, 0), (4, 4)])

    def test_poincare(self):
        g = sp.Matrix([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
        d = sp.Symbol('d')
        for sign in (-1, 1):
            c = sp.Matrix([4-sign, d-sign, sign])
            self.assertEqual((c.T*g*c)[0].expand()/2, normalized_direct_image(4, d, sign))

    def test_ratio(self):
        self.assertEqual(degree_shift(), 1)

    def test_exchange(self):
        for order, e, switched, triple, twice in torsors():
            self.assertEqual((2*e) % order, 0)
            self.assertEqual((switched+triple) % order, 0)
            self.assertEqual(twice, 1)


if __name__ == '__main__':
    unittest.main()
