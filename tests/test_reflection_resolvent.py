"""Three partitions, the four-point cross ratio, covers and marked curves."""

import sys
import unittest
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_resolvent import (
    branch_orbits, counts, pair_characters, resolvent,
)
from reflection_pencil_groups import generated
from reflection_spin import EVEN


class ResolventTest(unittest.TestCase):
    def test_three_characters(self):
        self.assertEqual(pair_characters(), len(EVEN))

    def test_cover_numbers(self):
        self.assertEqual([counts(k) for k in range(4)], [
            (40, 120, [3]), (9, 27, [3]), (2, 6, [3]), (1, 1, [1])])
        self.assertEqual([len(branch_orbits(4, k))*(6-2*k) for k in range(3)],
                         [720, 108, 12])

    def test_groups_and_resolvent(self):
        for k in range(4):
            for gs in branch_orbits(4, k):
                self.assertEqual(len(generated(gs)), 12 if k == 3 else 24)
                self.assertEqual(len(generated(resolvent(gs))), 3 if k == 3 else 6)

    def test_interpolation(self):
        pts = (-7, -1, 2, 5)
        diff = [sp.prod(t-u for u in pts if u != t) for t in pts]
        x = sp.Symbol('x')
        for a in product((-2, -1, 1, 2), repeat=4):
            f = sp.interpolate(list(zip(pts, [s*d for s, d in zip(a, diff)])), x)
            self.assertEqual(sp.expand(f).coeff(x, 3), sum(a))

    def test_cross_ratio(self):
        x, y, z, l = sp.symbols('x y z l')
        q0, q1 = x*z-y*y, y*(x-(1+l)*y+l*z)
        self.assertEqual(sp.expand(q1-q0-(y-z)*(x-l*y)), 0)
        self.assertEqual(sp.expand(q1-l*q0-(y-l*z)*(x-y)), 0)

    def test_parameter(self):
        v, t = sp.symbols('v t')
        u = 4*t/(t-1)**2
        j = 256*(t*t-t+1)**3/(t*t*(t-1)**2)
        self.assertEqual(sp.cancel(j-64*(u+4)**3/u**2), 0)
        self.assertEqual(sp.expand(64*(v+4)**3-1728*v*v-64*(v+1)*(v-8)**2), 0)
        for p, z in combinations(map(Fraction, ('2/5', '1/2', '3/7', '3/5')), 2):
            self.assertEqual(4*p*z*4*(1-p)*(1-z), 4*p*(p-1)*4*z*(z-1))

    def test_rational_quotient(self):
        x, r = sp.symbols('x r')
        s2 = ((r*x)**3-r*x)/(x**3-x)
        self.assertEqual(sp.cancel((s2-r)/(s2-r**3)-x*x), 0)


if __name__ == '__main__':
    unittest.main()
