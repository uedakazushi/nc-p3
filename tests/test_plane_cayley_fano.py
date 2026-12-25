"""Test the two rank arguments at the Klein octad over F_29."""

from itertools import combinations
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_fano import (CUBICS, conditions, octad, rank,
                               secant_differential, wedge)


class CubicComplexTest(unittest.TestCase):
    def test_nodes(self):
        secants = []
        for p, q in combinations(octad(), 2):
            self.assertEqual(secant_differential(p, q), (2, 2))
            secants.append(wedge(p, q))
        self.assertEqual(len(secants), 28)
        self.assertTrue(all(rank(pair) == 2 for pair in combinations(secants, 2)))

    def test_cubics(self):
        # Six cubics divisible by the Pluecker equation and one more cubic.
        for pts in combinations(octad(), 7):
            self.assertEqual(len(CUBICS)-rank(r for p in pts for r in conditions(p)), 7)
        self.assertEqual(len(CUBICS)-rank(r for p in octad() for r in conditions(p)), 7)

    def test_singular_net(self):
        a, b, c, d, e, f, t = sp.symbols('a b c d e f t')
        h = sp.Matrix([[2*a, b, d], [b, 2*c, e], [d, e, 2*f]])
        q = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
        p = (q+t*h).det().expand()
        self.assertEqual(p.coeff(t, 1), -2*f)
        self.assertEqual(p.coeff(t, 2).subs(f, 0), 2*d*e)
        self.assertEqual(p.coeff(t, 3).subs({f: 0, d: 0}), -2*a*e**2)


if __name__ == '__main__':
    unittest.main()
