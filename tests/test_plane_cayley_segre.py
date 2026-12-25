import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_segre import segre, relation, cubic, example


class SegreTest(unittest.TestCase):
    def test_inverse(self):
        x, y, z = sp.symbols('x y z')
        v = segre([(1, 0), (0, 1), (1, 1), (1, x), (1, y), (1, z)])
        a, b, c, d, e = v
        self.assertEqual(cubic(v), 0)
        self.assertEqual([sp.cancel(q) for q in [(c-d)/b, (c-e)/a, (d-e)/(a-b)]], [x, y, z])

    def test_pairings(self):
        roots = sp.symbols('t0:5')
        a, b = sp.symbols('a b')
        self.assertEqual(relation(roots, a, b), sp.zeros(15, 1))

    def test_residual_intersection(self):
        rank, g = example()
        self.assertEqual(rank, 2)
        t = sp.Symbol('r')
        self.assertNotEqual(g, 0)
        self.assertEqual(sp.Poly(g, t).monic().as_expr(),
                         t**2+sp.Rational(7, 11)*t)
