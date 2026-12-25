from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_twisted import matrix, nu, t, ratio, example


class TwistedTest(unittest.TestCase):
    def test_normalization(self):
        p = sum(v*t**i for i, v in enumerate(sp.symbols('p0:7')))
        q = sum(v*t**i for i, v in enumerate(sp.symbols('q0:3')))
        m = matrix(p, q)
        self.assertEqual(m, m.T)
        self.assertEqual(nu(t).dot(m*nu(t)).expand(), p)

    def test_gale(self):
        a = [1, 2, -3, 4, 8, 11]
        p = sp.prod(t-i for i in a)
        f = sp.Matrix.hstack(*[nu(i) for i in a])
        g = sp.Matrix.hstack(*[sp.Matrix([1, i])/p.diff(t).subs(t, i) for i in a])
        self.assertEqual((f.rank(), g.rank()), (4, 2))
        self.assertEqual(f*g.T, sp.zeros(4, 2))

    def test_quartic(self):
        self.assertTrue(ratio().is_Rational)
        self.assertNotEqual(ratio(), 0)
        n, lines = example()
        self.assertNotEqual(n, 0)
        self.assertEqual(lines, 0)
