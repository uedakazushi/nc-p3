"""Check the stationary octad scheme, the determinant identity and normalization."""

from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_critical import A, X, divergence, gradient, hesse, sample, skew


class CriticalTest(unittest.TestCase):
    def test_octad(self):
        basis, u, d = sample()
        self.assertEqual([f.LM(order=basis.order).exponents for f in basis.polys],
                         [(1, 0, 0), (0, 1, 0), (0, 0, 8)])
        self.assertEqual((u.degree(), u.gcd(u.diff()).degree(), u.gcd(d).degree()), (8, 0, 0))

    def test_homogeneous(self):
        g, m = hesse()
        for equations in (g, gradient(m.det())):
            for t in X:
                gb = sp.groebner([*equations, t-1], *X, domain=sp.QQ)
                self.assertEqual([p.as_expr() for p in gb.polys], [1])

    def test_skew(self):
        g, m = hesse()
        n = m+A+A.T
        b = sp.Matrix(sp.symbols('b:3'))
        diff = sp.expand((n+skew(b)).det()-n.det())
        self.assertEqual(sp.expand(diff-(b.T*n*b)[0]), 0)
        self.assertEqual(gradient(diff), 2*g.xreplace(dict(zip(X, b))))

    def test_divergence(self):
        self.assertEqual(divergence(), 0)


if __name__ == '__main__':
    unittest.main()
