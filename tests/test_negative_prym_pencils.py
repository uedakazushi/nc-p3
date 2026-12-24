"""Two fixed four-point sets, boundary data and monodromy inputs."""

import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from negative_prym_pencils import (
    b, cross, gram, q, lam, v, verify_constants, verify_cycles, verify_split,
    verify_triple)


class PrymPencilTests(unittest.TestCase):
    def test_triple(self):
        f = verify_triple()
        self.assertEqual(sp.cancel(f.subs(q, lam*v**2)), 0)
        self.assertNotEqual(f.subs({q: 2, lam: 3, v: 4}), 0)

    def test_gram_sign(self):
        def triple(r):
            g = gram(2, 3, r)
            return b(cross(2, 3, r)), sp.cancel(g[0, 1]*g[0, 2]*g[1, 2])
        r = sp.Integer(4)
        s = (1+2)*(1+3)-3*r-2/r
        a, p = triple(r)
        self.assertNotEqual(p, 0)
        for t in sp.solve(3*v**2-s*v+2, v):
            val, product = triple(t)
            self.assertEqual(sp.simplify(val-a), 0)
            self.assertEqual(sp.simplify(product+p), 0)

    def test_constant_quartets(self):
        self.assertEqual(len(verify_constants()), 2)

    def test_cycles(self):
        self.assertEqual(verify_cycles(), (8, 16))

    def test_elliptic_factors(self):
        verify_split()
        self.assertEqual(b(-1), -sp.Rational(1, 4))


if __name__ == '__main__':
    unittest.main()
