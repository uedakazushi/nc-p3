"""Check the gluing calculation without assumptions on a generic period."""

from itertools import product
from pathlib import Path
import sys
import unittest

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_mukai import GRAM, SHIFT, reflection
from walsh_period import (
    REV, T, action, all_triples, disc, lifts, mirror_action, mirrors,
    orbit, order, pair, q, residue,
)


class PeriodTest(unittest.TestCase):
    def test_dual(self):
        smith = smith_normal_form(GRAM, domain=sp.ZZ)
        self.assertEqual([abs(smith[i, i]) for i in range(3)], [2, 2, 16])
        self.assertEqual(len(disc()), 64)
        self.assertEqual(T*GRAM, 16*sp.eye(3))
        self.assertEqual(set(map(order, disc())), {1, 2, 4, 8, 16})
        for x in disc():
            self.assertTrue(all(t.is_Integer for t in GRAM*sp.Matrix(x)/16))

    def test_lifts(self):
        self.assertEqual(REV*SHIFT*REV, SHIFT**(-1))
        self.assertEqual(REV.T*GRAM*REV, GRAM)
        for i in range(4):
            self.assertEqual(action(reflection(i)), action(sp.eye(3)))
        sizes, triples = all_triples()
        self.assertEqual(sizes, (4, 8, 8))
        self.assertEqual(len(triples), 16)
        self.assertEqual(set(lifts()), triples)
        self.assertEqual(sum(1 for s, i, j in lifts().values() if j == 0), 8)

    def test_pairing(self):
        for x, y in product(disc(), repeat=2):
            z = residue(a+b for a, b in zip(x, y))
            self.assertEqual((q(z)-q(x)-q(y)-2*pair(x, y)) % 32, 0)

    def test_reflections(self):
        self.assertEqual(mirrors(), [
            (1, 1, 1, (0, 0, 0), (1, 0, 0)),
            (2, 2, 2, (0, 8, 0), (1, 1, 1)),
            (4, 4, 4, (8, 0, 4), (-1, 0, 1)),
            (8, 8, 8, (0, 4, 2), (1, 2, 1)),
        ])
        for d, n, size, x, (_, _, j) in mirrors():
            for y in orbit(x):
                self.assertEqual(mirror_action(y, d, n)[2], j)

    def test_elliptic_pencil(self):
        h = sp.Matrix([1, 2, 1, 0, 0])
        p = sp.Matrix([1, 0, 0, 0, 0])
        b = sp.Matrix([0, 1, 0, 1, 1])
        u = sp.Matrix([[0, 1], [1, 0]])
        g = sp.diag(u, u, -2)
        basis = sp.Matrix.hstack(p, h-p, b)
        self.assertEqual(basis.T*g*basis, sp.Matrix([[0, 2, 1], [2, 0, 1], [1, 1, -2]]))
        v = 2*p-h
        self.assertEqual(tuple(v.T*g*sp.Matrix.hstack(v, h, b)), (-4, 0, 0))

    def test_dual_short_classes(self):
        for i in range(4):
            for d in [0, 2]:
                # Coordinates in the formal generators h, A, b.
                x = sp.Matrix([i, 0, -1])
                a = sp.Matrix([0, 1, 0])
                t = d//2
                self.assertEqual(sp.Matrix([-i-t, 0, 1])+sp.Matrix([t, -1, 0]), -a-x)


if __name__ == '__main__':
    unittest.main()
