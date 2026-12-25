"""Exact checks of the integral and projective actions and the reduction."""

from itertools import product
from math import gcd
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_mukai import (
    GRAM, SHIFT, orbit, pair, reduce_vector, reflect, reflection, root, sample, verify,
)


class MukaiTest(unittest.TestCase):
    def test_roots(self):
        self.assertEqual(GRAM.det(), -64)
        self.assertEqual(SHIFT.T*GRAM*SHIFT, GRAM)
        for i in range(-6, 7):
            self.assertEqual(tuple(SHIFT**i*sp.Matrix(root(0))), root(i))
            r = reflection(i)
            self.assertEqual(r**2, sp.eye(3))
            self.assertEqual(r.T*GRAM*r, GRAM)
            self.assertEqual(r, SHIFT**i*reflection(0)*SHIFT**(-i))
            self.assertEqual(pair(root(i), root(3)), -2-2*(i-3)**2)

    def test_product(self):
        r = reflection(0)
        self.assertEqual(r*reflection(1)*reflection(2)*reflection(3), SHIFT**(-4))
        self.assertEqual((r*SHIFT)**4, sp.eye(3))
        self.assertNotEqual((r*SHIFT)**2, sp.eye(3))

    def test_boundary(self):
        x = sp.symbols('x')
        v = sp.Matrix([1, x, (-1-2*x+2*x**2)/4])
        self.assertEqual(sp.expand((v.T*GRAM*v)[0]), 0)
        r = reflection(0)
        for m, expected in [(r, -1/(2*x)), (r*SHIFT, -1/(2*(x+1))),
                            ((r*SHIFT)**2, -(x+1)/(2*x+1)),
                            ((r*SHIFT)**3, -1-1/(2*x))]:
            w = m*v
            self.assertEqual(sp.cancel(w[1]/w[0]-expected), 0)

    def test_reduction(self):
        for v, sign in product(sample(52), [-1, 1]):
            v = tuple(sign*t for t in v)
            w, steps = reduce_vector(v)
            x = v
            for i in steps:
                x = reflect(x, i)
                self.assertEqual(pair(x, x), pair(v, v))
            self.assertEqual(x, w)
            if pair(v, v) == -2:
                self.assertEqual(w, root(w[1]))
                for i in range(4):
                    self.assertEqual(orbit(v), orbit(reflect(v, i)))
            else:
                self.assertEqual(tuple(map(abs, w)), (0, 0, gcd(*v)))

    def test_four_cycle(self):
        self.assertEqual(verify()[1], [(i, j) for i, j in product(range(4), repeat=2)
                                      if (i-j) % 2])
        self.assertEqual([orbit(root(i)) for i in range(-8, 9)], [i % 4 for i in range(-8, 9)])

    def test_excluded(self):
        for x in [(0, 0, 0), (0, 1, 0), (1, 2, 2)]:
            with self.assertRaises(ValueError):
                reduce_vector(x)
        with self.assertRaises(ValueError):
            orbit((0, 0, 1))


if __name__ == '__main__':
    unittest.main()
