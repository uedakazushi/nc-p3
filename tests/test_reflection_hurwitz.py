"""Braid action, the orthogonality code, signs and the two sextic models."""

import sys
import unittest
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_hurwitz import (
    actions, binary_test, critical_values, signs, transfer,
)
from reflection_pencil_groups import cycle_type, multiply
from reflection_resolvent import branch_orbits


def projective(c):
    v = tuple((x-c[-1]) % 3 for x in c)
    return min(v, tuple(-a % 3 for a in v))


def point(triple):
    return projective(tuple(next(i for i in range(3) if g[i] == i) for g in triple))


def pairing(v, w):
    # Write w as the first four adjacent sums, setting its last coordinate to zero.
    prior, result = 0, 0
    for i in range(4):
        prior = w[i]-prior
        result += prior*(v[i]-v[i+1])
    return result % 3


class HurwitzTest(unittest.TestCase):
    def test_group_and_signs(self):
        self.assertEqual(binary_test(), (25920, 120, 40, 12, 16, 16, 16, (104, 105)))

    def test_braid(self):
        for gs in actions():
            for i, j in combinations(range(5), 2):
                a, b = gs[i], gs[j]
                if j == i+1:
                    self.assertEqual(multiply(a, multiply(b, a)),
                                     multiply(b, multiply(a, b)))
                else:
                    self.assertEqual(multiply(a, b), multiply(b, a))
        small, big = actions()
        for i, j in product(range(5), repeat=2):
            self.assertEqual(signs(multiply(big[i], big[j])),
                             signs(big[i]) ^ transfer(small[i], signs(big[j])))
        self.assertEqual(Counter(cycle_type(small[0])), {1: 13, 3: 9})
        self.assertEqual(Counter(cycle_type(big[0])), {1: 15, 2: 12, 3: 27})

    def test_projective_action(self):
        pts = tuple(map(point, branch_orbits(3, 0)))
        self.assertEqual(len(set(pts)), 40)
        self.assertTrue(all(sum(v[::2]) % 3 == sum(v[1::2]) % 3 for v in pts))
        for i, g in enumerate(actions()[0]):
            for j, v in enumerate(pts):
                w = list(v)
                w[i:i+2] = [2*v[i]-v[i+1], v[i]]
                self.assertEqual(pts[g[j]], projective(w))
        for v, w in product(pts, repeat=2):
            self.assertEqual((pairing(v, w)+pairing(w, v)) % 3, 0)

    def test_incidence(self):
        pts = tuple(map(point, branch_orbits(3, 0)))
        adj = sp.Matrix(40, 40, lambda i, j: int(bool(i != j and not pairing(pts[i], pts[j]))))
        self.assertEqual(adj**2, 8*sp.eye(40)-2*adj+4*sp.ones(40))
        self.assertEqual((2*sp.eye(40)+sp.ones(40)-adj).rank(), 16)
        self.assertEqual([(i, j, x) for i, j in product(range(4), repeat=2)
                          if 120 % (x := 1+4*i+9*j) == 0],
                         [(0, 0, 1), (0, 1, 10), (1, 0, 5), (3, 3, 40)])

    def test_critical_values(self):
        j = sp.Symbol('j')
        self.assertEqual(critical_values(), (j**3+2*j**2+6*j+5, j**3+4*j-3))
        t, w = sp.symbols('t w')
        a, c = 3*t**2+t+1, 2*t**2+2*t+1
        p, q = t*(a-w*c), (t-1)*(a-w**2*c)
        self.assertEqual(sp.rem(a**3-c**3-p*q, w*w+w+1, w), 0)


if __name__ == '__main__':
    unittest.main()
