import unittest
from fractions import Fraction
from itertools import combinations

from sympy import expand
from computations import negative_split_pair as split


class SplitPairTest(unittest.TestCase):
    def test_splits(self):
        self.assertEqual(split.counts(), {(1, 1, 1): 4, (1, 2, 0): 2,
                                          (2, 1, 0): 4})
        for side in combinations(sorted(split.LABELS), 3):
            self.assertEqual(split.distribution(side), split.distribution(
                split.LABELS.difference(side)))

    def test_equations(self):
        self.assertEqual([expand(eq) for eq in split.identities()], [0]*8)

    def test_diagonal(self):
        x = split.U
        f = split.planes().subs(split.V, x)
        for variables, r, s in [
                ({split.A: 0, split.B: 1}, split.a, split.c),
                ({split.A: 1, split.B: 0}, split.b, split.d)]:
            g = f.subs(split.t, 0).subs(variables)
            self.assertEqual(expand(g-(x**2-r)*(x**2-s)), 0)

    def test_wall(self):
        for n in range(1, 12):
            self.assertEqual(split.log_discrepancy(Fraction(n, 12)),
                             Fraction(6-n, 12))
