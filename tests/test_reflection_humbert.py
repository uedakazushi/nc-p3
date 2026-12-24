"""Five-sided conics, marked Humbert equations and simultaneous exclusions."""

from itertools import combinations
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_humbert import (X, conic_check, coordinates, count_examples, cycles,
                                elliptic_check, pair_families, wall)


class HumbertTests(unittest.TestCase):
    def test_seventy_two_cycles(self):
        self.assertEqual(sorted(cycles().values()), [12]*6)

    def test_conic(self):
        self.assertEqual(conic_check(), ((4, 4, 4), 31))

    def test_isomorphic_elliptic_quotients(self):
        self.assertEqual(elliptic_check(), 1024)

    def test_triples(self):
        triples, _ = pair_families()
        for f in triples:
            self.assertNotEqual(sp.discriminant(f, X), 0)
            self.assertEqual(sp.rem(f, X-1, X), 0)
        self.assertEqual([1024*(6-u) for u in [38, 3*(1+17**2)]], [-32768, -884736])

    def test_extra_stabilizers(self):
        _, special = pair_families()
        self.assertEqual([sp.Poly(f, X).sqf_part().degree() for f in special], [3, 3])
        for f, t in zip(special, [sp.Rational(1, 8), -sp.Rational(1, 4)]):
            self.assertEqual(sp.rem(f, (X-t)**2, X), 0)

    def test_unexcluded(self):
        self.assertEqual(count_examples(), [3, 3, 5, 6])
        xs = coordinates([(i, 1) for i in (0, 1, 2, 3, 5)]+[(1, 0)])
        self.assertTrue(all(a+b != 0 for a, b in combinations(xs, 2)))
        self.assertEqual(sorted([2*x for x in xs if wall(xs, x)]),
                         [-15, -5, -3, -1, 11, 13])


if __name__ == '__main__':
    unittest.main()
