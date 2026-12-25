"""Tests use the full E6 orbit and the 62-torsion group of a complex elliptic curve."""

from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_square_roots import (ALL, D, E, ETA, H, R, ZERO, choices, dot,
                                     examples, reflect, restriction, total)


class RootsTest(unittest.TestCase):
    def test_matching(self):
        self.assertEqual(len(ALL), 72)
        for m in range(4):
            q = examples(m)
            self.assertEqual(len(set(q)), 6)
            self.assertEqual(total(*q), ETA)
            self.assertTrue(all(restriction(q, r) != ZERO for r in ALL))
            c = choices(q)
            self.assertEqual(len(c), 2*(1+m))
            self.assertIn(R, c)
            for r, s in combinations(c, 2):
                self.assertEqual(dot(r, s), 2 if neg_root(r) == s else 0)

    def test_translation(self):
        for m in range(4):
            q = examples(m)
            self.assertEqual(restriction(q, reflect(D, R)), ZERO)
            self.assertEqual(restriction(q, H), ETA)
            for i, e in enumerate(E):
                self.assertEqual(restriction(q, reflect(e, R)), total(q[i], ETA))

    def test_double_six(self):
        dual = [reflect(e, R) for e in E]
        for i, e in enumerate(dual):
            self.assertEqual([dot(e, f) for f in E], [int(i != j) for j in range(6)])
            self.assertEqual([dot(e, f) for f in dual], [-int(i == j) for j in range(6)])


def neg_root(r):
    return tuple(-x for x in r)


if __name__ == '__main__':
    unittest.main()
