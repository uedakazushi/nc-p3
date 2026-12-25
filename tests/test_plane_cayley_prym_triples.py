"""Exact specialization and incidence checks for the Torelli statement."""
from collections import Counter
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_prym_triples import (
    P, FIRST, SECOND, INDICES, invariant, gale, pencil, separate,
)
from plane_cayley_symplectic import septads


class PrymTriplesTest(unittest.TestCase):
    def test_separation(self):
        self.assertTrue(all(P % i for i in range(2, isqrt(P)+1)))
        self.assertEqual(separate(), (720, 10800, 11520))

    def test_gale_and_cross_ratios(self):
        pts = gale(FIRST, SECOND)
        for row in [(1,)*6, FIRST, SECOND, [a*b for a, b in zip(FIRST, SECOND)]]:
            for j in range(2):
                self.assertFalse(sum(row[i]*pts[i][j] for i in INDICES) % P)
        for pts in [pts, pencil(FIRST, SECOND, 2, 4)]:
            changed = [(2*u+v, u+3*v) for u, v in reversed(pts)]
            self.assertEqual(invariant(pts), invariant(changed))
        self.assertEqual(invariant(pencil(FIRST, SECOND, 2, 4)),
                         invariant(pencil(FIRST, SECOND, 4, 2)))

    def test_completions(self):
        blocks = list(septads())
        for k, total, size in [(3, 5040, 2), (4, 10080, 1)]:
            counts = Counter(c for a in blocks for c in combinations(a, k))
            self.assertEqual((len(counts), set(counts.values())), (total, {size}))
