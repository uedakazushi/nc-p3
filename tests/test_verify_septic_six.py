"""Exact checks for the six-point gluing and monodromy calculations."""
from collections import Counter
from itertools import combinations
import unittest

from computations.verify_septic_six import (
    LABELS, binary_rank, cut_rows, cycles, flags, identities, incidences,
    vanishing_permutations,
)


class SixBranchPoints(unittest.TestCase):
    def test_permutation_witness(self):
        self.assertEqual(vanishing_permutations(1), set())
        self.assertEqual(vanishing_permutations(2), {
            (0, 1, 2, 3, 4, 5), (1, 0, 2, 3, 4, 5),
            (0, 1, 5, 4, 3, 2), (1, 0, 5, 4, 3, 2),
        })

    def test_exact_functions(self):
        self.assertEqual(list(identities()), [1] * 8)

    def test_cycles_and_edges(self):
        grouped, edges = cycles(), incidences()
        self.assertEqual((len(set(flags())), len(grouped), len(edges)), (180, 45, 180))
        self.assertEqual({len(v) for v in grouped.values()}, {4})
        self.assertEqual({len(v) for v in edges.values()}, {2})
        owners = {flag: key for key, row in grouped.items() for flag in row}
        degree = Counter()
        for left, right in edges.values():
            self.assertNotEqual(left, right)
            self.assertEqual(owners[left], owners[right])
            degree.update([left, right])
        self.assertEqual(degree, Counter({flag: 2 for flag in flags()}))
        self.assertEqual(binary_rank(edges.values()), 135)

    def test_cuts(self):
        cuts = cut_rows()
        self.assertEqual(binary_rank(cuts.values()), 4)
        self.assertEqual(len({frozenset(row) for row in cuts.values()}), 15)
        for i, j, k in combinations(LABELS, 3):
            self.assertEqual(cuts[i, j] ^ cuts[j, k], cuts[i, k])

    def test_one_characteristic(self):
        for triple in combinations(LABELS, 3):
            if 0 not in triple:
                continue
            first = frozenset(triple)
            sides = {first, frozenset(LABELS) - first}
            counts = [sum(frozenset((*pair, a)) in sides for pair, a, _, _ in block)
                      for block in cycles().values()]
            self.assertEqual(Counter(counts), {0: 27, 1: 18})


if __name__ == '__main__':
    unittest.main()
