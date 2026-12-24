"""Geometric checks for the degree-eight primitive reconstruction."""

import sys
import unittest
from collections import Counter
from itertools import combinations, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_seven import (MASKS, SEVEN, cycle, enumerate_cycles, four_sets,
                              j_invariant, node_profiles,
                              permutation, reflection)
from reflection_octads import reflect, roots


class SevenCycleTests(unittest.TestCase):
    def test_systems_against_root_action(self):
        diff, _ = roots()
        half = [tuple(1 if m & (1 << j) else -1 for j in range(8))
                for m in MASKS]
        systems = [diff] + [frozenset(reflect(x, a) for x in diff) for a in half[1:]]
        for i, a in enumerate(half[1:], 1):
            for system, j in zip(systems, reflection(i), strict=True):
                self.assertEqual({reflect(x, a) for x in system}, systems[j])

    def test_seven_and_cyclic_orbits(self):
        x = permutation(SEVEN)
        self.assertEqual(cycle(x), (0,))
        self.assertEqual({len(cycle(x, i)) for i in range(1, 36)}, {7})
        all_lengths, stable = enumerate_cycles()
        self.assertEqual(sum(all_lengths.values()), 36*40320)
        self.assertEqual({n: c for n, c in all_lengths.items() if n % 7 == 1},
                         {1: 40320, 8: 120960, 15: 80640})
        self.assertEqual(stable, {1: 40320})

    def test_character_quotients(self):
        sets = four_sets()
        self.assertEqual(set(sets), {tuple(sorted((i+t) % 7 for i in (0, 1, 2, 5)))
                                     for t in range(7)})
        self.assertEqual({len(set(a) & set(b)) for a, b in combinations(sets, 2)}, {2})
        self.assertEqual({j_invariant(s) for s in sets + [(0, 1, 2, 4)]}, {1792})

    def test_node(self):
        self.assertEqual(node_profiles(), {(-5, -1, -1, -1, -1, 3, 3, 3)})

    def test_fifteen(self):
        # F2^2 minus zero times the order-five orbit of a basis vector in F2^4.
        grid = list(product([1, 2, 3], [1, 2, 4, 8, 15]))
        multiplicity = Counter((a ^ c, b ^ d) for (a, b), (c, d) in combinations(grid, 2))
        for a, b in grid:
            self.assertEqual(Counter(multiplicity[a ^ c, b ^ d] for c, d in grid
                                     if (a, b) != (c, d)), {2: 8, 3: 4, 5: 2})


if __name__ == '__main__':
    unittest.main()
