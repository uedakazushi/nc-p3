"""Check every eight and the two systems of extremal degrees."""

from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_odd as odd


class OddTests(unittest.TestCase):
    def test_plane_groups(self):
        groups = odd.plane_groups()
        self.assertEqual(len(groups), 72)
        self.assertEqual({len(g) for g in groups.values()}, {8})
        self.assertEqual(set(groups) | {odd.residue(e) for e in odd.exceptional()},
                         {x for x in range(256) if x.bit_count() % 2})
        for group in groups.values():
            for d in group:
                self.assertEqual((odd.inner(d, d), odd.inner(d, odd.K)), (-3, 1))
            self.assertEqual(tuple(map(sum, zip(*group))), tuple(4*x for x in odd.K))
            self.assertTrue(all(odd.inner(x, y) == 1 for x, y in combinations(group, 2)))

    def test_edges(self):
        curves = set(odd.exceptional())
        stars = set()
        for g in odd.plane_groups().values():
            edges = odd.edges(g)
            self.assertTrue(set(edges.values()) <= curves)
            self.assertEqual(len({odd.bitangent(odd.residue(e)) for e in edges.values()}), 28)
            for i in range(8):
                star = [e for pair, e in edges.items() if i in pair]
                self.assertTrue(all(odd.inner(x, y) == 0 for x, y in combinations(star, 2)))
                stars.add(frozenset(odd.bitangent(odd.residue(e)) for e in star))
        self.assertEqual(len(stars), 288)

    def test_degrees(self):
        self.assertEqual([odd.extremal(t) for t in range(1, 8)],
                         [(1, 0), (3, 0), (5, 1), (5, 0), (7, 2), (7, 1), (7, 0)])
        for t in range(2, 250):
            d, g = odd.extremal(t)
            self.assertEqual(d % 2, 1)
            self.assertTrue(0 <= g and (d-2)**2+7 < 8*t <= d*d+7)
            self.assertEqual(d*d+7, 8*(t+g))

    def test_linear_systems(self):
        for t in (2, 3, 4, 5, 6, 7, 13):
            _, g = odd.extremal(t)
            for i, row in enumerate(odd.gram(t, next(iter(odd.plane_groups().values())))):
                self.assertEqual(row[i], 4*(2*g-2))
                self.assertEqual([j for j, v in enumerate(row) if v == 8*g],
                                 [j for j in range(16) if j != i and j//8 == i//8])
