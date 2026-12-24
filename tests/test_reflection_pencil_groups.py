"""Stabilizer reductions and the two small elliptic-pencil obstructions."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_pencil_groups import (
    affine_cases, cycle_type, generated, group_pairs,
    seven_groups, seven_subgroups, system, targets)
from reflection_pencil_signs import (
    action, answers, characters, defects, kind, linear_group)


class EllipticPencilTests(unittest.TestCase):
    def test_seven_subgroups(self):
        gs = list(seven_subgroups())
        self.assertEqual(len(gs), 120)
        self.assertEqual(len({g for x in gs for g in generated((x,))}), 721)
        seen = {b: (len(g), len(n)) for b, (g, _, n) in seven_groups().items()}
        self.assertEqual(seen, {56: (56, 168), 168: (168, 336), 1344: (1344, 1344),
                                20160: (20160, 40320)})
        n = seven_groups()[168][2]
        for p in n:
            c = cycle_type(p)
            self.assertLessEqual(1-Fraction(1, lcm(*c)), Fraction(8-len(c), 6))

    def test_return_paths(self):
        expected = {56: (2, [(8, 448), (8, 1344)]),
                    168: (3, [(36, 6048)]*3), 1344: (2, [(8, 10752)])}
        for base, (trials, want) in expected.items():
            g, _, n = seven_groups()[base]
            self.assertEqual(len(list(targets(g))), trials)
            got = []
            for d, k, _ in group_pairs(base):
                self.assertEqual({x for x in k if x[0] == 0} & {system(y) for y in g},
                                 {system(y) for y in g})
                self.assertTrue({x for x in k if x[0] == 0} <= {system(y) for y in n})
                got.append((d, len(k)))
            self.assertEqual(sorted(got), want)

    def test_sixty_four(self):
        for before, values, sols in affine_cases():
            self.assertEqual(sum(values.values()), 1343)
            self.assertEqual(sols, [] if before == 448 else [
                ((2, 4, 32), (3, 4, 40), (8, 6, 56))])

    def test_character_orbits(self):
        group = list(linear_group())
        self.assertEqual(len(set(group)), 168)
        for i in range(64):
            self.assertEqual({characters(g)[i] for g in group},
                             {m for m in range(64) if kind(i) == kind(m)})
        # Independent permutation on the 64 sign vectors, dual to the four spaces.
        even = [t for t in range(128) if t.bit_count() % 2 == 0]
        labels = {m: i for i, m in enumerate(even)}
        actual = Counter()
        for g in group:
            p = [action(g, m) for m in even]
            for t in even:
                sizes = cycle_type(bytes(labels[x ^ t] for x in p))
                if len(sizes) < 64:
                    actual[lcm(*sizes), 64-len(sizes)] += 1
        wanted = Counter()
        for (e, *d), n in defects().items():
            wanted[e, sum(d)] += n
        self.assertEqual(actual, wanted)

    def test_euler_signatures(self):
        rows = sorted(defects())
        self.assertEqual(len(rows), 21)
        sols = answers(rows)
        self.assertEqual([tuple(rows.index(x)+1 for x in sol) for sol in sols],
                         [(3, 4, 4, 6), (4, 12, 15), (6, 12, 13)])
        for sol in sols:
            self.assertEqual(sum(1-Fraction(1, x[0]) for x in sol), 2)
        # At least six in the pair column means no more than seven summands.
        self.assertEqual(min(row[2] for row in rows), 6)
        small = [s for n in range(3, 5) for s in combinations_with_replacement(rows, n)
                 if tuple(map(sum, list(zip(*s))[1:])) == (16, 42, 14, 56)]
        self.assertEqual(set(sols), set(small))


if __name__ == '__main__':
    unittest.main()
