"""Inertia and Nielsen tuples for the F4 extension."""

import sys
import unittest
from fractions import Fraction
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_pencil_groups import cycle_type, inverse, multiply
from reflection_triality import (
    FLIPS, LINES, OPPOSITE, SHORT, SIGNED, SWAPS, TRIALITY, WEYL, area, index,
    line_action, triple)
from reflection_triality_profiles import (
    candidates, counts, defects, lifts, long_frames, rows, short_frames)


def moving_rank(p):
    """Rank of p-id over Q, independent of the trace computation."""
    basis = {}
    for i in range(4):
        x = [Fraction(a-b) for a, b in zip(SHORT[p[i]], SHORT[i])]
        for j in range(4):
            if not x[j]:
                continue
            if j not in basis:
                basis[j] = [a/x[j] for a in x]
                break
            x = [a-x[j]*b for a, b in zip(x, basis[j])]
    return len(basis)


class Profiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parts = rows()
        cls.accepted = [r for r, ok in candidates(cls.parts) if ok]

    def test_two_frames(self):
        self.assertEqual(len({(short_frames(p), long_frames(p)) for p in WEYL}), 36)
        self.assertTrue(all(triple(line_action(p)) == long_frames(p) for p in SIGNED))
        for p, q in product(WEYL, FLIPS + SWAPS + (TRIALITY,)):
            for f in (long_frames, short_frames):
                self.assertEqual(multiply(f(p), f(q)), f(multiply(p, q)))
        self.assertEqual({p for p in WEYL if all(multiply(p, q) == multiply(q, p)
                          for q in FLIPS+SWAPS)}, {bytes(range(24)), OPPOSITE})

    def test_defects(self):
        self.assertEqual(len(self.parts), 22)
        self.assertEqual(sum(map(len, self.parts)), 1151)
        for i, part in enumerate(self.parts):
            for p in part:
                self.assertEqual(defects(p), defects(inverse(p)))
                self.assertEqual(moving_rank(p), defects(p)[-1])
                if i in (1, 4, 5, 9, 12, 13):
                    self.assertEqual(index(long_frames(p)),
                                     {1: 1, 4: 0, 5: 0, 9: 2, 12: 1, 13: 1}[i])
        self.assertEqual(len(list(candidates(self.parts))), 10)
        self.assertEqual(self.accepted, [(1, 1, 4, 5, 9), (1, 4, 9, 13), (1, 5, 9, 12)])

    def test_nielsen_tuples(self):
        for r, n, genus in zip(self.accepted, (3, 1, 1), (385, 241, 241)):
            self.assertEqual(counts(self.parts, r), {1152: 576*n})
            self.assertEqual(1+576*area([defects(self.parts[i][0])[0] for i in r]), genus)

    def test_incidence(self):
        short = [[SHORT[j] for j in LINES[i:i+4]] for i in (0, 4, 8)]
        long = []
        for i in (1, 2, 3):
            j, k = sorted({1, 2, 3}-{i})
            long.append([tuple(a+s*b for a, b in zip(SHORT[u], SHORT[v]))
                         for u, v in ((0, i), (j, k)) for s in (-1, 1)])

        def partition(a, b):
            pairs = {frozenset(j for j, y in enumerate(b)
                               if sum(u*v for u, v in zip(x, y))) for x in a}
            self.assertEqual(len(pairs), 2)
            self.assertEqual(set(map(len, pairs)), {2})
            self.assertEqual(set.union(*map(set, pairs)), set(range(4)))
            return frozenset(pairs)

        for left, right in ((short, long), (long, short)):
            for frame in left:
                options = [partition(other, frame) for other in right]
                self.assertEqual(len(set(options)), 3)
                for choices in product(*options):
                    common = frozenset.intersection(*choices)
                    for j in range(3):
                        rest = tuple(frozenset(range(4))-p if i == j else p
                                     for i, p in enumerate(choices))
                        self.assertNotEqual(bool(common), bool(frozenset.intersection(*rest)))

    def test_node(self):
        for row in (12, 13):
            for g in self.parts[row]:
                a, b = short_frames(g), long_frames(g)
                t = line_action(multiply(g, g))
                unramified, = [i for i in range(3) if b[i] == i]
                for z in range(3):
                    if a[z] == z:
                        continue
                    first = 4*z
                    # Transport the exchanged subset to the coordinate frame.
                    p = next(u for u in WEYL if short_frames(u)[z] == 0)
                    j, k = line_action(p)[first], line_action(p)[t[first]]
                    self.assertNotEqual(j, k)
                    self.assertIn({j, k}, [{0, 1+long_frames(p)[unramified]},
                                          {1, 2, 3}-{1+long_frames(p)[unramified]}])

    def test_base_change(self):
        for r, even in zip(self.accepted, ([], [(2, 2, 2, 2), (2, 2, 4)], [(2, 2, 2, 2)])):
            local = []
            for i in r:
                profile, = {lifts(g) for g in self.parts[i]}
                self.assertEqual(tuple(row[0] for row in profile),
                                 cycle_type(short_frames(self.parts[i][0])))
                local.extend(profile)
            self.assertEqual(sum(4-len(h) for _, h, f in local), 6)
            self.assertEqual(sum(2*len(h)-len(f) for _, h, f in local), 4)
            self.assertEqual(sorted(f for _, h, f in local if not any(a % 2 for a in f)), even)


if __name__ == '__main__':
    unittest.main()
