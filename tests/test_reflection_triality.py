"""Tests for signed and even-signed elliptic octads."""

import sys
import unittest
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_octads import dot, reflect, roots
from reflection_pencil_groups import conjugate, cycle_type, multiply
from reflection_triality import (
    IDENTITY, OPPOSITE, SHORT, SIGNED, TRIALITY, WEYL, defects, even_partner,
    line_action, triple)


class TrialityTests(unittest.TestCase):
    def test_short_and_long_from_e7(self):
        a, b = roots()
        projections = Counter(tuple((r[i]-r[i+1])//2 for i in range(0, 8, 2))
                              for r in a | b)
        self.assertEqual(projections[(0, 0, 0, 0)], 6)
        self.assertEqual({r for r in projections if dot(r, r) == 4}, set(SHORT))
        self.assertEqual(Counter(projections.values()), {6: 1, 1: 24, 4: 24})
        beta = (1, -1)*4
        for i, v in enumerate(SHORT):
            doubled = tuple(k for t in v for k in (t, -t))
            self.assertIn(doubled, a | b)
            self.assertEqual(reflect(doubled, beta)[::2], SHORT[TRIALITY[i]])

    def test_frames(self):
        self.assertEqual((len(SIGNED), len(WEYL)), (384, 1152))
        self.assertEqual(multiply(TRIALITY, TRIALITY), IDENTITY)
        frames = {frozenset(p[:8]) for p in WEYL}
        self.assertEqual(frames, {frozenset(range(8*k, 8*k+8)) for k in range(3)})
        for i, j in combinations(range(24), 2):
            self.assertEqual(not dot(SHORT[i], SHORT[j]) or OPPOSITE[i] == j,
                             i//8 == j//8)
        self.assertEqual({p for p in WEYL if p[0] < 8}, SIGNED)

    def test_even_intersection(self):
        normal = {p for p in SIGNED if p[8] < 16}
        self.assertEqual(len(normal), 192)
        self.assertEqual(normal, SIGNED & {conjugate(TRIALITY, p) for p in SIGNED})
        self.assertEqual({p for p in WEYL if all(p[i]//8 == i//8 for i in (0, 8, 16))},
                         normal)
        self.assertEqual(len({p for p in normal if p[8] == 8}), 24)

    def test_coset_defects(self):
        counts, nontrivial, candidates = even_partner()
        self.assertEqual((sum(counts.values()), len(counts)), (383, 18))
        self.assertEqual({triple(line_action(p)) for p in SIGNED},
                         {bytes(p) for p in permutations(range(3))})
        for p in SIGNED - {IDENTITY}:
            m, a, b, c, d, sign = defects(p)
            self.assertEqual(a+b+len(cycle_type(p)), 24)
            self.assertEqual(c+d+len(cycle_type(line_action(p))), 12)
            self.assertEqual(sign, sum(i >= 4 for i in p[:4]) % 2)
            self.assertEqual(defects(p) in nontrivial, triple(line_action(p)) != bytes(range(3)))
        self.assertEqual(Counter(n for _, n in candidates), {2: 6, 0: 1, 1: 1})


if __name__ == '__main__':
    unittest.main()
