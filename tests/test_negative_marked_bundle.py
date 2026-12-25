from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from negative_marked_bundle import (LABELS, MARKED, bundle_identities, collisions,
                                    ranks, splittings, summary, unit_order)


class MarkedBundleTest(unittest.TestCase):
    def test_orbits(self):
        self.assertEqual(len(MARKED), 8)
        self.assertEqual(sorted(map(len, splittings())), [1, 1, 4, 4])
        self.assertEqual(sorted(map(len, collisions())), [1, 2, 4])
        self.assertEqual(ranks(), (7, 6))

    def test_order(self):
        self.assertEqual(sorted((n, v) for _, n, v in summary()),
                         [(1, 0), (1, 2), (1, 2), (2, 2), (4, -1), (4, -1), (4, 0)])
        for orbit in splittings():
            for side in orbit:
                self.assertEqual(unit_order(side), unit_order(LABELS-side))

    def test_transpositions(self):
        simple = [tuple(i for i in LABELS if w[i] != i) for w in MARKED
                  if sum(i != w[i] for i in LABELS) == 2]
        self.assertEqual(sorted(simple), [(2, 3), (4, 5)])

    def test_sections(self):
        self.assertEqual([sp.expand(p) for p in bundle_identities()], [0]*4)
