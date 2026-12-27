"""Checks independent of the choice of line labels or Cremona centers."""
from itertools import combinations
import unittest

from computations.verify_ore_lagrangian import (
    CHAR, CLASSES, CUTS, CYCLES, FULL, GLUE, MATCHINGS, STARS,
    all_actions, central, gale, gale_edges, is_cycle, lagrangians,
    parity, quotient, reduce_word,
)


class SixLineDiscriminant(unittest.TestCase):
    def test_parity_and_gluing(self):
        self.assertEqual((len(GLUE), len(CUTS), len(CYCLES), len(CLASSES)), (32, 16, 1024, 64))
        self.assertEqual({x.bit_count() for x in CUTS}, {0, 8})
        self.assertEqual({reduce_word(FULL ^ s) for s in STARS}, {CHAR})
        self.assertEqual(CHAR.bit_count() % 4, 2)
        for f in CYCLES:
            self.assertEqual(parity(f & CHAR), parity(f))
            self.assertEqual(f.bit_count() % 4, reduce_word(f).bit_count() % 4)

    def test_synthemes(self):
        self.assertEqual(len(MATCHINGS), 15)
        classes = [quotient(FULL ^ m) for m in MATCHINGS]
        self.assertTrue(all(is_cycle(FULL ^ m) for m in MATCHINGS))
        self.assertEqual(len(set(classes)), 15)
        self.assertNotIn(0, classes)
        for i, j in combinations(range(15), 2):
            self.assertEqual(parity(classes[i] & classes[j]), int(not MATCHINGS[i] & MATCHINGS[j]))

    def test_marked_pairs(self):
        points = {quotient(f) for f in CLASSES if not parity(f)} - {0}
        spaces = {frozenset((x, y, quotient(x ^ y)))
                  for x, y in combinations(points, 2) if not parity(x & y)}
        self.assertEqual(len(spaces), 15)
        self.assertEqual(set(lagrangians().values()), spaces)

    def test_gale_pullback(self):
        self.assertEqual(sum(central(f) != f for f in CLASSES), 32)
        for m in MATCHINGS:
            images = gale_edges(m)
            for f in CYCLES:
                self.assertEqual(gale(images, f), central(f))

    def test_two_lifts(self):
        lifts = {p for pair in all_actions() for p in pair}
        self.assertEqual(len(lifts), 1440)
        weights = tuple(x.bit_count() % 4 for x in CLASSES)
        for perm in lifts:
            self.assertEqual(tuple(x.bit_count() % 4 for x in perm), weights)
