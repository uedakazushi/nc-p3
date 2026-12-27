"""Compare the level four action with all collisions of six labelled points."""
from collections import Counter
import unittest

from computations.verify_ore_levelcover import (
    EDGES, OMEGA, action, collisions, cycle_data, vector,
)


class SixPointLevel(unittest.TestCase):
    def test_pair_model(self):
        self.assertEqual({vector(e) for e in EDGES}, set(range(1, 16)))

    def test_four_cycles(self):
        self.assertEqual(cycle_data(), (45, 512, Counter({12: 15})))

    def test_scalar_kernel(self):
        self.assertEqual(action(), ({0, OMEGA}, 512))

    def test_all_fifteen_edges(self):
        self.assertEqual(collisions(), ({0}, 1024))
