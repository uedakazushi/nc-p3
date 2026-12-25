from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from negative_segre_model import LABELS, WEIGHTS, check_chart, nodes, summary


class SegreModelTest(unittest.TestCase):
    def test_nodes(self):
        self.assertEqual(len({p for _, p in nodes()}), 10)

    def test_weighted(self):
        self.assertEqual(summary(), {((1, 1, 1), 10): 4, ((1, 2, 0), 10): 2,
                                     ((2, 1, 0), 11): 4})

    def test_stable_pairs(self):
        for i, j in combinations(LABELS, 2):
            self.assertLess(WEIGHTS[i]+WEIGHTS[j], 10)
        self.assertEqual(sum(WEIGHTS), 20)

    def test_node_chart(self):
        self.assertEqual(check_chart(), 5)
