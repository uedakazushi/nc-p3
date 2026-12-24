"""Partial sums, two-torsion flags and the quotient of configurations."""

import sys
import unittest
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from negative_prym import check_flags, check_torsion, decompositions, inversion


class PrymTests(unittest.TestCase):
    def test_decompositions(self):
        self.assertEqual(check_flags(), [(90, 0), (24, 12), (6, 4)])
        with self.assertRaises(ValueError):
            list(decompositions(3))

    def test_equal_bundles(self):
        self.assertEqual(check_torsion((0, 4)), {1: 1092})

    def test_unequal_bundles(self):
        for d in product((0, 2), range(0, 8, 2)):
            if d not in ((0, 0), (0, 4)):
                self.assertEqual(check_torsion(d), {1: 124, 2: 968})

    def test_exchange(self):
        self.assertEqual(inversion()[0], 1)


if __name__ == '__main__':
    unittest.main()
