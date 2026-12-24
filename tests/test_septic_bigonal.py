"""Even subsets, pairings, normalization kernels and singular fibers."""

from math import prod
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from septic_bigonal import examples, kernels, mask, normalize, pair_space, pairing, span, types


class BigonalTests(unittest.TestCase):
    def test_pair_space(self):
        self.assertEqual(pair_space(), (28, 64, 35))
        with self.assertRaises(ValueError):
            normalize(7)

    def test_commutators(self):
        self.assertEqual(pairing(mask(1, 2), mask(2, 3)), 1)
        self.assertEqual(pairing(mask(1, 2), mask(3, 4)), 0)
        self.assertEqual(mask(1, 2) ^ mask(2, 3), mask(1, 3))

    def test_numbers(self):
        self.assertEqual(list(kernels()), [
            (0, 1, 1, 1), (1, 28, 28, 2), (2, 210, 210, 4),
            (3, 420, 105, 8), (4, 105, 105, 8)])
        self.assertEqual([prod(types(k)) for k in range(5)], [8, 4, 2, 1, 1])

    def test_fourth_pair(self):
        v = [mask(2*i, 2*i+1) for i in range(4)]
        self.assertEqual(span(v[:3]), span(v))
        self.assertEqual(len(span(v[:2])), 4)

    def test_splits(self):
        self.assertEqual(list(examples()), [
            (0, {1: 4, 2: 8, 4: 2}, [(1, 3)]*2),
            (1, {1: 4, 2: 8, 4: 2}, [(2, 2)]*2),
        ])


if __name__ == '__main__':
    unittest.main()
