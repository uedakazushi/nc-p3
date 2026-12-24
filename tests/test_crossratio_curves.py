"""Four-point degrees and the elliptic inverse from pair collisions."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from crossratio_curves import five, recovery, seven, six


class CrossRatioTests(unittest.TestCase):
    def test_restrictions(self):
        self.assertEqual(five(), ((15, 10), 10))
        self.assertEqual(six(), ((60, 25), 24))

    def test_seven(self):
        self.assertEqual(list(seven()), [((1,)*7, 21, 0)])

    def test_simultaneous_pairs(self):
        for n, profile in [(7, {3: 7}), (8, {3: 4, 4: 4}), (12, {5: 6, 6: 6})]:
            self.assertEqual(recovery(list(range(3, 3+n)), n), (list(range(n)), 6, profile))

    def test_no_simultaneous_pairs(self):
        points = [2**k for k in range(8)]
        self.assertEqual(recovery(points, 300), ([x-1 for x in points], 2, {1: 28}))

    def test_distinct_points(self):
        with self.assertRaises(ValueError):
            recovery(range(9), 8)


if __name__ == '__main__':
    unittest.main()
