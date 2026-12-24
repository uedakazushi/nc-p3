"""Tests of the square ten numerical criterion and the binary frame count."""

import sys
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_reye_frames import (
    STANDARD, U, bounds, distribution, dual, frames, lines, pair, q,
    reflect, transform, verify_lifts)


class ReyeFrameTests(unittest.TestCase):
    def test_lifts(self):
        self.assertEqual(verify_lifts(), {2: 45, 3: 120, 6: 210, 7: 120, 10: 1})

    def test_bounds(self):
        self.assertEqual(bounds(), [[(-2, 1, -1), (-2, 2, -2)], [(2, 5, -3)],
                                    [(0, 4, 0), (2, 5, -1), (2, 6, -2)]])

    def test_frames(self):
        self.assertEqual(len(frames()), 13056)
        self.assertEqual(distribution(), {2304: 255})

    def test_lines(self):
        v = 7
        delta = {U, v, U ^ v}
        self.assertEqual(lines(STANDARD, delta), [7])
        self.assertEqual(Counter(len(lines(f, delta)) for f in frames()), {1: 13056})

    def test_symmetries(self):
        f = transform(STANDARD, 63)
        self.assertEqual(dual(f), transform(f, U))
        for a in (3, 7, 63, 127, U):
            for b in range(1 << 10):
                self.assertEqual(q(reflect(a, b)), q(b))
                self.assertEqual(pair(a, reflect(a, b)), pair(a, b))


if __name__ == '__main__':
    unittest.main()
