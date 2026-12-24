"""Interpolation along a fixed plane cubic and its normal image."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from crossratio_threefold import (interpolate, marks, normal_directions,
                                  normal_matrix, pt)


class ThreefoldTests(unittest.TestCase):
    def test_divisor_of_marks(self):
        self.assertEqual((sum(marks), sum(marks[:-1])), (0, 3))
        self.assertEqual(len(set(map(pt, marks))), 7)
        self.assertEqual(len(set(pt(i)[0] for i in marks)), 5)
        self.assertEqual(len(set(pt(i)[1] for i in marks)), 7)

    def test_two_pencils(self):
        self.assertEqual(interpolate(0), (5, 5))
        self.assertEqual(interpolate(1), (5, 6))

    def test_third_bundle(self):
        self.assertEqual(interpolate(3), (6, 6))

    def test_marked_poles(self):
        R = normal_matrix()
        for j, i in enumerate(marks):
            self.assertEqual(R[:, j]/R[0, j], sp.Matrix([1, *pt(i)]))

    def test_generic_pole(self):
        self.assertEqual(normal_directions(), (0, 0, 0))


if __name__ == '__main__':
    unittest.main()
