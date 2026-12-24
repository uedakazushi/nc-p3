"""Exact lattice and web tests for the six-line triangle locus."""

import sys
import unittest
from fractions import Fraction
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_triangles import attachments, common_marking, glue, marks, verify_web, web


class TriangleTests(unittest.TestCase):
    def test_glue(self):
        self.assertEqual(glue(), [0, Fraction(7, 8), Fraction(3, 2), Fraction(7, 8)])

    def test_marks(self):
        self.assertEqual(len(set(marks())), 10)
        self.assertEqual(common_marking(), (9, 6))
        self.assertEqual(attachments(), (10, 90))

    def test_transverse(self):
        for data in [[(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (5, 1)],
                     [(n, 1) for n in [-1, -2, -3, 1, 2, 3]],
                     [(n, 1) for n in [-1, 1, -2, 2, -3, 3]]]:
            self.assertEqual(len(verify_web(data)), 10)

    def test_repeated(self):
        with self.assertRaises(ValueError):
            web([(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (-5, -5)])

    def test_swapping(self):
        data = [(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (5, 1)]
        a, x, y = web(data)
        b, y1, x1 = web(data[3:]+data[:3])
        p = sp.eye(4)[:, [0, 1, 3, 2]]
        self.assertEqual((p*x, p*y), (x1, y1))
        self.assertEqual(tuple(p.T*m*p for m in a), b)


if __name__ == '__main__':
    unittest.main()
