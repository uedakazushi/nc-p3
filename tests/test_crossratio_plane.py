"""Boundary positions, cross-ratio degrees, nodes and cusps."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from crossratio_plane import configurations, conic_projection, degree_table


class PlaneTraceTests(unittest.TestCase):
    def test_all_numbers_of_triples(self):
        self.assertEqual([degree_table(p) for p in configurations()],
                         [(r, 4*r, 35-4*r) for r in range(6, -1, -1)])

    def test_node(self):
        self.assertEqual(conic_projection(), sp.Rational(1, 120))

    def test_cusp(self):
        self.assertEqual(conic_projection(True), 1)

    def test_center_line(self):
        points = next(configurations())
        points[0] = (-2, 1, 0)
        with self.assertRaisesRegex(ValueError, 'center line'):
            degree_table(points)

    def test_six_conic(self):
        points = [(i*i, i, 1) for i in range(7)]
        with self.assertRaisesRegex(ValueError, 'conic'):
            degree_table(points)


if __name__ == '__main__':
    unittest.main()
