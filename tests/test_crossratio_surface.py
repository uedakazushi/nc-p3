"""Check the surface criterion and its failure on seven points of a conic."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from crossratio_surface import (configurations, intersection_table, matchings,
                                projection_kernel, triple_tangent)


class SurfaceTests(unittest.TestCase):
    def test_pairings(self):
        opts = list(matchings(tuple(range(6))))
        self.assertEqual(len(set(opts)), 15)
        for pairs in opts:
            self.assertEqual(sorted(i for p in pairs for i in p), list(range(6)))

    def test_lattice(self):
        self.assertEqual(intersection_table(), (8, sp.diag(1, *([-1]*7))))

    def test_deformations(self):
        self.assertEqual([triple_tangent(p) for p in configurations()],
                         [(k, k) for k in reversed(range(7))])

    def test_depends_only_on_center(self):
        for p in configurations():
            for z in p+[(3, 7, 8)]:
                self.assertEqual(projection_kernel(p, z), 1)

    def test_conic_obstruction(self):
        p = [(i*i, i, 1) for i in range(7)]
        self.assertEqual(projection_kernel(p, p[1]), 2)
        self.assertEqual(projection_kernel(p, (0, 1, 0)), 1)


if __name__ == '__main__':
    unittest.main()
