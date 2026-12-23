"""Intrinsic two-pencil comparison, independent of a choice of common frames."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from verify_sklyanin_pencils import (B, O2, T, add_point, compare_projections, first_pencil,
                                      graph_matrix, neg_point, pc, rational_edge)


class PencilTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.first = first_pencil()

    def test_pencil_involution(self):
        self.assertEqual(len(set(self.first.values())), 22)
        for z in pc.points:
            self.assertEqual(self.first[z], self.first[pc.neg(z)])

    def test_coefficient_ranks(self):
        self.assertEqual(compare_projections(pc.e, self.first), [3, 3, 3, 3])
        self.assertEqual(compare_projections((23, 22), self.first), [2, 2, 2])

    def test_rational_graph_and_different_vertex_matchings(self):
        self.assertEqual(add_point(T, T), O2)
        self.assertIsNone(add_point(B, B))
        r, s = rational_edge(T), rational_edge(neg_point(T))
        k = graph_matrix()
        self.assertEqual(k*r.T, sp.zeros(k.rows, 6))
        self.assertEqual(k*s.T, sp.zeros(k.rows, 6))
        self.assertEqual(r.col_join(s).rank(), 8)
        self.assertEqual(r.rows+s.rows-8, 4)
