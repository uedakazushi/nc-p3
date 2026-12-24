import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_sections import (  # noqa: E402
    COORDS, POLAR, node_chart, rank_at_degree, symmetric_forms,
)


class TestProductSections(unittest.TestCase):
    def test_edge(self):
        q = symmetric_forms()
        self.assertTrue(all(m == m.T and m[0, 0] == 0 for m in q))
        self.assertEqual(sp.Matrix([list(m) for m in q+[POLAR]]).rank(), 5)
        self.assertEqual(POLAR[1, 2]-POLAR[2, 1], 2*POLAR[0, 0])

    def test_pairs(self):
        poly, bad = node_chart()
        self.assertTrue(poly.is_sqf)
        self.assertEqual((poly.degree(), poly.LC(), poly.TC(), bad), (10, 256, -504, 0))

    def test_macaulay(self):
        forms = [sp.Poly(z**2, *COORDS) for z in COORDS]
        self.assertEqual(rank_at_degree(forms, 4), (34, 35))
        self.assertEqual(rank_at_degree(forms, 5), (56, 56))
        with self.assertRaises(ValueError):
            rank_at_degree(forms, 5, prime=12)
