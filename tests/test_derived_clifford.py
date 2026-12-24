import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from derived_clifford import (  # noqa: E402
    X, clifford_product, linear_syzygies, residue_on_cubic, volume_matrix,
)


class TestDerivedClifford(unittest.TestCase):
    def test_rank_two(self):
        values = (2, 5, 0, 0)
        self.assertEqual(clifford_product(3, 3, values), (-10, 0))
        self.assertEqual(clifford_product(5, 5, values), (0, 0))

    def test_degenerate_volume(self):
        matrix = volume_matrix((1, 0, 0, 0))
        self.assertEqual(matrix.inv(), matrix.T)

    def test_image_of_contraction(self):
        self.assertEqual(linear_syzygies({(0, 2): -2, (4, 7): 1}),
                         (64, tuple(range(20))))
        with self.assertRaises(ValueError):
            linear_syzygies({(0, 10): 2})

    def test_cubic(self):
        t = sp.Rational(2, 3)
        self.assertEqual(residue_on_cubic(t, t).expand(), X-t)
        with self.assertRaises(ValueError):
            residue_on_cubic(1, 1)
