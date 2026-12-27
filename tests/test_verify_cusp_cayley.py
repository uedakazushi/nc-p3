"""Regression tests for the two-isogeny, the Fricke coordinate and three conic values."""
import unittest

from computations.verify_cusp_cayley import branch_evaluations, fricke, hadamard


class CuspCayleyTest(unittest.TestCase):
    def test_isogeny_and_fricke(self):
        self.assertEqual(fricke(), (0, 0))

    def test_cubic_and_reciprocals(self):
        self.assertEqual(hadamard(), (0, 0, 0, 0))

    def test_projection_and_squaring(self):
        self.assertEqual(branch_evaluations(), (0, 0, 0))
