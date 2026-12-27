"""Regression checks for the exceptional cubic and its Veronese algebra."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
import verify_elliptic_nine as e


class EllipticNineTests(unittest.TestCase):
    def test_coefficients(self):
        self.assertEqual(e.q*e.q + e.q + 1, e.ZERO)
        self.assertEqual(e.q/(e.q+1)*(e.q+1), e.q)
        with self.assertRaises(ZeroDivisionError):
            _ = e.ONE / e.ZERO

    def test_eisenstein_multiplier(self):
        e.check_multiplier()

    def test_graph(self):
        for relation in e.RELATIONS:
            self.assertFalse(e.graph(relation))
            self.assertFalse(e.multiply(relation))
        self.assertTrue(e.graph({"ab": 1, "ba": -e.q*e.q}))
        self.assertFalse(e.graph(e.G))
        self.assertTrue(e.multiply(e.G))

    def test_rewriting(self):
        for n in range(10):
            self.assertEqual(len(e.basis(n)[1]), (n+1)*(n+2)//2)
        for relation in e.RELATIONS:
            for x in e.LETTERS:
                self.assertFalse(e.multiply(x, relation, x))

    def test_parameters(self):
        self.assertTrue(e.normality())
        self.assertNotEqual(e.multiply("aaa", "aaz"), e.multiply("aaz", "aaa"))

    def test_quotient(self):
        self.assertEqual([len(e.quotient(n)) for n in range(8)], [1, 3, 6, 7, 6, 3, 1, 0])
        for i, words in enumerate(e.QUOTIENT_BASIS):
            self.assertEqual(e.quotient(i), words)

    def test_branch_equation(self):
        self.assertFalse(e.equation())
        self.assertTrue(e.multiply(e.G, e.G, e.G))


if __name__ == "__main__":
    unittest.main()
