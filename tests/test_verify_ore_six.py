"""Tests for the fifteen distinct elliptic pencils of the six-line model."""
import unittest
from fractions import Fraction

from computations.verify_ore_six import projection, verify


class OreSix(unittest.TestCase):
    def test_opposite_pairs(self):
        self.assertEqual(projection(0, 1), (Fraction(-3, 16), 12, Fraction(1, 12)))
        self.assertEqual(projection(2, 3),
                         (Fraction(70, 51), Fraction(6, 5), Fraction(5, 6)))

    def test_six_line_configuration(self):
        result = verify()
        self.assertEqual(len(set(result.values())), 15)
        self.assertEqual(sum(len(set(t)) == 2 for t in result.values()), 2)


if __name__ == "__main__":
    unittest.main()
