"""Symbolic identities for the two-polarization loci."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

import cubic_four_roots as four


class FourRootTests(unittest.TestCase):
    def test_hesse(self):
        four.check_hesse()

    def test_shift(self):
        four.check_shifts()

    def test_special_rows(self):
        four.check_special()

    def test_regular_rows(self):
        left, right = four.coefficient_identities()
        self.assertEqual(left.subs(four.T, 2), four.factor(2560)/3)
        self.assertEqual(right.subs(four.T, 2), -2560)

    def test_one_or_two(self):
        self.assertEqual(four.example(), [(1,), (1,), (1,)])


if __name__ == "__main__":
    unittest.main()
