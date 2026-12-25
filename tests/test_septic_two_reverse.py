from itertools import combinations
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_reverse import branch_form, possibilities, support, weights


class TwoReverse(unittest.TestCase):
    def test_branch(self):
        for r in range(4):
            for bad in combinations((1, 2, 3), r):
                self.assertEqual(branch_form(bad), -2*sp.eye(16))

    def test_code(self):
        self.assertEqual(weights(), [8, 16])
        self.assertTrue(all(full for h, full in possibilities()))
        self.assertEqual(support(5, True), (16, 0))

    def test_contraction(self):
        # The pullback of a fiber meets four exceptional curves once.
        form = sp.diag(0, *([-1]*16))
        for i in range(1, 5):
            form[0, i] = form[i, 0] = 1
        d = sp.Matrix([1]*5+[0]*12)
        self.assertEqual(list(form*d), [4]+[0]*16)


if __name__ == "__main__":
    unittest.main()
