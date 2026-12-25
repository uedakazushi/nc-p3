from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_gluing import chern, pair


class TwoGluing(unittest.TestCase):
    def test_chern(self):
        self.assertEqual(chern(), (-1, -2, -1, 2))

    def test_two_distinct(self):
        x = sp.Symbol("x")
        self.assertEqual(sp.gcd(pair(2), pair(-2)), 1)
        for b in (2, -2):
            self.assertEqual(pair(b), x**2-2*b*x-1)

    def test_marked_involution(self):
        x = sp.Symbol("x")
        self.assertEqual(sp.cancel(x**2*pair(2).subs(x, 1/x)+pair(-2)), 0)


if __name__ == "__main__":
    unittest.main()
