from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_isogeny import degree_four, deck, dual, rational_conic


class SepticIsogeny(unittest.TestCase):
    def test_deck(self):
        p = sp.symbols("j u v")
        orbit = []
        q = p
        for _ in range(4):
            orbit.append(q)
            self.assertEqual(sp.prod(p), sp.prod(q))
            q = deck(q)
        self.assertEqual(q, p)
        self.assertEqual(len(set(orbit)), 4)

    def test_branch_pairs(self):
        e = sp.Symbol("e")
        self.assertEqual(degree_four(), (0, e**2+4, -4*e**2))

    def test_dual(self):
        self.assertEqual(dual(), (0, 0, 0, 1))
        self.assertEqual(rational_conic(), 0)


if __name__ == "__main__":
    unittest.main()
