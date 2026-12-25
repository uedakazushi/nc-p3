from itertools import combinations
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_kummer import cycle, euler, pencil_action, profiles


class TwoKummer(unittest.TestCase):
    def test_cycles(self):
        for n in (2, 4):
            form = cycle(n)
            self.assertEqual(form*sp.ones(n, 1), sp.zeros(n, 1))
            self.assertEqual((-form[1:, 1:]).det(), n)

    def test_profiles(self):
        for r in range(4):
            for bad in combinations((1, 2, 3), r):
                self.assertEqual(euler(bad), 24)
                self.assertEqual(len(profiles(bad)), 12-2*r)
                for i, j in combinations(range(4), 2):
                    separated = sum(v[i] != v[j] for v in profiles(bad))
                    self.assertEqual(separated, 2*(r-int((i ^ j) in bad)))

    def test_fixed(self):
        a, b, c = pencil_action()
        poly = sp.Poly(a*b*c, sp.Symbol("z"))
        self.assertTrue(poly.is_sqf)
        self.assertEqual(poly.degree(), 5)  # one more simple point at infinity


if __name__ == "__main__":
    unittest.main()
