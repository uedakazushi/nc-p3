import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_genus_two import (
    t, octic, all_six, change, hessian, cotangent, cubic,
)


class GenusTwoTest(unittest.TestCase):
    def test_coordinate_invariance(self):
        a = (3, 1, 5, -2)
        p = sum(v*t**i for i, v in enumerate((1, 3, 0, 4, -2, 8, 5)))
        self.assertEqual(hessian(change(p, 6, a)), 121*change(hessian(p), 8, a))

    def test_six(self):
        values = all_six()
        self.assertEqual(len(values), 6)
        for p, a, b in values:
            self.assertEqual(octic(p, a), b)
            self.assertEqual(cubic(p, cotangent(p, a)), a)
            self.assertEqual((hessian(p)+p*cotangent(p, a)).expand(), b)
            self.assertEqual(sp.Poly(p, t).degree(), 5)
            self.assertEqual(sp.Poly(a, t).LC(), 3)

    def test_residues(self):
        for p, a, b in all_six():
            self.assertEqual(sp.Poly(b, t).LC(), 1)
            self.assertEqual(sp.rem(b-p.diff(t)**2, p, t), 0)
