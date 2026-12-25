"""Check smoothness, ramification and the involution on a rank four quadric."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_prym import A, B, C, X, T, model, smooth, segre_exchange


class PrymTest(unittest.TestCase):
    def test_quartic(self):
        self.assertTrue(smooth(model()[0]))
        self.assertFalse(smooth(model(a=A, b=B, c=B)[0]))

    def test_branch(self):
        d = sp.Poly(model()[1], T)
        self.assertEqual(d.degree(), 6)
        self.assertTrue(d.is_sqf)
        pencil = A+2*T*B+T**2*C
        self.assertEqual(pencil.row_join(sp.zeros(3, 1)).rank(), 3)
        for factor, power in d.factor_list()[1]:
            self.assertEqual(power, 1)
            self.assertEqual(sum(factor.div(sp.Poly(p, T))[1].is_zero
                                 for p in pencil.diagonal()), 1)

    def test_exchange(self):
        x, y, z = X
        self.assertEqual(segre_exchange(), (True, x*y-z*z+sp.Symbol('l')**2))
