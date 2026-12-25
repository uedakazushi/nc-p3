import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_cusps import (
    t, r, QUINTIC, CUBIC, NET, recover, example, model, octic,
)


class CuspTest(unittest.TestCase):
    def test_discriminants(self):
        self.assertEqual(example(), (38, 83))

    def test_inverse(self):
        self.assertEqual(recover(model(QUINTIC, CUBIC)), NET)

    def test_normal_form(self):
        p = t**5+sum(w*t**i for i, w in enumerate(sp.symbols('p0:5')))
        a = 3*t**3+sum(w*t**i for i, w in enumerate(sp.symbols('a0:3')))
        d = model(p, a)
        self.assertEqual(sp.Poly(d, t, r).degree_list(), (4, 2))
        self.assertEqual((d.subs(r, t)-2*p).expand(), 0)
        self.assertEqual((d.diff(t)-d.diff(r)).subs(r, t).expand(), 0)
        self.assertEqual(sp.Poly(octic(p, a), t).LC(), 1)
        self.assertEqual(sp.discriminant(d, r).expand(), octic(p, a))
