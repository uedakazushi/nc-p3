import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_polar import identities, sample, interpolate
from plane_cayley_cusps import QUINTIC, CUBIC, t, recover, model, conductor, u, v
from plane_cayley_genus_two import cotangent


class PolarTest(unittest.TestCase):
    def test_determinants(self):
        self.assertEqual(identities(), (0, 0))

    def test_interpolation(self):
        c, l = sp.symbols('c l')
        self.assertEqual(interpolate(), ([3, 2*c+l], 0))

    def test_cotangent(self):
        p = 101
        a = CUBIC+1
        m = conductor(recover(model(QUINTIC, a)))
        for x, y in [(65, 19), (77, 69)]:
            self.assertTrue(all(f.subs({u: x, v: y}) % p == 0 for f in m))
        q = cotangent(QUINTIC, a)
        eta = [int(q.subs(t, i))*pow(int(QUINTIC.diff(t).subs(t, i)), -1, p) % p
               for i in range(5)]
        self.assertEqual([4*i % p for i in sample(65, 19, 77, 69)], eta)
        self.assertEqual([4*i % p for i in sample(77, 69, 65, 19)], eta)
