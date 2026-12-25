import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_quadric import (
    COORDS, A, P, t, marked_forms, contact, determinant, smooth, octic, mod,
)


class QuadricTest(unittest.TestCase):
    def test_example(self):
        self.assertEqual(contact(), (57, 100, 14400, True))
        self.assertEqual(A.subs(t, 5), sp.Rational(18769, 240))
        self.assertEqual(A.diff(t).subs(t, 5), sp.Rational(1127647, 14400))

    def test_all_markings(self):
        for p, a, b in marked_forms():
            self.assertEqual(octic(p, a), b)
            n, g = determinant(p, a)
            self.assertTrue(smooth(g, COORDS))
            h = sp.Poly(g.subs(dict(zip(COORDS, [t*t, -t, 1]))), t, modulus=P)
            self.assertEqual(int(h.LC()) % P, int(n)**2 % P)
            self.assertEqual([int(h.monic().nth(i)) % P for i in range(9)],
                             [mod(sp.Poly(b, t).nth(i)) for i in range(9)])

    def test_nodal_cover(self):
        for _, _, b in marked_forms():
            h = sp.Poly(b, t)
            self.assertEqual(h.gcd(h.diff()).degree(), 1)
