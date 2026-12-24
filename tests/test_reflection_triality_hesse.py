"""Check the pencil formula, including its two collisions."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_triality_hesse import (
    U, b, coordinates_check, determinant_check, hessian_check, k, p, q, ratio,
    reduce_w, w, x)


class TrialityHesse(unittest.TestCase):
    def test_net(self):
        f = determinant_check()
        self.assertEqual(sp.expand(sp.discriminant(f, U)+27*(
            (27+b**3-27*k**2/4)**2-108*b**3)), 0)
        for t in (2, -2):
            self.assertEqual(sp.expand(f.subs({b: 3*t*t, k: -2+2*t**3})
                                       -(U+6*t)*(U-3*t)**2), 0)

    def test_hessian_and_cubic(self):
        phi = coordinates_check()
        j = hessian_check()
        self.assertEqual(sp.cancel(j.subs(p, phi.subs(x, p)) -
                                   (6912-j)**3/(27*j**2)), 0)
        self.assertEqual(sp.cancel((phi.subs(x, p)-phi.subs(x, q))*3*p*p*q*q -
                                   (q-p)*(p**2*q**2+4*(p+q))), 0)

    def test_tetrahedron(self):
        f = ratio(x, p, q)
        self.assertEqual(sp.cancel(f*ratio(x, q, p)-1), 0)
        for g in (lambda u: (u+2)/(u-1), lambda u: w*u):
            num = sp.fraction(sp.together(f-ratio(g(x), g(p), g(q))))[0]
            self.assertEqual(reduce_w(num), 0)

    def test_two_collisions(self):
        def split(l, m):
            A, B = map(lambda f: sp.Poly(f, x), sp.fraction(ratio(x, l, m)))
            self.assertEqual(A.gcd(B).degree(), 0)
            self.assertEqual((A.degree(), B.degree()), (4, 4))
            return tuple(f.gcd(f.diff()).degree() for f in (A, B, A+B))
        a, c = sp.Integer(3), sp.Integer(5)
        h = (4-a**3)/(3*a**2)
        self.assertEqual(split(a, c), (0, 0, 0))
        self.assertEqual(split(a, h)[:2], (1, 0))
        self.assertEqual(split(h, a)[:2], (0, 1))
        for l, m in ((a, 1), (1, a)):
            A, B = map(lambda f: sp.Poly(f, x), sp.fraction(ratio(x, l, m)))
            self.assertEqual(A.gcd(B).degree(), 1)

    def test_even_lift(self):
        # For p=phi(q) the additional value z=-1 is ratio=-1/3.
        phi_q = (4-q**3)/(3*q**2)
        for left, right in ((phi_q, q), (q, phi_q)):
            ratio_value = ratio(x, left, right)
            A, B = sp.fraction(sp.together(ratio_value))
            f = sp.Poly(3*A+B if right == q else A+3*B, x)
            h = f.gcd(f.diff())
            self.assertEqual(h.degree(), 2)
            self.assertEqual(h.gcd(h.diff()).degree(), 0)
            self.assertTrue(f.rem(h**2).is_zero)


if __name__ == '__main__':
    unittest.main()
