"""Two elliptic quotients, stable curves and the special fiber of three pencils."""

import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_cayley import (
    X, a, x, t, parameter, phi, psi, hesse_j,
    hessian_and_cayleyan, degree_two, degree_three, check_pencils, pencils)
from reflection_cayley_sextic import (
    A, b, c, compare, pair_products, parameter as inverse, sextic, stable)


class CayleyTests(unittest.TestCase):
    def test_hessian_polar(self):
        hessian_and_cayleyan()
        for v in (sp.Integer(2), sp.Integer(3), sp.Integer(-1)):
            j = hesse_j(v)
            self.assertEqual(hesse_j(phi(v)), (6912-j)**3/(27*j*j))
            self.assertEqual(hesse_j(psi(v)), (j-432)**3/(729*j))
            self.assertEqual(6912/(4-parameter(j)), j)

    def test_degree_two_and_degree_three(self):
        degree_two()
        degree_three()

    def test_maps(self):
        check_pencils()
        for d in (0, 1, -3):
            for var, f in zip((t, x, X), pencils()):
                num, den = sp.fraction(sp.together(f.subs(a, d)))
                p, q = sp.Poly(num, var), sp.Poly(den, var)
                self.assertEqual(max(p.degree(), q.degree()), 4)
                self.assertEqual(p.gcd(q).degree(), 0)

    def test_specialization(self):
        u = sp.Symbol('u')
        curves = ((1-3*u)/(3*u*(u+1)), 2*(u**2-1)/(u**2+6*u+1))
        for f, n in zip(curves, (2, 3)):
            num, den = sp.fraction(sp.together(f))
            # The two signs of real infinity are the same projective value.
            values = {f.subs(u, v) for v in (-1, 0)}
            values.add(num.expand().coeff(u, 2)/den.expand().coeff(u, 2))
            self.assertEqual(len(values), n)
            crit = sp.diff(num, u)*den-num*sp.diff(den, u)
            h = sp.Poly(crit, u)
            self.assertEqual(h.degree(), 2)
            self.assertEqual(h.gcd(h.diff()).degree(), 0)
            self.assertNotEqual(h.eval(0)*h.eval(-1), 0)

    def test_stable_inverse(self):
        self.assertEqual(stable()[0], -3343680)
        self.assertEqual(inverse(sextic(a)), a**2)
        self.assertEqual(inverse(7*sextic(2).subs({b: b+c, c: 2*b-c}, simultaneous=True)), 4)
        self.assertEqual(inverse(c*b**2*(b**3+c**3)), sp.oo)

    def test_exceptional_line(self):
        f, g, slopes = compare()
        self.assertEqual(f, -A**2-3*A-3)
        self.assertEqual(g, A**3-3*A**2+2*A+2)
        self.assertNotEqual(*slopes)

    def test_negative_surface(self):
        pair_products()
        for d, j in zip((322**2, sp.Rational(-49, 8), -968, 0),
                        (sp.Rational(-1, 15), sp.Rational(2048, 3),
                         sp.Rational(64, 9), 1728)):
            self.assertEqual(sp.Integer(6912)/(4-d), j)


if __name__ == '__main__':
    unittest.main()
