import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_septic import (  # noqa: E402
    A_H, A_S, B_H, B_R, C, CONSTANT, D, K, L, M, T, W, Z, correction,
    elliptic_test, projection, ramification,
)


class TestProductSeptic(unittest.TestCase):
    def test_equations(self):
        r, s, h = sp.symbols("r s h")
        a, b = C*(W*s+T*h), D*(W*r+h)/T
        basis = sp.Matrix([r*r, s*s, r*s, r*h, s*h])
        start = CONSTANT+2*D/T*(W*B_R+B_H)-2*C*(W*A_S+T*A_H)
        total = start.dot(basis)+(b*b-a*a).expand().subs(h*h, K*r*s+L*r*r+M*s*s)
        self.assertEqual(sp.expand(total-correction().dot(basis)), 0)

    def test_projection(self):
        p, q, n = projection()
        self.assertEqual(p, 8*T**4+20*T**3+2*T**2+18*T+18)
        self.assertEqual(q, -8*T**4-19*T**3+17*T**2+18*T)
        self.assertEqual(n.coeff(T, 12), -K*C**2*(2*C**2)**2)
        self.assertEqual(n.coeff(T, 0), K*D**2*(2*D**2)**2)
        self.assertEqual(n.diff(Z), ((T*p)**2).expand())

    def test_branch_map(self):
        self.assertEqual(ramification(), (4, 0, 0, 0, 12, 10, 16, 16))

    def test_elliptic_separation(self):
        self.assertEqual(elliptic_test(), (12, 0, 0, 12))
        with self.assertRaises(ValueError):
            elliptic_test(25)

    def test_pencil_determinants(self):
        e, dr, ds, g, a, b, c, x, y = sp.symbols("e dr ds g a b c x y")
        r, s, u, v = sp.symbols("r s u v")
        first = e*(r*u-a*s**2)-c*(s*v-b*r**2)
        second = c*(v**2-u**2-dr*r**2-ds*s**2)-g*(r*u-a*s**2)
        form = first*x+second*y
        d1 = -e**2*x**2+(2*e*g-4*c**2*b)*x*y+(4*c**2*dr-g**2)*y**2
        d2 = -c**2*x**2-4*c*e*a*x*y+4*c*(g*a-c*ds)*y**2
        self.assertEqual((sp.hessian(form, (r, u)).det()-d1).expand(), 0)
        self.assertEqual((sp.hessian(form, (s, v)).det()-d2).expand(), 0)

    def test_completion_of_square(self):
        r, s, h, mu, star = sp.symbols("r s h mu star")
        lift = W*r*s+T*r*h+s*h+mu*(h**2-K*r*s-L*r**2-M*s**2)
        branch = star-W*r*s+mu*(L*r**2+M*s**2+K*r*s)+(T*r+s)**2/(4*mu)
        square = mu*(h+(T*r+s)/(2*mu))**2
        self.assertEqual((square-branch.subs(star, lift)).expand(), 0)


if __name__ == "__main__":
    unittest.main()
