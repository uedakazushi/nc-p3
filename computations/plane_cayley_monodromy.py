"""Symbolic checks for the two branch loci and collisions of critical values."""

from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_critical import X, hesse


def parameter(a):
    return sp.cancel((1+2*a**3)/(3*a**2))


def forms():
    u, v, w, p, q, r = sp.symbols('u v w p q r')
    s = sp.Matrix([[u, r, q], [r, v, p], [q, p, w]])
    _, m = hesse()
    t = sp.symbols('t')
    quadratic = (m+t*s).det().expand().coeff(t, 1)
    coeffs = sp.Poly(quadratic, *X).coeffs()
    return sp.Matrix(coeffs).jacobian([u, v, w, p, q, r])


def collision():
    a, b, c, d, e, f, z, w, v = sp.symbols('a b c d e f z w v')
    h = sp.Matrix([[a, b, c], [b, d, e], [c, e, f]])
    u = sp.Matrix([[z, w, 0], [w, v, 0], [0, 0, 0]])
    return tuple(sp.expand((u+sign*h).det()-(h.adjugate()*u).trace()
                           - sign*(h.det()+f*(z*v-w*w))) for sign in (-1, 1))


if __name__ == '__main__':
    print('Hesse parameters:', parameter(sp.Integer(2)), parameter(-sp.Rational(17, 24)))
    print('quadratic terms determinant:', forms().det())
    print('collision identities:', collision())
