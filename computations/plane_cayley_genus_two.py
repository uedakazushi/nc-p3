"""The normalized double-pole differential of six points and its holomorphic part."""
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_cusps import QUINTIC, CUBIC, t, octic

FACTOR = sp.Rational(6, 5)


def hessian(p):
    return (p.diff(t)**2-FACTOR*p*p.diff(t, 2)).expand()


def cotangent(p, a):
    return (FACTOR*p.diff(t, 2)-8*a).expand()


def cubic(p, q):
    return ((FACTOR*p.diff(t, 2)-q)/8).expand()


def change(p, n, matrix):
    a, b, c, d = matrix
    return sp.cancel((c*t+d)**n*p.subs(t, (a*t+b)/(c*t+d))).expand()


def mark(p, b, root):
    # Switch the point at infinity to a finite root of p.
    m = (root, 1, 1, 0)
    h = change(p, 6, m)
    scale = sp.Poly(h, t).LC()
    f = h/scale
    g = change(b, 8, m)/scale**2
    q = sp.cancel((g-hessian(f))/f)
    assert sp.Poly(q, t).degree() <= 2
    return f.expand(), cubic(f, q), g.expand()


def all_six():
    p, a = QUINTIC, CUBIC
    b = octic(p, a)
    return [(p, a, b)]+[mark(p, b, i) for i in range(5)]


if __name__ == '__main__':
    print('holomorphic numerator:', cotangent(QUINTIC, CUBIC))
    print('six inverse models:', [octic(f, h) == g.expand() for f, h, g in all_six()])
