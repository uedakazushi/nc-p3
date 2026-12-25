"""Polar and Hessian determinants on the Segre cubic, and a cotangent normalization."""
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_segre import G, V, segre

DG = sp.Matrix([G.diff(x) for x in V])
HG = sp.hessian(G, V)


def delta(pts):
    return sp.prod(a*d-b*c for (a, b), (c, d) in combinations(pts, 2))


def normalize(x, y, z):
    return [(1, 0), (0, 1), (1, 1), (1, x), (1, y), (1, z)]


@cache
def identities():
    x, y, z, u, v, w = sp.symbols('x y z u v w')
    left, right = normalize(x, y, z), normalize(u, v, w)
    sub = dict(zip(V, segre(left)))
    polar = DG.subs(sub).dot(segre(right))
    matrix = sp.Matrix([[a*a*c, a*b*c, b*b*c, a*a*d, a*b*d, b*b*d]
                        for (a, b), (c, d) in zip(left, right)])
    h = HG.subs(sub).det(method='domain-ge')
    return (polar+matrix.det(method='domain-ge')).expand(), (h-8*delta(left)).expand()


def sample(x, y, z, w):
    # The two ordinary nodes in the quintic sample with a=t^3*3+t^2+2t+2, modulo 101.
    p = 101
    roots = sp.symbols('t0:5')
    base = [(1, t) for t in roots]+[(0, 1)]
    data = [(2*i-x, i*i-y) for i in range(5)]+[(z-x, w-y)]
    point = segre(base)
    sub = dict(zip(roots, range(5)))
    h = DG.subs(dict(zip(V, point)))
    d = h.jacobian(roots).subs(sub)
    a = segre(data)
    polar = h.subs(sub).dot(a)

    def reduce(f):
        n, m = f.as_numer_denom()
        return int(n)*pow(int(m), -1, p) % p

    return [reduce(v/polar-sp.Rational(2, 5)*sum(
        sp.Rational(1, i-k) for k in range(5) if k != i)) for i, v in enumerate(a.T*d)]


def interpolate():
    t, e, delta0, c, l = sp.symbols('t e d c l')
    p = t**5+c*t**4+sum(v*t**i for i, v in enumerate(sp.symbols('p:4')))
    u = (t-e)**2-delta0
    pe = sp.cancel((p-p.subs(t, e))/(t-e))
    b = (pe.diff(t)+u*(2*t+e+c+2*l)-p.subs(t, e)/delta0)/2
    s = (t-e)*(2*t+e+c+2*l)+p.subs(t, e)/(delta0*(e-t))
    return sp.Poly(b, t).all_coeffs()[:2], sp.cancel(2*(t-e)*b-p.diff(t)-u*s+p/(t-e))


if __name__ == '__main__':
    print('determinant differences:', identities())
    print('leading coefficients and interpolation:', interpolate())
    print('normalized log derivatives:', sample(65, 19, 77, 69))
