"""Quadrics through six points of a twisted cubic, and the Segre projection quartic."""
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_polar import V, DG, G, segre
from plane_cayley_cusps import QUINTIC, CUBIC, t
from plane_cayley_genus_two import cotangent


def nu(x):
    return sp.Matrix([1, x, x**2, x**3])


def matrix(p, q):
    a = sp.Poly(p, t)
    b = sp.Poly(q, t)
    r = sp.Symbol('r')
    h = (t-r)**2*(b.nth(2)*t*r+b.nth(1)*(t+r)/2+b.nth(0))
    h = sp.Poly(h, t, r)
    return sp.Matrix(4, 4, lambda i, j:
                     a.nth(i+j)*comb(3, i)*comb(3, j)/comb(6, i+j)+h.nth(i, j)/8)


@cache
def projection():
    roots = sp.symbols('w0:5')
    x = segre([(1, z) for z in roots]+[(0, 1)])
    v = dict(zip(roots, range(5)))
    y = sp.Matrix([0, *sp.symbols('a b c d')])
    d = DG.subs(dict(zip(V, x))).dot(y)
    s = d.subs(v)
    l = DG.subs(dict(zip(V, y))).dot(x.subs(v))
    h = (l**2-4*s*G.subs(dict(zip(V, y)))).expand()
    a = []
    for i, z in enumerate(roots):
        term = sum(sp.Rational(1, i-j) for j in range(5) if j != i)
        a.append((4*QUINTIC.diff(t).subs(t, i)*(d.diff(z).subs(v)-sp.Rational(2, 5)*term*s)).expand())
    q = sp.interpolate(list(enumerate(a[:3])), t).expand()
    assert all((q.subs(t, i)-b).expand() == 0 for i, b in enumerate(a))
    return matrix(s*QUINTIC, q), h


def ratio():
    m, h = projection()
    return sp.cancel(m.det(method='domain-ge')/h)


def example():
    m = matrix(QUINTIC, cotangent(QUINTIC, CUBIC))
    pts = [nu(i) for i in range(5)]+[sp.Matrix([0, 0, 0, 1])]
    return m.det(), sum(a.dot(m*b) == 0 for a, b in combinations(pts, 2))


if __name__ == '__main__':
    print('determinant ratio:', ratio())
    print('sample determinant and contained chords:', example())
