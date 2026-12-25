"""A plane sextic with five ordinary cusps and two ordinary nodes."""
from functools import cache
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_sextic import (
    x, t, r, u, v, P, MONOMIALS, map_matrix, conductor, incidence, branch,
)

QUINTIC = sp.prod(t-i for i in range(5))
CUBIC = 3*t**3+t**2+2*t+1
NET = sp.Matrix([21*u**2-u*v-35*u*x-64*v*x+104*x**2,
                 -2*u**2+20*u*v+104*u*x-4*v**2-132*v*x, u**2+24*u*x])


def model(p, a):
    return (a*(r-t)**2+p.diff(t)*(r-t)+2*p).expand()


def octic(p, a):
    return (p.diff(t)**2-8*a*p).expand()


def recover(d):
    h = sp.Poly(d, t, r)
    vec = sp.Matrix([h.nth(i, j) for i in range(5) for j in range(3)])
    matrix = map_matrix()
    ids = matrix.rref()[1]
    a = sp.zeros(18, 1)
    for i, q in zip(ids, matrix[:, ids].inv()*vec):
        a[i] = q
    return a.reshape(3, 6)*sp.Matrix(MONOMIALS)


@cache
def example():
    d = model(QUINTIC, CUBIC)
    assert incidence(NET) == d
    b = octic(QUINTIC, CUBIC)
    assert b == branch(NET)
    g = list(sp.groebner(conductor(NET), v, u, modulus=P))
    assert len(g) == 2 and g[0].diff(v) == 1
    h = sp.prod(u-2*i for i in range(5))
    assert sp.Poly(g[1]-(u*u-21*u+23)*h, u, modulus=P).is_zero
    assert sp.Poly(4*g[0].subs(v, u*u/4), u, modulus=P).gcd(
        sp.Poly(g[1], u, modulus=P)) == sp.Poly(h, u, modulus=P)
    return sp.discriminant(b, t) % P, sp.discriminant(g[1], u) % P


if __name__ == '__main__':
    print('branch and conductor discriminants:', example())
