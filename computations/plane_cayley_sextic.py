"""Plane sextics, their normalizations of type (4,2), and the conductor ideals."""
from functools import cache
from itertools import combinations_with_replacement

import sympy as sp

x, u, v, t, r, z, s = sp.symbols('x u v t r z s')
X = sp.Matrix([x, u, v])
P = 101
MONOMIALS = [i*j for i, j in combinations_with_replacement(X, 2)]
EXAMPLE = sp.Matrix([[3, 1, -1, 1, 3, -4], [0, 7, 2, -1, 4, 2], [0, 1, 3, 2, 4, -2]])


def evaluate(F):
    return F[0]*t*t-F[1]*t+F[2]


def incidence(F):
    return evaluate(F).subs({x: 1, u: t+r, v: t*r}).expand()


@cache
def map_matrix():
    def column(i, m):
        d = sp.Poly(incidence(sp.eye(3)[:, i]*m), t, r)
        return [d.nth(j, k) for j in range(5) for k in range(3)]

    return sp.Matrix([column(i, m) for i in range(3) for m in MONOMIALS]).T


def conductor(F):
    p, q, h = F.subs(x, 1)
    return h-v*p, u*p-q


def sextic(F):
    a, b = conductor(F)
    return (a*a+u*a*b+v*b*b).expand()


def branch(F):
    d = sp.discriminant(incidence(F), r).expand()
    q = t*t*x-t*u+v
    g = sp.hessian(z*q-evaluate(F), [z, x, u, v]).det().expand()
    assert d == g
    return d


@cache
def example():
    F = EXAMPLE*sp.Matrix(MONOMIALS)
    g = sp.Poly(branch(F), t, modulus=P)
    a, b = conductor(F)
    basis = sp.groebner([a, b], u, v, modulus=P)
    last = sp.Poly(list(basis)[-1], v, modulus=P)
    d = u*u-4*v
    diag = sp.groebner([a, b, d], u, v, modulus=P)
    assert list(diag) == [u, v]
    return (g.degree(), g.gcd(g.diff()).degree(), last.degree(),
            last.gcd(last.diff()).degree(), sp.Poly(sextic(F), u, v).total_degree())


if __name__ == '__main__':
    print('rank:', map_matrix().rank())
    print('branch, common, conductor, common, sextic:', example())
