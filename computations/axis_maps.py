"""The Plücker system from two skew forms and tangent counts for quartic maps."""

from itertools import combinations, product
from math import comb

import sympy as sp


def plucker_pair():
    """Return the two Plücker matrices and the common evaluation equations."""
    x0, x1, y0, y1 = sp.symbols("x0 x1 y0 y1")
    a = sp.Matrix([-x1, x0])
    b = sp.Matrix([-y1, y0])
    e = sp.Matrix([[0, 1], [-1, 0]])
    tensor = sp.kronecker_product
    p = tensor(e, b*b.T) - tensor(a*a.T, e)
    dual = tensor(e, b*b.T) + tensor(a*a.T, e)
    evaluate = sp.Matrix([[x0, 0, x1, 0], [0, x0, 0, x1], [y0, y1, 0, 0], [0, 0, y0, y1]])
    return p, dual, tensor(e, e), evaluate, a, b


def degree_counts():
    """The two deformation counts obtained by using the pulled-back quotient."""
    degree_four = 16-1+(32-4+1)
    degree_two = 20-1+(1+8-5+1)
    return degree_four, degree_two+6*4


def missing_monomials():
    """Terms outside the ideal of the six Plücker forms under coordinate squaring."""
    powers = [(2, 0), (1, 1), (0, 2)]
    group = [(2*i, 2*j) for i, j in powers]
    for u in product(range(9), repeat=4):
        if sum(u) != 8:
            continue
        if not any(u[k] >= i and u[k+1] >= j for k in (0, 2) for i, j in group):
            yield u


def tangent_count(missing):
    return 6*comb(7, 3)-1-(comb(11, 3)-missing)


def support(p):
    return [p[i, j] for i, j in combinations(range(4), 2)]


if __name__ == '__main__':
    p, t, form, evaluation, _, _ = plucker_pair()
    print('Dual planes:', (p*form*t).expand() == sp.zeros(4))
    print('Intersection and degree:', 2*2, 2**3*2)
    print('Two components:', degree_counts())
    print('Tangent count at coordinate squaring:', tangent_count(len(list(missing_monomials()))))
