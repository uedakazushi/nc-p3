"""The conic of unstable lines and the rank-two lifts of a quintic pencil.

The example from product_dynamics is used over Q. No root approximation.
The six coefficients of a ternary quadric are in lexicographic order.
"""
from functools import reduce
from itertools import combinations, combinations_with_replacement

import sympy as sp

from product_dynamics import FIRST, SECOND, U, quintic

X = sp.symbols("x:3")
MONOMIALS = tuple(a*b for a, b in combinations_with_replacement(X, 2))
CONIC = X[0]*X[2]-X[1]**2


def trace_free(field):
    """Four times the divergence-free representative, a 6 by 3 matrix."""
    div = sum(sp.diff(f, x) for f, x in zip(field, X, strict=True))
    columns = [sp.Poly(4*f-div*x, *X) for f, x in zip(field, X, strict=True)]
    return sp.Matrix([[p.coeff_monomial(m) for p in columns] for m in MONOMIALS])


def vector_field(matrix):
    # On (s^2,st,t^2), x0*x2 is the same as x1^2.
    return trace_free(matrix*sp.Matrix([m for m in MONOMIALS if m != X[1]**2]))


def central_matrix(first=FIRST, second=SECOND):
    ker = [trace_free(CONIC*sp.eye(3).col(j)) for j in range(3)]
    operators = ker+[vector_field(first), vector_field(second)]
    return sp.Matrix.hstack(*(operator*sp.Matrix(U) for operator in operators))


def minors(matrix):
    """Maximal minors of a tall matrix."""
    r, c = matrix.shape
    if r < c:
        raise ValueError("expected at least as many rows as columns")
    for rows in combinations(range(r), c):
        yield matrix[list(rows), :].det(method="domain-ge")


def unstable():
    """Compute the ideal on x0=1. Reversal deals with x2=1."""
    b, c = X[1:]
    columns = []
    for u in [[-b, 1, 0], [-c, 0, 1]]:
        columns.extend([[0]*i+u+[0]*(2-i) for i in range(3)])
    m = sp.Matrix(columns)
    h = sp.groebner(list(minors(m)), c, b, domain=sp.QQ)
    missing = sp.Matrix([[0]*i+[1]+[0]*(4-i) for i in (0, 1, 2, 2, 3, 4)])
    return list(h), missing.rank()


def affine_ideal(matrix):
    """Eliminate u0 with u2=1 and check that no point lies at infinity."""
    a, b, c = U
    fs = list(minors(matrix))
    if all(f.subs({a: 1, b: 0, c: 0}) == 0 for f in fs):
        raise ValueError("point at infinity")
    if sp.degree(reduce(sp.gcd, (f.subs({b: 1, c: 0}) for f in fs)), a) != 0:
        raise ValueError("point at infinity")
    polys = [f.subs(c, 1) for f in fs]
    gb = sp.groebner(polys, a, b, order="grevlex", domain=sp.QQ)
    return gb.fglm(order="lex")


def central_certificate(first=FIRST, second=SECOND):
    """Return length, number of points and rank of powers of the pencil ratio."""
    a, b, c = U
    m = central_matrix(first, second)
    gb = affine_ideal(m)
    if len(gb) != 2 or gb[0].diff(a) != 1 or gb[1].has(a):
        raise ArithmeticError("projection to u1 does not separate")
    h = sp.Poly(gb[1], b, domain=sp.QQ)
    if gb.reduce(quintic(first, second).as_expr().subs(c, 1))[1] != 0:
        raise ArithmeticError("point off the quintic")
    # Cramer's rule in Q[u1]/h. The coefficients of first and second
    # must both be invertible; the quotient must generate the whole algebra.
    def rem(poly):
        return sp.Poly(gb.reduce(poly.subs(c, 1))[1], b, domain=sp.QQ)

    for rows in combinations(range(6), 4):
        d = rem(m[list(rows), :4].det(method="domain-ge"))
        if d.gcd(h).degree() == 0:
            n = -rem(m[list(rows), [0, 1, 2, 4]].det(method="domain-ge"))
            break
    else:
        raise ArithmeticError("no common chart")
    if n.gcd(h).degree() != 0:
        raise ArithmeticError("a lift is an endpoint")
    ratio = (n*d.invert(h)).rem(h)
    powers = []
    p = sp.Poly(1, b, domain=sp.QQ)
    for _ in range(h.degree()):
        powers.append([p.nth(i) for i in range(h.degree())])
        p = (p*ratio).rem(h)
    return h.degree(), h.sqf_part().degree(), sp.Matrix(powers).to_DM().rank()


if __name__ == "__main__":
    print("unstable", unstable())
    print("length, reduced length, distinct values", central_certificate())
