"""A symmetric five-section, its dual and the divisors of a split pencil.

The first equation is x0*y1+x1*y0. The last four specify a web on P^3.
Smoothness is tested by integer Macaulay matrices, using ranks mod p.
"""
from itertools import combinations, combinations_with_replacement

import sympy as sp

from product_sections import COORDS, rank_at_degree

WEB = (
    (2, -2, 2, 0, -3, 2, -2, -1, -2, -2),
    (0, 2, 3, 0, -3, -1, 2, 3, -1, -2),
    (-3, -1, -1, 3, 3, 3, 3, 2, -2, 3),
    (2, -2, -1, -3, 3, -1, -1, -1, -2, -3),
)


def unpack(entries, n):
    m = sp.zeros(n)
    for (i, j), value in zip(combinations_with_replacement(range(n), 2), entries,
                             strict=True):
        m[i, j] = m[j, i] = value
    return m


def section():
    return [unpack(row, 4) for row in ((0, 1, 0, 0, 0, 0, 0, 0, 0, 0), *WEB)]


def orthogonal(forms):
    """Use the trace pairing, counting off-diagonal coefficients twice."""
    n = forms[0].rows
    if any(q.shape != (n, n) or q != q.T for q in forms):
        raise ValueError("symmetric matrices required")
    matrix = sp.Matrix([[q[i, j]*(1 if i == j else 2)
                         for i, j in combinations_with_replacement(range(n), 2)]
                        for q in forms])
    result = []
    for v in matrix.nullspace():
        multiple = sp.ilcm(*[a.q for a in v])
        result.append(unpack(v*multiple, n))
    return result


def smooth_curve(forms, prime=1009):
    """The two projections agree up to exchange; use one determinantal curve."""
    if len(forms) != 5:
        raise ValueError("expected five equations")
    m = sp.Matrix([list(q*sp.Matrix(COORDS)) for q in forms])
    minors = [sp.Poly(m.extract([j for j in range(5) if j != i], range(4))
                      .det(method="domain-ge"), *COORDS, domain=sp.ZZ)
              for i in range(5)]
    jac = [[f.diff(z) for z in COORDS] for f in minors]
    equations = minors + [jac[i][a]*jac[j][b]-jac[i][b]*jac[j][a]
                          for i, j in combinations(range(5), 2)
                          for a, b in combinations(range(4), 2)]
    return rank_at_degree(equations, 7, prime)


def norm_web(forms, prime=1009):
    x = sp.Matrix(COORDS)
    m = sp.Matrix([list(q*x) for q in forms])
    f = sp.Poly(m.det(method="domain-ge"), *COORDS, domain=sp.ZZ)
    base = [sp.Poly(x.dot(q*x), *COORDS, domain=sp.ZZ) for q in forms]
    return (rank_at_degree(base, 5, prime),
            rank_at_degree([f.diff(z) for z in COORDS], 9, prime))


def divisor_polynomials(forms):
    """Four base points and the two associated triples, with no point at infinity."""
    t = sp.symbols("t")
    x = sp.Matrix([0, 0, 1, t])
    base = sp.Matrix([list(q*x) for q in forms[1:]])
    equations = [sp.Poly(base.det(), t)]
    for fixed in (0, 1):
        remaining = [i for i in range(4) if i != fixed]
        pencil = orthogonal([q.extract(remaining, remaining) for q in forms[1:]])
        a, b = pencil
        equations.append(sp.Poly((a+t*b).det(), t))
    return equations


def lattice_test(g=6):
    """Model one nontrivial half-period on each side in a symplectic basis."""
    if g < 1:
        raise ValueError("positive dimension required")
    zero, identity = sp.zeros(g), sp.eye(g)
    e = zero.row_join(identity).col_join((-identity).row_join(zero))
    alpha = 2*sp.eye(2*g)
    alpha[0, 0], alpha[g, g] = 1, 4
    dual = e.inv()*alpha.T*e
    x, y = sp.eye(2*g), sp.eye(2*g)
    x[0, 0] = y[g, g] = sp.Rational(1, 2)
    mapping = x.inv()*(-alpha/2)*y
    ex = x.T*(2*e)*x
    ey = y.T*(2*e)*y
    return (alpha*dual == 4*sp.eye(2*g), mapping.T*ex*mapping == ey,
            abs(mapping.det()), all(a.is_Integer for a in mapping), alpha.det())


if __name__ == "__main__":
    five = section()
    print("smoothness", smooth_curve(five), smooth_curve(orthogonal(five)))
    print("web", norm_web(five[1:]))
    print("divisors", [(f.degree(), f.is_sqf) for f in divisor_polynomials(five)])
    print("lattices", lattice_test())
