"""K3 and genus eleven sections on a homogeneous Weyl edge.

Coordinates on the two factors are x and y. The system is spanned by the
symmetric forms with vanishing (0,0) coefficient and
x_0 y_0 + x_1 y_2 - x_2 y_1. Each tuple below is a symmetric upper triangle.
"""
from itertools import combinations, combinations_with_replacement

import sympy as sp
from flint import nmod_mat

COORDS = sp.symbols("z:4")
TRIANGLES = (
    (0, 0, 2, 1, 0, 1, 0, 2, 2, 1),
    (0, 0, -2, 2, 2, 0, -1, -1, 0, 0),
    (0, 0, 2, 2, -2, -2, -2, 1, 0, 0),
    (0, 2, -1, 2, -1, 1, -2, 0, 2, 0),
)
POLAR = sp.Matrix([[1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 0]])


def symmetric_forms():
    result = []
    for values in TRIANGLES:
        m = sp.zeros(4)
        for (i, j), value in zip(combinations_with_replacement(range(4), 2), values,
                                 strict=True):
            m[i, j] = m[j, i] = value
        result.append(m)
    return result


def node_chart():
    """The chart x0=0, x1=y0=1, with x1*y2=x2*y1.

    The first point has coordinates (0,1,u,v), its partner (1,b,u*b,c).
    Return the eliminant for u and the test for c-b*v being a unit.
    """
    u, v, b, c = sp.symbols("u v b c")
    x, y = sp.Matrix([0, 1, u, v]), sp.Matrix([1, b, u*b, c])
    forms = [x.dot(q*y) for q in symmetric_forms()]
    basis = sp.groebner(forms, c, b, v, u, order="grevlex", domain=sp.QQ).fglm("lex")
    assert [p.LM().exponents for p in basis.polys] == [
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 10)
    ]
    poly = sp.Poly(basis.polys[-1].as_expr(), u, domain=sp.QQ).clear_denoms(convert=True)[1]
    test = sp.Poly(basis.reduce(c-b*v)[1], u)
    return poly, sp.gcd(poly, test).degree()


def _monomials(n, degree):
    if degree < 0:
        return []
    if n == 1:
        return [(degree,)]
    return [(a,)+b for a in range(degree+1) for b in _monomials(n-1, degree-a)]


def rank_at_degree(forms, degree, prime=1009):
    """Rank mod a prime of all degree-d products, giving a lower bound over Q."""
    if not sp.isprime(prime):
        raise ValueError("a prime modulus is required")
    rows = {z: i for i, z in enumerate(_monomials(4, degree))}
    vectors = []
    for f in forms:
        if f.is_zero:
            continue
        if f.gens != COORDS or f.domain != sp.ZZ or not f.is_homogeneous:
            raise ValueError("homogeneous integer forms in z0 through z3 are required")
        terms = f.terms()
        for u in _monomials(4, degree-f.total_degree()):
            vector = [0]*len(rows)
            for v, c in terms:
                vector[rows[tuple(a+b for a, b in zip(u, v))]] = int(c) % prime
            vectors.append(vector)
    return (nmod_mat(vectors, prime).rank() if vectors else 0), len(rows)


def smoothness_ranks(transpose=False):
    """Jacobian tests for the quartic and the 5-by-4 determinantal curve."""
    m = sp.Matrix([list((a.T if transpose else a)*sp.Matrix(COORDS))
                   for a in [POLAR, *symmetric_forms()]])
    minors = [sp.Poly(m.extract([j for j in range(5) if j != i], range(4))
                      .det(method="domain-ge"), *COORDS)
              for i in reversed(range(5))]
    jac = [[f.diff(z) for z in COORDS] for f in minors]
    eq = minors + [jac[i][a]*jac[j][b]-jac[i][b]*jac[j][a]
                   for i, j in combinations(range(5), 2)
                   for a, b in combinations(range(4), 2)]
    return rank_at_degree(jac[0], 9), rank_at_degree(eq, 7)
