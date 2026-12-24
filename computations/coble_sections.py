"""A Coble sextic from a three by five linear system, using exact arithmetic.

The smooth conic [1:u:u^2] has second Veronese [1:u:u^2:u^3:u^4].
Plane coordinates (x,y,z) represent a linear functional. In the chart z=1
a secant is encoded by the two roots of u^2-a*u+p.
"""
from typing import NamedTuple

import sympy as sp

PROJECTION = sp.Matrix([[1, 1, -2, 0, 2], [1, 1, 0, 1, 0], [2, -1, 2, -1, 0]])
PLANE = x, y, z = sp.symbols("x y z")
a, p, u = sp.symbols("a p u")


class Bordiga(NamedTuple):
    quartics: tuple
    sextic: sp.Poly
    septics: tuple
    decic: sp.Poly


def sextic_map():
    conic = sp.Matrix([1, u, u**2])
    section = PROJECTION*sp.Matrix([u**i for i in range(5)])
    return conic, section, conic.cross(section).applyfunc(sp.expand)


def node_basis():
    _, section, _ = sextic_map()
    f = section.dot(sp.Matrix([p, -a, 1]))
    r = sp.rem(f, u**2-a*u+p, u)
    return sp.groebner([r.coeff(u, i) for i in (0, 1)], p, a, domain=sp.QQ, order="lex")


def plane_equations():
    """Return the quartic model, branch, anti-invariant system and extra norm."""
    k = sp.Matrix(PLANE)
    q = sp.Matrix([[x, y, z, 0, 0], [0, x, y, z, 0], [0, 0, x, y, z]])
    m = q.col_join(k.T*PROJECTION)
    v = sp.Matrix([(-1)**i*m.extract(range(4), [j for j in range(5) if i != j])
                   .det(method="domain-ge").expand() for i in range(5)])
    assert (m*v).applyfunc(sp.expand) == sp.zeros(4, 1)
    matrix = sp.Matrix(3, 3, lambda i, j: v[i+j])
    section = PROJECTION*v

    def poly(expr):
        return sp.Poly(expr, *PLANE, domain=sp.ZZ)

    adj = matrix.adjugate(method="berkowitz")
    sextic = poly(adj[2, 2]).exquo(poly(z**2))
    assert adj.applyfunc(sp.expand) == (sextic.as_expr()*k*k.T).applyfunc(sp.expand)
    extra = []
    for i in range(3):
        cross = matrix[:, i].cross(section)
        d = poly(cross[2]).exquo(poly(z))
        assert (cross-k*d.as_expr()).applyfunc(sp.expand) == sp.zeros(3, 1)
        extra.append(d)
    numer = (section[:2, :].T*matrix[:2, :2].adjugate()*section[:2, :])[0]
    decic = poly(numer).exquo(poly(z**2))
    for i in range(3):
        for j in range(i+1):
            assert decic*poly(matrix[i, j]) == (
                extra[i]*extra[j]+sextic*poly(section[i])*poly(section[j]))
    return Bordiga(tuple(poly(f) for f in v), sextic,
                   tuple(sextic*poly(t) for t in PLANE)+tuple(extra), decic)


def span_rank(forms):
    rows = sorted(set().union(*(q.monoms() for q in forms)))
    return sp.Matrix([[q.coeff_monomial(m) for m in rows] for q in forms]).to_DM().rank()


def plane_order(poly, gb):
    """Lower bound for vanishing order at all ten plane centers."""
    work = [poly]
    for order in range(poly.total_degree()+1):
        for f in work:
            if gb.reduce(f.as_expr().subs({x: p, y: -a, z: 1}))[1] != 0:
                return order
        work = [f.diff(t) for f in work for t in (x, y)]
    raise ValueError("zero form")
