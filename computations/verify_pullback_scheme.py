"""Rational linear checks for the pullback cone and plane eigenschemes."""
from itertools import combinations, combinations_with_replacement as words
from math import prod

import sympy as s
from flint import fmpq_mat


def directions(a):
    # U=ker(a). Use only rank-one brackets (a wedge b) times a square
    # of a vector in ker(a) intersect ker(b).
    coords = s.eye(4).tolist()
    bs = coords + [[u+v for u, v in zip(c, d)] for c, d in combinations(coords, 2)]
    for b in bs:
        kernel = s.Matrix([a, b]).nullspace()
        if len(kernel) != 2:
            continue
        wedge = [a[i]*b[j]-a[j]*b[i] for i, j in combinations(range(4), 2)]
        for u in [*kernel, kernel[0]+kernel[1]]:
            assert s.Matrix([a, b])*u == s.zeros(2, 1)
            v = u*s.ilcm(*(c.q for c in u))
            yield [int(c*v[i]*v[j]) for c in wedge for i, j in words(range(4), 2)]


def tangent_spans():
    axes = s.eye(4).tolist()
    fixed = [[0, 0, 1, t] for t in range(4)] + [axes[-1]]
    rows = []
    for a in fixed:
        generators = list(directions(a))
        assert fmpq_mat(generators).rank() == 15
        rows.extend(generators)
    assert fmpq_mat(rows).rank() == 35
    for a in axes + [[u+v for u, v in zip(c, d)] for c, d in combinations(axes, 2)]:
        rows.extend(directions(a))
    assert fmpq_mat(rows).rank() == 45
    print("QQ: rank-one spans at a fixed hyperplane, binary support and zero: 15 35 45")


x, y, z = p = s.Matrix(s.symbols("x y z"))


def monomials(n):
    return [prod(w) for w in words(p, n)]


def coeffs(poly, n):
    f = s.Poly(poly, *p)
    return s.Matrix([f.coeff_monomial(m) for m in monomials(n)])


def recover(net, expected):
    # Nullspace gives three linear forms, then invert p cross (-)
    # on the divergence-free summand.
    multiplication = s.Matrix.hstack(*(coeffs(f*u, 4) for f in net for u in p))
    syzygy, = multiplication.nullspace()
    A = syzygy.reshape(3, 3)
    if expected is None:
        assert A.rank() == 2
        return
    assert A.rank() == 3
    adjusted = A.T*net
    basis = [u*q for u in s.eye(3).columnspace() for q in monomials(2)]

    def divergence(f):
        return sum(v.diff(u) for u, v in zip(p, f))

    def column(f):
        return s.Matrix.vstack(*(coeffs(g, 3) for g in p.cross(f)), coeffs(divergence(f), 1))

    system = s.Matrix.hstack(*map(column, basis))
    target = s.Matrix.vstack(*(coeffs(g, 3) for g in adjusted), s.zeros(3, 1))
    sol, free = system.gauss_jordan_solve(target)
    assert not free.rows
    original = expected - p*divergence(expected)/4
    reference = s.Matrix.vstack(*(coeffs(g, 2) for g in original))
    assert sol != s.zeros(18, 1) and sol.row_join(reference).rank() == 1


def eigenschemes():
    reduced = s.Matrix([x*x, y*y, z*z])
    fat = s.Matrix([y*y, z*z, 0])
    change = s.Matrix([[1, 3, 0], [0, 1, 2], [1, 0, 1]])
    for f in [reduced, fat]:
        recover(change*p.cross(f), f)
    # For the fat example x=0 has no points. Standard monomials for x=1
    # are 1,y,...,y^4,z,yz. Both variables are nilpotent.
    gb = s.groebner([g.subs(x, 1) for g in p.cross(fat)], z, y, order='lex')
    assert {q.LM(order=gb.order).exponents for q in gb.polys} == {(2, 0), (1, 2), (0, 5)}
    # Six distinct points on a conic and one outside.
    points = [(1, i, i*i) for i in range(6)] + [(0, 1, 0)]
    cubics = s.Matrix([[m.subs(dict(zip(p, a))) for m in monomials(3)] for a in points])
    net = s.Matrix.hstack(*cubics.nullspace()).T*s.Matrix(monomials(3))
    recover(net, None)
    print("QQ: reduced and punctual length seven recovered, six on a conic excluded")


if __name__ == "__main__":
    assert __debug__
    tangent_spans()
    eigenschemes()
