"""Recover the two fourth-order extensions from the elliptic graph and its conic."""
from itertools import product

import sympy as sp


def matrix(columns, variables):
    polys = [sp.Poly(a, *variables) for a in columns]
    monomials = sorted({m for p in polys for m in p.monoms()})
    return sp.Matrix([[p.coeff_monomial(m) for p in polys] for m in monomials])


def verify():
    x, y, z, w, t = sp.symbols('x y z w t')
    chosen = [4*i+j for i, j in product(range(3), repeat=2)]+[15]
    for i in (sp.I, -sp.I):
        left = (1, x, y, 0)
        right = (x**2, x, i*y, 0)
        e = [sp.rem(a*b, y**2-x**3+x, y) for a, b in product(left, right)]
        eg = matrix(e, (x, y))
        assert eg.rank() == 6
        point = (w, x, 0, z)
        values = [sp.rem(a*b, x**2-w**2-t*z**2, x) for a, b in product(point, point)]
        cg = matrix(values, (w, x, z))
        full = eg.col_join(cg)
        r = sp.zeros(16, 3)
        r[0, 0], r[5, 0], r[15, 0] = -1, 1, -t
        r[6, 1], r[9, 1] = i, 1
        r[1, 2], r[4, 2], r[10, 2] = i, -i, 1
        assert r.rank() == 3 and full*r == sp.zeros(full.rows, 3)
        assert full.rank() == 9 and full[:, chosen].rank() == 7
        assert full.subs(t, 0).rank() == 9 and full.subs(t, 0)[:, chosen].rank() == 7
        extra = sp.zeros(16, 1)
        extra[11] = extra[14] = 1
        assert full*extra == sp.zeros(full.rows, 1)
        # The mixed direction would be detected by the actual nilpotent
        # diagonal point [w:0:epsilon:1] with w^2=-t.
        jet = (w, 0, y, 1)
        vals = sp.Matrix([[sp.rem(sp.rem(a*b, y*y, y), w*w+t, w)
                           for a, b in product(jet, jet)]])
        assert vals*r == sp.zeros(1, 3) and (vals*extra)[0] == 2*y
    print('Both fourth roots. Restriction ranks 6, 9, 7 and three corrected relations at all t')
    a, b, c = sp.symbols('a b c')
    intersections = sp.Matrix([[1, 0, 0], [0, 1, 0], [a, b, c]])
    evals = sp.diag(intersections, 1)
    assert evals.det() == c
    print('Three noncollinear attachments add four independent diagonal restrictions')


if __name__ == '__main__':
    verify()
