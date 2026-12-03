#!/usr/bin/env python3
"""Exact controls for normalized syzygy, minimal invariant and point cohomology."""

import sympy as sp


def numerical_checks():
    a, b, c, d, t = sp.symbols("a b c d t")
    h = a+b*t+c*t**2
    syzygy = sp.cancel((a*(1+t)**4-h)/t)
    assert sp.expand(syzygy-(4*a-b+(6*a-c)*t+4*a*t**2+a*t**3)) == 0
    assert syzygy.subs(t, -1) == h.subs(t, -1)
    assert sp.expand(syzygy.diff(t).subs(t, -1)-h.diff(t).subs(t, -1)-h.subs(t, -1)) == 0
    assert sp.expand(syzygy.subs({a: d, b: 2*d, c: d})-d*(1+t)**3-d*(1+t)**2) == 0
    assert sp.factor(h.subs(b, a+c)) == (t+1)*(a+c*t)
    print("PASS normalized syzygy identity, both conserved or shifted invariants, and the minimal balanced decomposition.")


def dims(n, matrices):
    return [n[i]-(matrices[i].rank() if i < len(matrices) else 0)
            -(matrices[i-1].rank() if i else 0) for i in range(len(n))]


def upper_block(A, B, glue):
    return A.row_join(glue).col_join(sp.zeros(B.rows, A.cols).row_join(B))


def point_extension_checks():
    # Filtered test complexes for one mark: D is a sum of m visible point
    # complexes and k contractible off-diagonal point complexes. G' is a
    # three-site object. Gluing H2(G') onto H3(D) realizes exact cancellation
    # at the top while retaining the forced loss of exactly m at the bottom.
    for m, k in ((1, 0), (1, 1), (2, 1), (3, 0)):
        visible = [sp.zeros(3, 1), sp.eye(3), sp.zeros(1, 3)]
        ordinary = [sp.Matrix([1, 0, 0]), sp.diag(0, 1, 1), sp.Matrix([[1, 0, 0]])]
        Q = [sp.diag(*([v]*m+[u]*k)) for v, u in zip(visible, ordinary)]
        U = [sp.zeros(2*m, m), sp.zeros(m, 2*m), sp.zeros(0, m)]
        glue = [sp.zeros(Q[i].rows, U[i].cols) for i in range(3)]
        glue[2][:m, :] = sp.eye(m)
        M = [upper_block(Q[i], U[i], glue[i]) for i in range(3)]
        assert all(A*B == sp.zeros(A.rows, B.cols) for A, B in zip(M[1:], M))
        graded = [M[0].cols, *(a.rows for a in M)]
        H = dims(graded, M)
        HQ = dims([Q[0].cols, *(a.rows for a in Q)], Q)
        HU = dims([U[0].cols, *(a.rows for a in U)], U)
        assert HQ == [m, 0, 0, m]
        assert H[3] == 0 and H[0] == m+HU[0]

        # Reversing the order makes every degree-three class of the last
        # point quotient survive: the earlier three-site factor has no fourth
        # term in which such a class could die.
        last = upper_block(U[2], Q[2], sp.zeros(0, Q[2].cols))
        assert last.rows-last.rank() == m
    print("PASS visible and orthogonal point copies, terminal-factor obstruction, and strict bottom cohomology loss.")


if __name__ == "__main__":
    numerical_checks()
    point_extension_checks()
