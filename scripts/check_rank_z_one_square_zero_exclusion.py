#!/usr/bin/env python3
"""2026-12-02 / v1. Square-zero central algebra exclusion on the transverse rank-one branch.

Universal identities keep all six physical-frame coordinates.  The hand proof
uses only Delta != 0, the two column-rank conditions and the cross equations.
No generic-rank or finite-field inference is used for the exclusion.
"""
import sympy as sp

from check_finite_edge_completion_moment import SL3, commutator as comm, unit
from check_finite_edge_completion_search import fixed_input
from check_split_commuting_reduction import operator


def zero(matrix):
    return all(sp.expand(x) == 0 for x in matrix)


def universal_identities():
    d, n, r, e, m, s = sp.symbols("d n r e m s")
    D, N, R = fixed_input()
    S = sp.Matrix([[0, d, e], [0, n, m], [1, r, s]])
    delta = d*m-e*n
    assert sp.expand(S.det()-delta) == 0
    F = (R, d*D+n*N+r*R, e*D+m*N+s*R)
    A, B = unit(1, 0), unit(2, 0)
    z, t = sp.Matrix(sp.symbols("z1:4")), sp.Matrix(sp.symbols("t1:4"))
    alpha, gamma = sp.symbols("alpha gamma")
    Q1 = alpha*A+z*sp.Matrix([[0, 1, 0]])-z[1]*sp.eye(3)/3
    P3 = gamma*B+t*sp.Matrix([[0, 0, 1]])-t[2]*sp.eye(3)/3
    assert all(H == sp.zeros(3) for H in (A*A, A*B, B*A, B*B))
    assert zero(comm(Q1, B)+z[0]*unit(2, 1))
    assert zero(comm(A, P3)-t[0]*unit(1, 2))
    assert zero(comm(Q1, B)[:, 0]) and zero(comm(A, P3)[:, 0])
    H = sp.Matrix(3, 3, sp.symbols("h0:9"))
    T = sp.Matrix(3, 3, sp.symbols("q0:9"))
    C = comm(H, F[1]); C2 = comm(H, F[2])
    assert sp.expand(C[1, 1]-n*(H[1, 0]-H[2, 1])) == 0
    assert sp.expand(C[0, 1]-d*H[0, 1]-n*(H[0, 0]-H[1, 1])) == 0
    assert sp.expand(C[1, 2]-d*H[1, 2]-n*(H[1, 1]-H[2, 2])) == 0
    assert sp.expand(C[1, 0]+d*H[1, 0]+n*H[2, 0]-r*H[1, 2]) == 0
    assert sp.expand(C[2, 1]+d*H[2, 1]-n*H[2, 0]+r*H[0, 1]) == 0
    assert all(comm(A, T)[i, j] == 0 for i in (0, 2) for j in (1, 2))
    assert all(comm(T, B)[1, j] == 0 for j in (1, 2))
    # Exact adjugate identities, valid also when any individual d,n,e,m is zero.
    assert sp.expand(m*C[1, 2]-n*C2[1, 2]-delta*H[1, 2]) == 0
    assert sp.expand(m*C[0, 1]-n*C2[0, 1]-delta*H[0, 1]) == 0
    c21 = C[1, 0]-r*H[1, 2]
    c21b = C2[1, 0]-s*H[1, 2]
    assert sp.expand(m*c21-n*c21b+delta*H[1, 0]) == 0
    assert sp.expand(-e*c21+d*c21b+delta*H[2, 0]) == 0
    c32 = C[2, 1]+r*H[0, 1]
    c32b = C2[2, 1]+s*H[0, 1]
    assert sp.expand(m*c32-n*c32b+delta*H[2, 1]) == 0
    assert sp.expand(-e*c32+d*c32b-delta*H[2, 0]) == 0
    print("PASS universal cross identities and Delta-adjugate eliminations; all physical coordinates retained.")


def independent_original_operator():
    """Check consequences against the independently assembled physical system.

    These exact samples audit coordinate bookkeeping, not the general proof.
    Only the 45 cross rows are used; the partial trace is deliberately omitted.
    """
    v = sp.eye(3)[:, 2]
    samples = [
        (sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0])),
        (sp.Matrix([1, 2, 3]), sp.Matrix([2, -1, 1])),
        (sp.Matrix([1, 1, 0]), sp.Matrix([-1, 1, 0])),
        (sp.Matrix([0, 1, 3]), sp.Matrix([1, 0, 1])),
    ]
    for w, u in samples:
        S = sp.Matrix.hstack(v, w, u); Si = S.inv()
        A, B = S*unit(1, 0)*Si, S*unit(2, 0)*Si
        L = operator(fixed_input(), A, B)[:45, :]
        # Variable order of operator: G1,G2,G3,Q1,Q3,P1,P3, each in SL3.
        colQ, colP = sp.zeros(1, 56), sp.zeros(1, 56)
        for j, H in enumerate(SL3):
            colQ[0, 24+j] = (Si*H*v)[2]
            colP[0, 48+j] = (Si*H*v)[1]
        full = L.col_join(colQ).col_join(colP)
        K = full.nullspace()
        assert K
        for k in K:
            for a in range(3):
                G = sum((k[8*a+j]*H for j, H in enumerate(SL3)), sp.zeros(3))
                assert G[1, 0] == G[2, 0] == G[2, 1] == 0
        print("PASS original45 equations plus two column conditions:",
              "Delta=", S.det(), "kernel_dimension=", len(K))


if __name__ == "__main__":
    universal_identities()
    independent_original_operator()
    print("All cases excluded only under the stated finite-window irreducibility input; no full-classification claim.")
