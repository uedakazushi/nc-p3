#!/usr/bin/env python3
"""2026-12-03 / v1. Local equivalence from the compressed physical identity."""

from itertools import product

import sympy as sp

from check_finite_edge_completion_moment import commutator


def main():
    # Work in the original physical bases and separate residual terms from
    # the two eigen-equations before imposing any zero assumptions.
    G, F, Q, P = [tuple(sp.Matrix(3, 3, sp.symbols(f"{name}{i}_0:9"))
                        for i in range(3)) for name in "gfqp"]
    I = sp.eye(3)
    c, lam = sp.symbols("c lam")
    for b, j in product(range(3), repeat=2):
        l, y = I[b, :], I[:, j]
        X, H = Q[b]-c*I, F[j]-lam*I
        B = sp.Matrix.vstack(*(l*M for M in G))
        C = sp.Matrix.hstack(*(M*y for M in P))
        residual = sp.Matrix(3, 3, lambda a, d:
                             commutator(G[a], F[j])[b, d]+commutator(Q[b], P[d])[a, j])
        left_errors = sp.Matrix.vstack(*(l*H*M for M in G))
        right_errors = sp.Matrix.hstack(*(M*X*y for M in P))
        assert (B*H+X*C-residual-left_errors-right_errors).applyfunc(sp.expand) == sp.zeros(3)
    # The scalar blocks on homology may initially vanish. Lift them by
    # rank-one corrections and independently repair the contractible blocks.
    for m in (1, 2, 3):
        r = 3-m
        H = sp.diag(*([1]*r+[0]*m))
        X = H.copy()
        B = sp.diag(*([0]*r+[1]*(m-1)+[0]))
        C = B.copy()
        l, y = I[2, :], I[:, 2]
        T = H.copy()
        repaired_B = B+y*l+X*T
        repaired_C = C+y*l-T*H
        assert repaired_B.det() != 0 and repaired_C.det() != 0
        assert repaired_B*H == -X*repaired_C
    print("PASS compressed physical identity and local rank-one/homotopy repairs for m=1,2,3.")


if __name__ == "__main__":
    main()
