#!/usr/bin/env python3
"""Exact finite-edge example with only centralizer completion directions.

2026-12-02 / v1. Requires SymPy; all computations are over QQ.
Reuses the matrix and chart constructions of the moment-reduction checker.
No reducedness, new classification branch, or AS regularity is asserted.
"""

from itertools import product

import sympy as sp

from check_finite_edge_completion_moment import (
    companion_operator,
    finite_edge_charts,
    partial_traces,
)


def main():
    F = (sp.diag(1, -1, 0), sp.diag(0, 1, -1), sp.zeros(3))
    Q = (
        sp.Matrix([[1, 1, 0], [0, -1, 1], [1, 0, 0]]),
        sp.Matrix([[0, 1, 1], [1, 1, 0], [0, 1, -1]]),
        sp.Matrix([[1, 0, 1], [1, 0, 0], [0, 1, -1]]),
    )
    matrix = companion_operator(F, Q)
    A, B = matrix[:, :24], matrix[:, 24:]
    mu_F, zero_F = partial_traces(A)
    zero_Q, mu_Q = partial_traces(B)
    assert zero_F == zero_Q == sp.zeros(9, 24)
    ranks = tuple(m.rank() for m in (A, B, mu_F, mu_Q, matrix))
    assert ranks == (18, 24, 6, 8, 42)
    print("PASS ranks (A_F,B_Q,mu_F,mu_Q,M) =", ranks)

    # In the existing sl_3 basis the last two slots are trace-zero diagonal.
    # These six G coordinates, with P=0, must span the full completion kernel.
    trivial = sp.zeros(48, 6)
    for column, (slot, diagonal) in enumerate(product(range(3), (6, 7))):
        trivial[8 * slot + diagonal, column] = 1
    assert trivial.rank() == 48 - ranks[-1] == 6
    assert matrix * trivial == sp.zeros(81, 6)
    N_F = sp.Matrix.hstack(*mu_F.nullspace())
    N_Q = sp.Matrix.hstack(*mu_Q.nullspace())
    E_F, E_Q = A * N_F, B * N_Q
    assert (N_F.cols, N_Q.cols) == (18, 16)
    assert (E_F.rank(), E_Q.rank()) == (12, 16)
    assert sp.Matrix.hstack(E_F, E_Q).rank() == 28
    print("PASS K = C_F^3 x {0}, dim K = 6, E_F intersect E_Q = {0}")

    expected = {
        (1, 1): (2, 3, 2, 3), (1, 2): (2, 3, 3, 3),
        (1, 3): (2, 2, 2, 3), (2, 1): (2, 2, 2, 3),
        (2, 2): (2, 2, 2, 3), (2, 3): (2, 3, 2, 3),
        (3, 1): (2, 2, 3, 3), (3, 2): (2, 2, 2, 3),
        (3, 3): (2, 3, 2, 3),
    }
    bounds = finite_edge_charts(F, Q)
    assert bounds == expected
    for chart, powers in bounds.items():
        print(f"PASS finite chart {chart}: pure leading powers {powers}")
    print("All checks use exact rational arithmetic; reducedness is not checked.")


if __name__ == "__main__":
    main()
