#!/usr/bin/env python3
"""Exact checks for the moment reduction of a marked finite edge.

2026-12-02 / v1. Requires SymPy; all computations are over QQ.
The general reduction is proved in finite_edge_completion_moment.tex.
This file verifies its matrices on two inputs and certifies that the explicit
irreducible finite-edge example has no nonzero linear companion.  It does not
assert the existence or the AS regularity of any completed window.
"""

from itertools import product

import sympy as sp


INDEX = tuple(product(range(3), repeat=4))
ROW = {entry: number for number, entry in enumerate(INDEX)}


def unit(i, j):
    matrix = sp.zeros(3)
    matrix[i, j] = 1
    return matrix


SL3 = tuple(
    unit(i, j) for i, j in product(range(3), repeat=2) if i != j
) + (sp.diag(1, -1, 0), sp.diag(0, 1, -1))


def commutator(left, right):
    return left * right - right * left


def companion_operator(F, Q):
    """Columns: G_0,G_1,G_2,P_0,P_1,P_2, in the displayed sl_3 basis."""
    columns = []
    for side, slot, H in product(range(2), range(3), SL3):
        if side == 0:
            brackets = tuple(commutator(H, F[c]) for c in range(3))
            column = [brackets[c][b, d] if a == slot else 0
                      for a, b, c, d in INDEX]
        else:
            brackets = tuple(commutator(Q[b], H) for b in range(3))
            column = [brackets[b][a, c] if d == slot else 0
                      for a, b, c, d in INDEX]
        columns.append(sp.Matrix(column))
    return sp.Matrix.hstack(*columns)


def partial_traces(operator):
    trace_U = sp.zeros(9, operator.cols)
    trace_V = sp.zeros(9, operator.cols)
    for b, d in product(range(3), repeat=2):
        trace_U[3 * b + d, :] = sum(
            (operator[ROW[a, b, a, d], :] for a in range(3)),
            sp.zeros(1, operator.cols),
        )
    for a, c in product(range(3), repeat=2):
        trace_V[3 * a + c, :] = sum(
            (operator[ROW[a, b, c, b], :] for b in range(3)),
            sp.zeros(1, operator.cols),
        )
    return trace_U, trace_V


def moment_reduction(F, Q, expected_kernel):
    matrix = companion_operator(F, Q)
    A, B = matrix[:, :24], matrix[:, 24:]
    mu_F, zero_F = partial_traces(A)
    zero_Q, mu_Q = partial_traces(B)
    assert zero_F == sp.zeros(9, 24)
    assert zero_Q == sp.zeros(9, 24)
    assert mu_F.rank() == mu_Q.rank() == 8
    N_F = sp.Matrix.hstack(*mu_F.nullspace())
    N_Q = sp.Matrix.hstack(*mu_Q.nullspace())
    assert N_F.shape == N_Q.shape == (24, 16)
    E_F, E_Q = A * N_F, B * N_Q
    for E in (E_F, E_Q):
        assert partial_traces(E) == (sp.zeros(9, 16), sp.zeros(9, 16))

    # On sl(U) tensor sl(V), delete the final diagonal coordinate in each
    # factor.  The 64 retained entries give an isomorphism to QQ^64.
    coordinates = [ROW[a, b, c, d] for a, b, c, d in INDEX
                   if (a, c) != (2, 2) and (b, d) != (2, 2)]
    E_F, E_Q = E_F[coordinates, :], E_Q[coordinates, :]
    assert E_F.rank() == E_Q.rank() == 16
    quotient = sp.Matrix.hstack(*E_F.T.nullspace()).T
    assert quotient.shape == (48, 64)
    assert quotient * E_F == sp.zeros(48, 16)
    psi = quotient * E_Q
    assert psi.shape == (48, 16)
    psi_rank = psi.rank()
    full_rank = matrix.rank()
    assert full_rank == 32 + psi_rank
    assert 48 - full_rank == 16 - psi_rank == expected_kernel
    return matrix, psi_rank


def affine_equations(F, Q, i, j, variables):
    l = list(variables[:2])
    z = list(variables[2:])
    l.insert(i, sp.Integer(1))
    z.insert(j, sp.Integer(1))
    l, z = sp.Matrix([l]), sp.Matrix(z)
    F_z = sum((z[c] * F[c] for c in range(3)), sp.zeros(3))
    Q_l = sum((l[b] * Q[b] for b in range(3)), sp.zeros(3))
    left, right = l * F_z, Q_l * z
    return [sp.expand(left[k] - left[i] * l[k])
            for k in range(3) if k != i] + [
                sp.expand(right[k] - right[j] * z[k])
                for k in range(3) if k != j]


def finite_edge_charts(F, Q):
    variables = sp.symbols("u v x y")
    bounds = {}
    for i, j in product(range(3), repeat=2):
        equations = affine_equations(F, Q, i, j, variables)
        basis = sp.groebner(equations, *variables, order="grevlex", domain=sp.QQ)
        assert basis.is_zero_dimensional
        leading = [poly.LM(order=basis.order).exponents for poly in basis.polys]
        pure_bounds = []
        for variable in range(4):
            powers = [exponent[variable] for exponent in leading
                      if exponent[variable] > 0
                      and all(exponent[k] == 0 for k in range(4) if k != variable)]
            assert powers, (i, j, variable, leading)
            pure_bounds.append(min(powers))
        bounds[i + 1, j + 1] = tuple(pure_bounds)
    return bounds


def main():
    D = sp.diag(-1, 0, 1)
    F = (D, unit(0, 1) + unit(1, 2), unit(2, 0))
    Q = (D, unit(0, 2) + unit(2, 1), unit(1, 0))
    matrix, psi_rank = moment_reduction(F, Q, expected_kernel=0)

    # The ordered row list belongs to the 0-based lexicographic order of
    # (a,b,c,d).  All 48 columns are used without reordering.
    rows = [1, 2, 3, 5, 12, 13, 4, 14, 28, 29, 30, 32, 39, 40, 31, 41,
            55, 56, 57, 59, 66, 67, 58, 68, 9, 6, 27, 33, 48, 18, 15, 45,
            49, 7, 38, 34, 10, 19, 46, 16, 11, 8, 44, 35, 50, 24, 47, 17]
    determinant = matrix[rows, :].det(method="domain-ge")
    assert determinant == 93312 == 2**7 * 3**6
    print(f"PASS rational finite-edge input: companion minor = {determinant}; "
          f"rank(psi) = {psi_rank}; dim(K) = 0")

    bounds = finite_edge_charts(F, Q)
    for chart, powers in bounds.items():
        print(f"PASS chart {chart}: pure leading powers {powers}")

    # A nonzero-kernel control checks that the reduction preserves solutions,
    # as well as detecting the injective example.  The skew matrices satisfy
    # [J_a,J_c]_{bd}=[J_b,J_d]_{ac}; hence (G,P)=(J,-J) is a companion.
    J = (unit(1, 2) - unit(2, 1),
         unit(2, 0) - unit(0, 2),
         unit(0, 1) - unit(1, 0))
    for a, b, c, d in INDEX:
        assert commutator(J[a], J[c])[b, d] == commutator(J[b], J[d])[a, c]
    _, control_rank = moment_reduction(J, J, expected_kernel=1)
    print(f"PASS nonzero-kernel control: rank(psi) = {control_rank}; dim(K) = 1")
    print("All checks use exact rational arithmetic. No reducedness or AS claim is made.")


if __name__ == "__main__":
    main()
