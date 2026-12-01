#!/usr/bin/env python3
"""Exact checks for structural reductions of marked-edge completion.

2026-12-02 / v1. Reuses the existing completion operator; no search or
second implementation of its kernel is included. For a fixed irreducible
F, the P-first system in (G,Q) is equivalent to K_(F^T,P). An explicit
48-by-48 minor at P=F proves that the P-first system is injective on a
dense open set of this fixed-F slice. It does not exclude every P, produce
a completed four-edge window, or certify Frobenius or AS regularity.
The rank-one slice of this F and a reconstruction forced by F_3=E_31
are checked independently of those existence questions.
The explicit 56-condition cyclic reduction is checked against the original
moment kernel at semisimple and Jordan-block inputs. Boundary controls
separate scalar centralizers from irreducibility and nonzero companions
from finite edges.

    python scripts/check_finite_edge_completion_search.py
"""

from itertools import combinations, product

import sympy as sp

from check_finite_edge_completion_moment import (
    INDEX, ROW, SL3, commutator, companion_operator, partial_traces, unit,
)


def fixed_input():
    return (sp.diag(-1, 0, 1), unit(0, 1) + unit(1, 2), unit(2, 0))


def check_p_first_transpose(F, P):
    """Check all basis columns of the row/column transpose identity over Q.

    The old variables are (H,R)=(G^T,Q). Reading its (a,d,c,b) row gives
    -[G_a,F_c]_(b,d)-[Q_b,P_d]_(a,c), the negative P-first equation.
    """
    matrix = companion_operator(tuple(f.T for f in F), P)
    transpose_permutation = (2, 4, 0, 5, 1, 3, 6, 7)
    assert all(SL3[j].T == SL3[k]
               for j, k in enumerate(transpose_permutation))
    transpose_coordinates = sp.zeros(24)
    for slot, j in product(range(3), range(8)):
        transpose_coordinates[8 * slot + transpose_permutation[j], 8 * slot + j] = 1
    assert transpose_coordinates ** 2 == sp.eye(24)
    column_change = sp.diag(transpose_coordinates, sp.eye(24))
    row_permutation = [ROW[a, d, c, b] for a, b, c, d in INDEX]
    assert sorted(row_permutation) == list(range(81))
    p_first = -matrix[row_permutation, :] * column_change

    # Direct substitution checks the identity on every coordinate vector,
    # without creating a separate completion-operator implementation.
    checks = 0
    for side, slot, j in product(range(2), range(3), range(8)):
        H = SL3[j]
        column = 24 * side + 8 * slot + j
        brackets = [commutator(H, M) for M in (F if side == 0 else P)]
        for row, (a, b, c, d) in enumerate(INDEX):
            expected = (brackets[c][b, d] if a == slot else 0) if side == 0 else (
                brackets[d][a, c] if b == slot else 0)
            assert p_first[row, column] == expected
            checks += 1
    assert checks == 81 * 48
    print(f'PASS P-first transpose identity: {checks} exact coefficient checks; '
          '(G,Q) corresponds to (G^T,Q) in K_(F^T,P).')
    return matrix


def check_rank_one_slice(F):
    """The projective rank-one slice of <I,F> is one curvilinear double point."""
    t, x, y, z = sp.symbols('t x y z')
    M = t * sp.eye(3) + x * F[0] + y * F[1] + z * F[2]
    pairs = tuple(combinations(range(3), 2))
    minors = [M[list(rows), list(cols)].det() for rows, cols in product(pairs, repeat=2)]
    expected = [t*t, t*x, x*x, t*y, x*y, y*y, t*z, y*z]
    assert sp.groebner(minors, t, x, y, z, domain=sp.QQ) == sp.groebner(
        expected, t, x, y, z, domain=sp.QQ)
    affine = sp.groebner([f.subs(z, 1) for f in minors], t, x, y, domain=sp.QQ)
    assert affine == sp.groebner([t, y, x*x], t, x, y, domain=sp.QQ)
    # At z=0, the three squared coordinates in the ideal exclude every
    # projective point. At z=1 the quotient has basis 1,x and x^2=0.
    assert all(sp.expand(coordinate**2) in expected for coordinate in (t, x, y))
    print('PASS rank-one slice: minors ideal = '
          '(t^2,tx,x^2,ty,xy,y^2,tz,yz); z=1 gives Q[x]/(x^2).')


def check_rank_one_column_reconstruction():
    """Check H <-> H e_3 when [Q_1,H]e_3=[Q_2,H]e_3=0 and S is invertible."""
    v = sp.eye(3)[:, 2]
    Q1, Q2 = unit(0, 2) + unit(1, 0), unit(1, 2) + unit(2, 1)
    S = sp.Matrix.hstack(v, Q1 * v, Q2 * v)
    assert S.det() == 1

    def reconstruct(u):
        return sp.Matrix.hstack(u, Q1 * u, Q2 * u) * S.inv()

    end_basis = tuple(unit(i, j) for i, j in product(range(3), repeat=2))
    constraints = sp.Matrix.hstack(*[
        (commutator(Q1, H) * v).col_join(commutator(Q2, H) * v)
        for H in end_basis])
    reconstructed = [reconstruct(sp.eye(3)[:, i]) for i in range(3)]
    assert constraints.rank() == 6
    for i, H in enumerate(reconstructed):
        assert H * v == sp.eye(3)[:, i]
        assert constraints * sp.Matrix(list(H)) == sp.zeros(6, 1)
    for h in constraints.nullspace():
        H = sp.Matrix(3, 3, list(h))
        assert reconstruct(H * v) == H
    assert reconstruct(v) == sp.eye(3)
    trace = sp.Matrix([[sp.trace(H) for H in reconstructed]])
    assert trace == sp.Matrix([[0, 0, 3]])
    assert reconstructed[:2] == [Q1, Q2]
    trace_row = sp.Matrix([[sp.trace(H) for H in end_basis]])
    assert constraints.col_join(trace_row).rank() == 7
    print('PASS rank-one column reconstruction: S invertible; H <-> H e_3 '
          'is an isomorphism in dimension 3; trace-zero part has dimension 2.')


def check_rank_one_fiber_profiles(F):
    """Check the complete length-one/two fiber alternatives when rank(T)=1."""
    l1, l2, l3, b, c = sp.symbols('l1 l2 l3 b c')
    l = sp.Matrix([[l1, l2, l3]])
    left = l * F[2]
    wedges = [sp.expand(left[i]*l[j] - left[j]*l[i])
              for i, j in combinations(range(3), 2)]
    assert wedges == [l2*l3, l3*l3, 0]
    # Row operations on the 2-by-3 projected Q columns give these forms.
    # The cases with first coefficient nonzero use the chart l2=1;
    # the cases with kernel e1 use l1=1. Parameters b,c remain symbolic.
    cases = [
        ([l1+b*l2, l3, l2-1], [l1+b, l2-1, l3]),
        ([l2, l3, l1-1], [l1-1, l2, l3]),
        ([l1+b*l2+c*l3, l2-1], [l1+b, l2-1, l3]),
        ([l2+c*l3, l1-1], [l1-1, l2+c*l3, l3*l3]),
    ]
    for equations, expected in cases:
        assert sp.groebner(wedges + equations, l1, l2, l3, b, c, domain=sp.QQ) == (
            sp.groebner(expected, l1, l2, l3, b, c, domain=sp.QQ))
    print('PASS rank(T)=1 fiber: rank(R)=2 gives length 1; rank(R)=1 gives '
          'length 1 off e1 and Q[l3]/(l3^2) at e1. No automatic reducedness.')


def check_fixed_f_true_intersection(F):
    """A nonzero intersection for this F; its diagonal Q has a P^1 fiber."""
    H = sp.diag(1, 1, -2)
    G = (H, sp.zeros(3), sp.zeros(3))
    Q = (sp.zeros(3), sp.diag(1, -2, 1), H)
    P = (unit(0, 2), sp.zeros(3), -unit(0, 1))
    assert all(commutator(G[a], F[c])[b, d] + commutator(Q[b], P[d])[a, c] == 0
               for a, b, c, d in INDEX)
    assert commutator(H, F[1]) == 3 * unit(1, 2)
    assert commutator(H, F[2]) == -3 * unit(2, 0)
    M = companion_operator(F, Q)
    ranks = (M[:, :24].to_DM().rank(), M[:, 24:].to_DM().rank(), M.to_DM().rank())
    assert ranks == (24, 18, 41)
    assert all(Qb[0, 2] == Qb[1, 2] == 0 for Qb in Q)
    print('PASS fixed-F nonzero intersection: 81 equations; A_F(G) nonzero; '
          'ranks(A,B,M)=(24,18,41); dim(K)=7, genuine intersection dimension 1. '
          'The z=e3 fiber contains P^1, so this is not a finite edge.')


def check_cyclic_completion_reduction(F, name):
    """Verify all 56 linear conditions on C and exact recovery of G on E_F."""
    def vec(matrix):
        return matrix.reshape(9, 1)

    H = F[0]
    D = H * H - sp.trace(H * H) * sp.eye(3) / 3
    assert sp.Matrix.hstack(*(vec(M) for M in (sp.eye(3), H, H * H))).rank() == 3
    assert sp.trace(H) == sp.trace(D) == 0
    assert commutator(H, D) == sp.zeros(3)
    ad = sp.Matrix.hstack(*(vec(commutator(S, H)) for S in SL3))
    columns = ad.rref()[1]
    assert len(columns) == 6
    end_basis = tuple(unit(i, j) for i, j in product(range(3), repeat=2))
    traces = sp.Matrix([[sp.trace((H ** j) * E) for E in end_basis] for j in range(3)])
    assert traces.rank() == 3 and traces * ad == sp.zeros(3, 8)
    # Thus im([- ,H]) is exactly the annihilator of I,H,H^2.
    selected = ad[:, list(columns)]
    rows = selected.T.rref()[1]
    inverse = selected[list(rows), :].inv()

    remaining = sp.Matrix.hstack(*[
        sp.Matrix.vstack(*(vec(commutator(Z, Fc)) for Fc in F[1:]))
        for Z in (H, D)])
    small_rows = remaining.T.rref()[1]
    assert remaining.shape == (18, 2) and len(small_rows) == 2
    small_inverse = remaining[list(small_rows), :].inv()

    variables = sp.symbols('c0:81')
    C = {(a, c): sp.Matrix(3, 3, lambda b, d: variables[ROW[a, b, c, d]])
         for a, c in product(range(3), repeat=2)}
    equations, recovered = [], []
    for a in range(3):
        coefficient = inverse * vec(C[a, 0])[list(rows), :]
        G0 = sum((coefficient[i] * SL3[columns[i]] for i in range(6)), sp.zeros(3))
        target = sp.Matrix.vstack(*[
            vec(C[a, c] - commutator(G0, F[c])) for c in (1, 2)])
        xy = small_inverse * target[list(small_rows), :]
        recovered.append(G0 + xy[0] * H + xy[1] * D)
        remainder = target - remaining * xy
        assert all(sp.expand(remainder[i]) == 0 for i in small_rows)
        equations.extend(remainder[i] for i in range(18) if i not in small_rows)
        # tr(C_00)=0 follows from sum_a C_aa=0 and the c=1,2 equations.
        powers = (1, 2) if a == 0 else (0, 1, 2)
        equations.extend(sp.trace((H ** j) * C[a, 0]) for j in powers)
    assert len(equations) == 56
    constraints, zero = sp.linear_eq_to_matrix(equations, variables)
    assert zero == sp.zeros(56, 1)

    # Restrict to the 72-dimensional space sl(U) tensor End(V).
    inclusion = sp.Matrix.hstack(*[
        sp.Matrix([S[a, c] * E[b, d] for a, b, c, d in INDEX])
        for S, E in product(SL3, end_basis)])
    reduced_constraints = constraints * inclusion
    assert reduced_constraints.shape == (56, 72)
    assert reduced_constraints.rank() == 56

    # Compare with the original operator, not a separately rebuilt A_F.
    A = companion_operator(F, (sp.zeros(3),) * 3)[:, :24]
    mu, zero_trace = partial_traces(A)
    assert zero_trace == sp.zeros(9, 24)
    L = sp.Matrix.hstack(*mu.nullspace())
    assert L.shape == (24, 16)
    E_F = A * L
    assert E_F.rank() == 16
    assert partial_traces(E_F) == (sp.zeros(9, 16), sp.zeros(9, 16))
    assert constraints * E_F == sp.zeros(56, 16)
    # Inclusion and equal dimension prove equality of the two kernels.
    recovery = sp.Matrix.vstack(*(vec(G) for G in recovered)).jacobian(variables)
    tracefree_basis = sp.Matrix.hstack(*(vec(S) for S in SL3))
    full_basis = sp.diag(tracefree_basis, tracefree_basis, tracefree_basis)
    assert recovery * E_F == full_basis * L
    print(f'PASS {name} cyclic reduction: ad rank 6; remaining rank 2; '
          '56-by-72 constraint rank 56; kernel = E_F of dimension 16; exact G recovery.')


def check_cyclic_assumption_boundary():
    """Scalar common centralizer does not imply a cyclic direction."""
    F = (sp.diag(2, -1, -1), unit(0, 1), unit(0, 2))
    A = companion_operator(F, (sp.zeros(3),) * 3)[:, :24]
    assert A.rank() == 24  # ker(A_F)=C_F^3, hence c_F=0.
    assert all(Fc[1, 0] == Fc[2, 0] == 0 for Fc in F)  # invariant line k e_1
    x, y, z = sp.symbols('x y z')
    X = x * F[0] + y * F[1] + z * F[2]
    assert sp.expand(X * X - x * X - 2 * x * x * sp.eye(3)) == sp.zeros(3)
    print('PASS cyclic-cover boundary: c_F=0 but every linear combination '
          'satisfies a quadratic polynomial; the triple is reducible.')


def check_bilinear_rank_obstruction():
    """The skew control has rank(R_(J,J))=3 and a positive-dimensional edge."""
    J = (unit(1, 2) - unit(2, 1), unit(2, 0) - unit(0, 2),
         unit(0, 1) - unit(1, 0))
    columns = [sp.Matrix([J[c][b, d] for d in range(3)]
                         + [J[b][a, c] for a in range(3)])
               for b, c in product(range(3), repeat=2)]
    matrix = sp.Matrix.hstack(*columns)
    assert matrix.shape == (6, 9) and matrix.rank() == 3
    assert matrix[:3, :] == matrix[3:, :]
    z = sp.Matrix(sp.symbols('z1 z2 z3'))
    J_z = sum((z[i] * J[i] for i in range(3)), sp.zeros(3))
    assert J_z * z == sp.zeros(3, 1) and z.T * J_z == sp.zeros(1, 3)
    print('PASS six-by-nine obstruction control: rank(R_(J,J))=3; '
          'l=z^T gives a diagonal P^2 of zero-eigenvalue points, so the edge is not finite.')


def main():
    F = fixed_input()
    # Distinct diagonal eigenspaces and the indicated directed three-cycle
    # prove geometric irreducibility; this also checks its nonzero entries.
    assert list(F[0].diagonal()) == [-1, 0, 1]
    assert F[1][0, 1] == F[1][1, 2] == F[2][2, 0] == 1
    matrix = check_p_first_transpose(F, F)
    rows = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16,
            17, 18, 19, 20, 21, 22, 23, 28, 29, 33, 34, 35, 36, 37,
            38, 39, 40, 41, 42, 43, 44, 48, 49, 50, 55, 56, 60, 61,
            62, 63, 65, 66]
    assert len(rows) == len(set(rows)) == matrix.cols == 48
    determinant = matrix[rows, :].det(method='domain-ge')
    assert determinant == 17496 == 2 ** 3 * 3 ** 7
    print(f'PASS fixed F, P=F: companion minor = {determinant}; rank = 48; kernel = 0.')
    check_rank_one_slice(F)
    check_rank_one_column_reconstruction()
    check_rank_one_fiber_profiles(F)
    check_fixed_f_true_intersection(F)
    check_cyclic_completion_reduction(F, 'semisimple')
    jordan_F = (F[1], F[0], F[2])
    assert jordan_F[0] ** 3 == sp.zeros(3) and jordan_F[0] ** 2 == unit(0, 2)
    check_cyclic_completion_reduction(jordan_F, 'Jordan3')
    check_cyclic_assumption_boundary()
    check_bilinear_rank_obstruction()
    print('SCOPE: for this fixed F a dense open set of P has no nonzero companion. '
          'No claim of nonexistence for all P, finite completed edges, or AS regularity.')


if __name__ == '__main__':
    main()
