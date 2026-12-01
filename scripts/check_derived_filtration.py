#!/usr/bin/env python3
"""Exact dimensions for derived four-step and higher-degree flag certificates.

2026-12-01 / v3. Requires SymPy. These checks do not replace the general proofs
of heart concentration, exact sequences, regularity, or existence of the maps.
The added Koszul checks verify actual multigraded differentials in the
commutative polynomial example, not just Euler characteristics.
"""

from itertools import combinations, product
from math import comb

import sympy as sp


C = sp.Matrix([[1, 4, 10, 20], [0, 1, 4, 10], [0, 0, 1, 4], [0, 0, 0, 1]])
D = sp.Matrix([[1, 3, 3, 1], [0, 1, 2, 1], [0, 0, 1, 1], [0, 0, 0, 1]])
L = sp.zeros(4)
for i in range(1, 4):
    L[i, i - 1] = 1
P = -C * C.inv().T
v_B = C * sp.ones(4, 1)
period = sp.symbols("r", integer=True, positive=True)
Q_period = sum(
    (sp.expand_func(sp.binomial(4 * period, j)) * L**j for j in range(4)),
    sp.zeros(4),
)
P_period = D * Q_period * D.inv()
dimension_columns = [sp.simplify((P_period - sp.eye(4))**i * v_B) for i in range(4)]
assert sp.simplify(dimension_columns[3] - 256 * period**3 * sp.ones(4, 1)) == sp.zeros(4, 1)
assert sp.simplify((P_period - sp.eye(4))**4) == sp.zeros(4)
for i in range(3):
    assert sp.simplify(P_period * dimension_columns[i] - dimension_columns[i] - dimension_columns[i + 1]) == sp.zeros(4, 1)
assert sp.simplify(P_period * dimension_columns[3] - dimension_columns[3]) == sp.zeros(4, 1)
print("PASS symbolic period r: four cone dimensions and terminal 256 r^3 delta")


def quotient_dimension(codimension, cut_degree, degree):
    if degree < 0:
        return 0
    return sum(
        comb(degree - sum(exponents) + 3 - codimension, 3 - codimension)
        for exponents in product(range(cut_degree), repeat=codimension)
        if sum(exponents) <= degree
    )


def koszul_multidegree_homology(eligible):
    """Ranks of the Koszul differential on one divisible-monomial block."""
    bases = [list(combinations(range(eligible), k)) for k in range(eligible + 1)]
    differentials = {}
    for k in range(1, eligible + 1):
        rows = {subset: row for row, subset in enumerate(bases[k - 1])}
        differential = sp.zeros(len(rows), len(bases[k]))
        for col, subset in enumerate(bases[k]):
            for position in range(k):
                face = subset[:position] + subset[position + 1:]
                differential[rows[face], col] = (-1)**position
        differentials[k] = differential
        if k > 1:
            assert differentials[k - 1] * differential == sp.zeros(
                len(bases[k - 2]), len(bases[k])
            )
    ranks = {k: matrix.rank() for k, matrix in differentials.items()}
    homology = [
        len(bases[k]) - ranks.get(k, 0) - ranks.get(k + 1, 0)
        for k in range(eligible + 1)
    ]
    assert all(value == 0 for value in homology[1:])
    assert homology[0] == (1 if eligible == 0 else 0)
    return homology[0]


block_h0 = {eligible: koszul_multidegree_homology(eligible) for eligible in range(5)}


def monomials_of_degree(degree):
    if degree < 0:
        return
    for a in range(degree + 1):
        for b in range(degree - a + 1):
            for c in range(degree - a - b + 1):
                yield (a, b, c, degree - a - b - c)


for r in (1, 2, 3):
    q = 4 * r
    dims = [column.subs(period, r) for column in dimension_columns]
    geometric = sp.Matrix(
        4, 4,
        lambda vertex, stage: sum(
            quotient_dimension(stage, q, stage * q + summand - vertex)
            for summand in range(4)
        ),
    )
    assert geometric == sp.Matrix.hstack(*dims)
    # State (i,a) is F^a G_i. At the last a, use the actual F^r filtration.
    A = sp.zeros(4 * r)
    for stage in range(4):
        for a in range(r):
            source = stage * r + a
            if a + 1 < r:
                A[source + 1, source] = 1
            else:
                A[stage * r, source] = 1
                if stage < 3:
                    A[(stage + 1) * r, source] = 1
    M = sp.Matrix.hstack(*(P**a * dims[stage] for stage in range(4) for a in range(r)))
    assert M * A == P * M
    assert M[:, 0] == v_B
    assert all(x.is_Integer and x >= 0 for x in M)
    spectral = sp.symbols("t")
    assert sp.expand(A.charpoly(spectral).as_expr() - (spectral**r - 1)**4) == 0
    assert M[:, 3 * r] == 256 * r**3 * sp.ones(4, 1)
    # For every corner offset of the four-vertex fold, check the actual
    # degree-jr Koszul slice for x_0^(4r), ..., x_(j-1)^(4r).
    for stage in range(1, 5):
        for offset in range(-3, 4):
            degree = stage * q + offset
            h0 = sum(
                block_h0[sum(exponents[i] >= q for i in range(stage))]
                for exponents in monomials_of_degree(degree)
            )
            if stage < 4:
                assert h0 == quotient_dimension(stage, q, degree)
            else:
                assert h0 == 0
    print(f"PASS r={r}: {4*r} states, degree-{q} monomial counts, terminal multiplicity {256*r**3}")
    print(f"PASS r={r}: all four Koszul slices, seven corner offsets, no higher homology; last slice acyclic")

# Elliptic finite-type certificate: the fourth column is a moving point
# family, not one fixed point module. These identities check dimensions
# and multiplicities only; the actual short exact sequences and the
# non-torsion motion of the family are proved in the manuscript.
elliptic_N = sp.Matrix([16, 12, 8, 4])
delta = sp.ones(4, 1)
elliptic_G1 = (P - sp.eye(4)) * v_B
elliptic_G2 = (P - sp.eye(4)) * elliptic_G1
elliptic_factors = [s + shift for s in range(4) for shift in (8, 6, 6, 4)]
elliptic_factor_dims = [sp.Matrix([4 * (k - t) for t in range(4)])
                        for k in elliptic_factors]
assert sum(elliptic_factor_dims, sp.zeros(4, 1)) == elliptic_G2
assert len(elliptic_factors) == 16
assert sum(4 * (k - 4) for k in elliptic_factors) == 224
assert elliptic_G2 == 16 * elliptic_N + 224 * delta
assert (P - sp.eye(4)) * elliptic_N == 16 * delta
assert P * delta == delta
elliptic_M = sp.Matrix.hstack(v_B, elliptic_G1, elliptic_N, delta)
elliptic_A = sp.Matrix([[1, 0, 0, 0], [1, 1, 0, 0],
                       [0, 16, 1, 0], [0, 224, 16, 1]])
assert elliptic_M * elliptic_A == P * elliptic_M
print("PASS elliptic moving-family dimensions: three fixed modules, 16 N factors and 224 point factors")
print("Scope: point family moves under F; this is not a finite fixed-module certificate.")

print("All derived-ladder and higher-degree flag dimension checks passed.")
