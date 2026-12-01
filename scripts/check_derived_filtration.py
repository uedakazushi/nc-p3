#!/usr/bin/env python3
"""Exact dimensions for derived four-step and higher-degree flag certificates.

2026-12-01 / v1. Requires SymPy. These checks do not replace the proofs of
heart concentration, exact sequences, regularity, or existence of the maps.
"""

from itertools import product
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
    print(f"PASS r={r}: {4*r} states, degree-{q} monomial counts, terminal multiplicity {256*r**3}")

print("All derived-ladder and higher-degree flag dimension checks passed.")
