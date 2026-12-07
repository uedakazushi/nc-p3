#!/usr/bin/env python3
"""Exact local and endpoint checks for the sharp PBW/Clifford incidence.

Run from the repository root with Python and SymPy.  The proof of generic regularity and of the all-indexed
isomorphism criterion uses the existing symmetric-CI theorems; this script
checks duality, the infinitesimal PGL orbit, and a transverse 20-pair endpoint.
"""
from itertools import combinations
import json
import sympy as sp

variables = sp.symbols("X0 X1 X2 T")
monomials = tuple(variables[i] * variables[j] for i in range(4) for j in range(i, 4))


def column(poly):
    expanded = sp.Poly(sp.expand(poly), *variables)
    return sp.Matrix([expanded.coeff_monomial(mon) for mon in monomials])


def symmetric_matrix(poly):
    return sp.hessian(poly, variables) / 2


def normalize(vector):
    entries = list(vector)
    first = next(x for x in entries if x != 0)
    return tuple(x / first for x in entries)


q0 = [variables[i]**2 - 2 * variables[(i+1) % 3] * variables[(i+2) % 3]
      for i in range(3)]
q0.append(variables[3]**2 - sum(variables[i] * variables[j]
                              for i, j in combinations(range(3), 2)))
l0 = sp.Matrix.hstack(*(column(q) for q in q0))
assert l0.rank() == 4

relations = sp.zeros(16, 6)
for i in range(3):
    j, k = (i+1) % 3, (i+2) % 3
    relations[4*j+k, i] = relations[4*k+j, i] = 1
    relations[4*i+i, i], relations[15, i] = 2, 1
    relations[12+i, 3+i] = relations[4*i+3, 3+i] = 1
assert relations.rank() == 6
dual_tensors = sp.Matrix.hstack(*(sp.Matrix(16, 1, list(symmetric_matrix(q))) for q in q0))
assert relations.T * dual_tensors == sp.zeros(6, 4)

# Infinitesimal GL4 orbit in Hom(L, Sym^2/L): scalar direction is the kernel.
quotient = sp.Matrix.vstack(*(vector.T for vector in l0.T.nullspace()))
assert quotient.shape == (6, 10)
orbit_columns = []
for i in range(4):
    for j in range(4):
        derivatives = sp.Matrix.hstack(*(column(variables[j] * sp.diff(q, variables[i]))
                                         for q in q0))
        orbit_columns.append(sp.Matrix(24, 1, list(quotient * derivatives)))
orbit = sp.Matrix.hstack(*orbit_columns)
assert orbit.rank() == 15
assert len(orbit.nullspace()) == 1

linear_forms = list(variables) + [sum(variables)]
q1 = [linear_forms[i]**2 - linear_forms[4]**2 for i in range(4)]
l1 = sp.Matrix.hstack(*(column(q) for q in q1))
assert l1.rank() == 4
qmatrices = [symmetric_matrix(q) for q in q1]
triples = tuple(combinations(range(4), 3))
endpoint_coefficients, endpoint_points = [], []
transverse_ranks = []
for i, j in combinations(range(5), 2):
    coefficients = sp.zeros(4, 1)
    if i < 4:
        coefficients[i] += 1
    if j < 4:
        coefficients[j] -= 1
    matrix = sum((coefficients[a] * qmatrices[a] for a in range(4)), sp.zeros(4))
    assert matrix.rank() == 2
    expected = linear_forms[i]**2 - linear_forms[j]**2
    assert matrix == symmetric_matrix(expected)
    jacobian = []
    for rows in triples:
        for cols in triples:
            submatrix = matrix.extract(rows, cols)
            adjugate = submatrix.adjugate()
            jacobian.append([(adjugate * qmatrices[a].extract(rows, cols)).trace()
                             for a in range(4)])
    rank = sp.Matrix(jacobian).rank()
    assert rank == 3
    transverse_ranks.append(rank)
    endpoint_coefficients.append(normalize(coefficients))
    for sign in (-1, 1):
        form = linear_forms[i] + sign * linear_forms[j]
        point = sp.Matrix([sp.diff(form, x) for x in variables])
        endpoint_points.append(normalize(point))
assert len(set(endpoint_coefficients)) == 10
assert len(set(endpoint_points)) == 20

print(json.dumps({
    "status": "PASS",
    "sharp_dual_quadrics": [str(q) for q in q0],
    "dual_relation_pairing_shape": [6, 4],
    "sharp_gl4_orbit_rank": orbit.rank(),
    "clifford_parameter_dimension": 24,
    "clifford_transverse_dimension": 24 - orbit.rank(),
    "endpoint_rank_two_quadrics": len(endpoint_coefficients),
    "endpoint_distinct_points": len(endpoint_points),
    "endpoint_transverse_jacobian_ranks": transverse_ranks,
    "pencil": "L_s = span((1-s)*q0[i]+s*q1[i]); q1[i]=Yi^2-(sum Yj)^2",
    "scope": "exact dual pairing, tangent orbit and endpoint transversality; general AS and indexed comparison use the stated theorems",
}, sort_keys=True, separators=(",", ":")))
