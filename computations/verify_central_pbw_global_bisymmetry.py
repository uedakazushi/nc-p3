#!/usr/bin/env python3
"""All-coefficient positive opposite symmetrizers of central PBW tensors.

Exact certificate, 2026-12-07.  Run from the repository root:
    python computations/verify_central_pbw_global_bisymmetry.py

Only a summary JSON is printed; no files are written.  This checks exact
polynomial identities.  Global component membership additionally uses the
closed symmetrizer rank condition and the manuscript's irreducible-family proof.
"""

from itertools import combinations_with_replacement, permutations
import json

import sympy as sp

import verify_central_pbw_rank_six_tangent as base


def act(vector, matrix, position):
    result = sp.zeros(256, 1)
    for word, value in zip(base.WORDS, vector):
        if value == 0:
            continue
        for target in range(4):
            moved = word[:position] + (target,) + word[position + 1:]
            result[base.INDEX[moved]] += matrix[target, word[position]] * value
    return result


def permute(vector, positions):
    result = sp.zeros(256, 1)
    for word, value in zip(base.WORDS, vector):
        result[base.INDEX[tuple(word[i] for i in positions)]] = value
    return result


def zero(vector):
    return all(sp.expand(entry) == 0 for entry in vector)


def main():
    p, q, s = sp.symbols("p q s")
    beta = sp.symbols("beta0:3")
    entries = {(i, j): sp.Symbol(f"alpha{i}{j}")
               for i, j in combinations_with_replacement(range(3), 2)}
    alpha = sp.Matrix(3, 3, lambda i, j: entries[tuple(sorted((i, j)))])
    relations = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        relation = {(j, k): p, (k, j): q, (i, i): s, (3, 3): -beta[i]}
        for j in range(3):
            relation[(3, j)] = -alpha[i, j] / 2
            relation[(j, 3)] = -alpha[i, j] / 2
        relations.append(relation)
    tensor = base.potential(relations)
    assert zero(permute(tensor, (1, 2, 3, 0)) + tensor)

    h = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"h{i}{j}"))
    transformed = act(tensor, h, 2)
    equations = transformed - permute(transformed, (2, 1, 0, 3))
    coefficient = lambda word: sp.expand(equations[base.INDEX[word]])

    # H = [A a; b^T d].  The following coefficient equations successively
    # imply a=0, A=d I, d(p-q)=0, and b=0 whenever s is invertible.
    first_pivots = []
    for j in range(3):
        i = (j + 1) % 3
        word = (i, i, j, i)
        assert sp.expand(coefficient(word) - s * h[j, 3]) == 0
        first_pivots.append(word)
    a_zero = {h[j, 3]: 0 for j in range(3)}
    diagonal_pivots = []
    for i in range(3):
        for j in range(3):
            word = (3, i, j, i)
            expected = s * (h[j, i] - h[3, 3] * int(i == j))
            assert sp.expand(coefficient(word).subs(a_zero) - expected) == 0
            diagonal_pivots.append(word)
    scalar_block = a_zero | {h[i, j]: h[3, 3] * int(i == j)
                             for i in range(3) for j in range(3)}
    assert sp.expand(coefficient((3, 0, 1, 2)).subs(scalar_block)
                     - h[3, 3] * (p - q)) == 0
    last_pivots = []
    for i in range(3):
        word = (i, 3, 3, i)
        assert sp.expand(coefficient(word).subs(scalar_block) + s * h[3, i]) == 0
        last_pivots.append(word)

    # A specified maximal minor detects the divisor with multiplicity one.
    # Columns follow the pivot order a, A, d, b, not row-major H order.
    pivot_words = first_pivots + diagonal_pivots + [(3, 0, 1, 2)] + last_pivots
    variables = ([h[j, 3] for j in range(3)]
                 + [h[j, i] for i in range(3) for j in range(3)]
                 + [h[3, 3]] + [h[3, i] for i in range(3)])
    selected_matrix = sp.Matrix([[sp.diff(coefficient(word), variable)
                                 for variable in variables]
                                for word in pivot_words])
    selected_minor = sp.factor(selected_matrix.det(method="domain-ge"))
    assert sp.expand(selected_minor + s**15 * (p - q)) == 0

    # Conversely, these equations imply the entire 256-equation system.
    scalar_matrix = scalar_block | {h[3, i]: 0 for i in range(3)}
    alternating = sp.zeros(256, 1)
    orientation = (3, 0, 1, 2)
    for permutation in permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(4) for j in range(i + 1, 4))
        word = tuple(orientation[i] for i in permutation)
        alternating[base.INDEX[word]] = (-1) ** inversions
    residual = equations.subs(scalar_matrix)
    assert zero(residual - h[3, 3] * (p - q) * alternating)
    assert zero(tensor - permute(tensor, (2, 1, 0, 3)) - (p - q) * alternating)
    assert zero(tensor - permute(tensor, (0, 3, 2, 1)) - (p - q) * alternating)

    # The p=q parameter curve of smooth Hesse quotients is irreducible.
    parameter = sp.Symbol("s")
    assert sp.expand((2 + parameter**3)**3 - 27 * parameter**3
                     - (parameter**3 - 1)**2 * (parameter**3 + 8)) == 0

    # Point-graph convention and its marked Hesse translation point.
    x, y, z = sp.symbols("X Y Z")
    point_matrix = sp.Matrix([[s*x, q*z, p*y],
                             [p*z, s*y, q*x],
                             [q*y, p*x, s*z]])
    hesse = p*q*s*(x**3+y**3+z**3) - (p**3+q**3+s**3)*x*y*z
    assert sp.expand(point_matrix.det() + hesse) == 0
    assert point_matrix.subs({x: 1, y: -1, z: 0}) * sp.Matrix([p, q, s]) == sp.zeros(3, 1)
    assert sp.expand(hesse.subs({x: y, y: x}, simultaneous=True) - hesse) == 0
    fixed_point_cube = -(p + q)**3
    assert sp.expand((p**3 + q**3 + fixed_point_cube)**3
                     - 27*p**3*q**3*fixed_point_cube) == 0

    print(json.dumps({
        "status": "PASS",
        "arithmetic": "exact polynomial identities over Q",
        "coefficient_parameters": 12,
        "linear_unknowns": 16,
        "full_coefficient_equations": 256,
        "pivots": {
            "H_t_V_component": first_pivots,
            "A_minus_d_identity": diagonal_pivots,
            "d_times_p_minus_q": [3, 0, 1, 2],
            "H_V_t_component": last_pivots,
        },
        "localized_at_s": "H=d I4, d*(p-q)=0",
        "specified_16_by_16_minor": "-s^15*(p-q)",
        "maximal_minor_ideal_after_inverting_s": "(p-q)",
        "positive_opposite_kernel_if_p_equals_q": "k I4",
        "positive_opposite_kernel_if_p_not_equal_q": "0",
        "same_result_for_02_and_13": True,
        "arbitrary_symmetric_alpha_and_beta": True,
        "tensor_minus_each_opposite_swap": "(p-q) Alt(t,x0,x1,x2)",
        "Hesse_point_graph_convention": "sigma([1:-1:0])=[p:q:s]",
        "Hesse_coordinate_exchange_preserves_curve": True,
        "scope": "All-coefficient linear symmetrizer certificate; global component containment uses separate geometric arguments.",
    }, ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
