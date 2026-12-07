#!/usr/bin/env python3
"""Exact tangent calculation at the sharp central PBW example, 2026-12-07.

Run from the repository root:
    python computations/verify_central_pbw_rank_six_tangent.py

The JSON result is printed to standard output; no files are written.

Input: L_i=t*x_i-x_i*t, P_i=x_j*x_k+x_k*x_j+2*x_i*x_i-t*t,
and w=sum_i(L_i tensor P_i + P_i tensor L_i).  Tensor factors are numbered
0,1,2,3; coordinates x_0,x_1,x_2,t are numbered 0,1,2,3.

The finite candidate X_adj is the intersection of rank<=6 for 01|23 and 12|30.
At rank six its tangent equations are u^T delta(M) v=0 for the ten left
and ten right kernel vectors of each flattening.  Singleton ranks and
W_3/W_4 dimensions are checked to place the input in the open finite
Frobenius locus of thm:frobenius-tensor-reconstruction, nc-p3/sections/
frobenius_tensor.tex.  thm:canonical-four identifies its orbit convention.
None of these checks identifies the tangent with all AS deformations or
proves integrability, local component dimensions, or an AS component.
The transverse dimension is dim(T_w X / T_w(GL_4^4 w)); it is not an
identification with the Zariski tangent dimension of a coarse quotient.
For comparison, the manuscript's X_6 imposes the third rank condition
02|13 as well.  Its 300-row tangent system is checked separately below;
the 69-dimensional smoothness in thm:symmetric-open-all concerns X_6.

All ranks are over Q, using SymPy.  No modular or floating-point tests.
"""

from collections import defaultdict
from itertools import product
import json

import sympy as sp


WORDS = tuple(product(range(4), repeat=4))
INDEX = {word: i for i, word in enumerate(WORDS)}
L = [{(3, i): 1, (i, 3): -1} for i in range(3)]
P = [{((i + 1) % 3, (i + 2) % 3): 1,
      ((i + 2) % 3, (i + 1) % 3): 1, (i, i): 2, (3, 3): -1}
     for i in range(3)]


def potential(second):
    result = sp.zeros(256, 1)
    for first, other in zip(L, second):
        for a, ca in first.items():
            for b, cb in other.items():
                result[INDEX[a + b]] += ca * cb
                result[INDEX[b + a]] += ca * cb
    return result


def flatten(vector, left, right):
    matrix = sp.zeros(4 ** len(left), 4 ** len(right))
    for word, value in zip(WORDS, vector):
        row, column = 0, 0
        for i in left:
            row = 4 * row + word[i]
        for i in right:
            column = 4 * column + word[i]
        matrix[row, column] = value
    return matrix


def integral_vector(vector):
    denominator = sp.ilcm(*(sp.denom(x) for x in vector))
    return denominator * vector


def tangent_equations(matrix, left, right):
    lkernel = [integral_vector(x) for x in matrix.T.nullspace()]
    rkernel = [integral_vector(x) for x in matrix.nullspace()]
    assert len(lkernel) == len(rkernel) == 10
    equations = []
    for u, v in product(lkernel, rkernel):
        equations.append([u[4 * word[left[0]] + word[left[1]]]
                          * v[4 * word[right[0]] + word[right[1]]]
                          for word in WORDS])
    result = sp.Matrix(equations)
    assert result.shape == (100, 256) and result.rank() == 100
    return result


def intersection_dimension(annihilators, degree):
    words = tuple(product(range(4), repeat=degree))
    indices = {word: i for i, word in enumerate(words)}
    equations = []
    for position in range(degree - 1):
        for outer in product(range(4), repeat=degree - 2):
            for q in annihilators:
                row = [0] * (4 ** degree)
                for a, b in product(range(4), repeat=2):
                    word = outer[:position] + (a, b) + outer[position:]
                    row[indices[word]] = q[4 * a + b]
                equations.append(row)
    return 4 ** degree - sp.Matrix(equations).rank()


def main():
    w = potential(P)
    assert all(w[INDEX[word[1:] + word[:1]]] == -w[INDEX[word]] for word in WORDS)
    cuts = [((0, 1), (2, 3)), ((1, 2), (3, 0))]
    matrices = [flatten(w, left, right) for left, right in cuts]
    adjacent_ranks = [matrix.rank() for matrix in matrices]
    assert adjacent_ranks == [6, 6]
    singleton_ranks = [flatten(w, (i,), tuple(j for j in range(4) if j != i)).rank()
                       for i in range(4)]
    assert singleton_ranks == [4, 4, 4, 4]
    opposite_rank = flatten(w, (0, 2), (1, 3)).rank()

    # The two reconstructed relation spaces agree with <L_i,P_i>.
    relations = sp.Matrix(16, 6, lambda row, col: (L + P)[col].get(divmod(row, 4), 0))
    assert relations.rank() == 6
    assert all(relations.row_join(matrix).rank() == 6 for matrix in matrices)
    annihilators = relations.T.nullspace()
    intersection_dimensions = [intersection_dimension(annihilators, n) for n in (3, 4)]
    assert intersection_dimensions == [4, 1]

    equations = [tangent_equations(matrix, left, right)
                 for matrix, (left, right) in zip(matrices, cuts)]
    jacobian = equations[0].col_join(equations[1])
    jacobian_rank = jacobian.rank()
    assert jacobian.shape == (200, 256) and jacobian_rank == 179
    tangent_dimension = 256 - jacobian_rank
    third_equations = tangent_equations(flatten(w, (0, 2), (1, 3)), (0, 2), (1, 3))
    three_rank_jacobian = jacobian.col_join(third_equations)
    three_rank_jacobian_rank = three_rank_jacobian.rank()
    assert three_rank_jacobian_rank == 186

    # Infinitesimal GL_4^4 action: one E_ab on each tensor factor.
    orbit = sp.zeros(256, 64)
    for factor, a, b in product(range(4), repeat=3):
        for word, value in zip(WORDS, w):
            if word[factor] == b:
                changed = list(word)
                changed[factor] = a
                orbit[INDEX[tuple(changed)], 16 * factor + 4 * a + b] += value
    orbit_rank = orbit.rank()
    assert orbit_rank == 61 and jacobian * orbit == sp.zeros(200, 64)
    scalar_kernel = sp.zeros(64, 3)
    for factor in range(1, 4):
        for i in range(4):
            scalar_kernel[4 * i + i, factor - 1] = 1
            scalar_kernel[16 * factor + 4 * i + i, factor - 1] = -1
    assert scalar_kernel.rank() == 3 and orbit * scalar_kernel == sp.zeros(256, 3)

    # Eight parameter derivatives: p,s with q=1, three off-diagonal alpha,
    # and three beta.  P_i uses the symmetric lift of t*alpha_i.
    derivatives = []
    derivatives.append([{((i + 1) % 3, (i + 2) % 3): 1} for i in range(3)])
    derivatives.append([{(i, i): 1} for i in range(3)])
    for a, b in ((0, 1), (0, 2), (1, 2)):
        dp = [{} for _ in range(3)]
        dp[a] = {(3, b): -sp.Rational(1, 2), (b, 3): -sp.Rational(1, 2)}
        dp[b] = {(3, a): -sp.Rational(1, 2), (a, 3): -sp.Rational(1, 2)}
        derivatives.append(dp)
    for i in range(3):
        dp = [{} for _ in range(3)]
        dp[i] = {(3, 3): -1}
        derivatives.append(dp)
    pbw = sp.Matrix.hstack(*(potential(dp) for dp in derivatives))
    assert jacobian * pbw == sp.zeros(200, 8)
    pbw_rank = pbw.rank()
    orbit_pbw_rank = orbit.row_join(pbw).rank()
    assert pbw_rank == 8 and orbit_pbw_rank - orbit_rank == 7

    # f=-I on V, f(t)=t: applying f on tensor factors 1 and 3 symmetrizes w.
    signs = [(-1 if word[1] < 3 else 1) * (-1 if word[3] < 3 else 1)
             for word in WORDS]
    symmetric_values = defaultdict(set)
    for word, value, sign in zip(WORDS, w, signs):
        symmetric_values[tuple(sorted(word))].add(sign * value)
    assert all(len(values) == 1 for values in symmetric_values.values())
    multisets = sorted(symmetric_values)
    assert len(multisets) == 35
    symmetric_space = sp.Matrix(256, 35,
        lambda i, j: signs[i] if tuple(sorted(WORDS[i])) == multisets[j] else 0)
    restricted = jacobian * symmetric_space
    restricted_rank = restricted.rank()
    symmetric_tangent = symmetric_space * sp.Matrix.hstack(*restricted.nullspace())
    symmetric_tangent_dimension = symmetric_tangent.rank()
    orbit_symmetric_rank = orbit.row_join(symmetric_tangent).rank()
    joint_rank = orbit.row_join(pbw).row_join(symmetric_tangent).rank()
    assert restricted_rank == 10 and symmetric_tangent_dimension == 25
    assert orbit_symmetric_rank - orbit_rank == 9
    assert three_rank_jacobian * orbit.row_join(symmetric_tangent) == sp.zeros(300, 64 + 25)
    assert orbit_symmetric_rank == 256 - three_rank_jacobian_rank

    result = {
        "status": "PASS",
        "arithmetic": "exact rational",
        "input": "S(1,1,2), alpha=0, beta=(1,1,1); w=sum(L_i tensor P_i+P_i tensor L_i)",
        "definition_source": {
            "path": "sections/frobenius_tensor.tex",
            "label": "thm:frobenius-tensor-reconstruction",
            "orbit_convention": "sections/four_window.tex, thm:canonical-four",
        },
        "finite_frobenius_checks": {
            "singleton_ranks": singleton_ranks,
            "adjacent_ranks_01_23_and_12_30": adjacent_ranks,
            "opposite_rank_02_13": opposite_rank,
            "intersection_dimensions_W3_W4_each_start": intersection_dimensions,
            "relations_recovered": True,
            "cyclic_rotation": "minus w",
        },
        "tangent": {
            "locus": "X_adj: only the two adjacent flattening rank conditions",
            "matrix_shape": list(jacobian.shape),
            "individual_equation_ranks": [100, 100],
            "combined_equation_rank": jacobian_rank,
            "affine_dimension": tangent_dimension,
            "projective_dimension": tangent_dimension - 1,
            "affine_GL4x4_orbit_rank": orbit_rank,
            "projective_orbit_rank": orbit_rank - 1,
            "orbit_lies_in_tangent": True,
            "infinitesimal_stabilizer_dimension": 64 - orbit_rank,
            "infinitesimal_stabilizer": "only the three scalar-factor combinations with sum zero",
            "transverse_dimension": tangent_dimension - orbit_rank,
        },
        "three_rank_comparison": {
            "locus": "X_6: all three flattening rank conditions",
            "definition_source": "sections/clifford_rank_slice.tex, subsection on the three-rank cut",
            "smoothness_source": "sections/symmetric_ci_tangent.tex, thm:symmetric-open-all",
            "matrix_shape": list(three_rank_jacobian.shape),
            "combined_equation_rank": three_rank_jacobian_rank,
            "extra_independent_third_rank_conditions": three_rank_jacobian_rank - jacobian_rank,
            "affine_tangent_dimension": 256 - three_rank_jacobian_rank,
            "projective_tangent_dimension": 255 - three_rank_jacobian_rank,
            "transverse_dimension": 256 - three_rank_jacobian_rank - orbit_rank,
            "tangent_spanned_by_orbit_and_symmetric_CI_directions": True,
            "third_rank_constraint_on_PBW_derivatives_rank": (third_equations * pbw).rank(),
            "consistency_with_existing_smooth_69_theorem": "PASS: different loci; no contradiction",
        },
        "known_directions": {
            "PBW_parameter_derivatives_rank": pbw_rank,
            "PBW_directions_mod_orbit": orbit_pbw_rank - orbit_rank,
            "symmetric_Sym4_ambient_dimension": 35,
            "symmetric_constraint_rank": restricted_rank,
            "symmetric_affine_tangent_dimension": symmetric_tangent_dimension,
            "Clifford_directions_mod_orbit": orbit_symmetric_rank - orbit_rank,
            "joint_PBW_Clifford_directions_mod_orbit": joint_rank - orbit_rank,
            "intersection_of_the_two_images_mod_orbit": orbit_pbw_rank + orbit_symmetric_rank - joint_rank - orbit_rank,
            "remaining_tangent_outside_both_spans": 256 - jacobian_rank - joint_rank,
        },
        "scope": (
            "Tangent to the two rank-six determinantal conditions, on the open finite Frobenius locus. "
            "Transverse means the linear quotient by the infinitesimal orbit, not the tangent space of a coarse quotient. "
            "No claim that all tangent vectors integrate, preserve all-degree Koszul/AS regularity, "
            "or determine an actual target component. The PBW and symmetric subspace computations "
            "are tangent comparisons; their AS family interpretation uses the manuscript's separate proofs."
        ),
    }
    print(json.dumps(result, ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
