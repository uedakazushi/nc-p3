#!/usr/bin/env python3
"""Exact small comparison at four singular-Hesse central PBW points.

Exact certificate, 2026-12-07.  All arithmetic is rational.
The adjacent tangent is a determinantal tangent, and its quotient by the
orbit is a vector-space quotient, not a coarse moduli tangent space.
"""

from itertools import combinations_with_replacement, product
import argparse
import json
from pathlib import Path

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_obstructions import schur_data


def rank(matrix):
    return len(matrix.to_DM().to_field().rref()[1])


def action_matrix(tensor):
    result = sp.zeros(256, 64)
    for position, a, b in product(range(4), repeat=3):
        for word, value in zip(base.WORDS, tensor):
            if value and word[position] == b:
                target = word[:position] + (a,) + word[position+1:]
                result[base.INDEX[target], 16*position+4*a+b] += value
    return result


def symmetrizer_matrix(tensor, first, second):
    action = action_matrix(tensor)[:, 16*second:16*(second+1)]
    permuted = sp.zeros(256, 16)
    for word in base.WORDS:
        target = list(word)
        target[first], target[second] = target[second], target[first]
        permuted[base.INDEX[tuple(target)], :] = action[base.INDEX[word], :]
    return action - permuted


def intersections(relations, degree):
    annihilators = relations.T.nullspace()
    words = tuple(product(range(4), repeat=degree))
    indices = {word: i for i, word in enumerate(words)}
    equations = []
    for position in range(degree-1):
        for outer in product(range(4), repeat=degree-2):
            for functional in annihilators:
                row = [0] * (4**degree)
                for a, b in product(range(4), repeat=2):
                    word = outer[:position] + (a, b) + outer[position:]
                    row[indices[word]] = functional[4*a+b]
                equations.append(row)
    return 4**degree-rank(sp.Matrix(equations))


def pbw_directions():
    # At s=0 the old diagonal-zero alpha gauge is invalid.  Use all six
    # symmetric alpha directions, then remove orbit directions explicitly.
    changes = [[{((i+1)%3, (i+2)%3): 1} for i in range(3)],
               [{(i, i): 1} for i in range(3)]]
    labels = ["p", "s"]
    for a, b in combinations_with_replacement(range(3), 2):
        derivative = [{} for _ in range(3)]
        derivative[a][(3, b)] = -sp.Rational(1, 2)
        derivative[a][(b, 3)] = -sp.Rational(1, 2)
        if a != b:
            derivative[b][(3, a)] = -sp.Rational(1, 2)
            derivative[b][(a, 3)] = -sp.Rational(1, 2)
        changes.append(derivative)
        labels.append(f"alpha{a}{b}")
    for i in range(3):
        derivative = [{} for _ in range(3)]
        derivative[i] = {(3, 3): -1}
        changes.append(derivative)
        labels.append(f"beta{i}")
    return sp.Matrix.hstack(*(base.potential(change) for change in changes)), labels


def projective_diagonal_stabilizer(tensor):
    action = action_matrix(tensor)
    diagonal_action = sum((action[:, 16*i:16*(i+1)] for i in range(4)), sp.zeros(256, 16))
    traceless = []
    for a in range(4):
        for b in range(4):
            if a != b:
                matrix = sp.zeros(4, 4)
                matrix[a, b] = 1
                traceless.append(matrix)
    for a in range(3):
        matrix = sp.zeros(4, 4)
        matrix[a, a], matrix[3, 3] = 1, -1
        traceless.append(matrix)
    coordinates = sp.Matrix.hstack(*(sp.Matrix(16, 1, list(matrix)) for matrix in traceless))
    constraint = (diagonal_action*coordinates).row_join(-tensor)
    kernel = constraint.nullspace()
    basis = [sum((vector[i]*traceless[i] for i in range(15)), sp.zeros(4, 4))
             for vector in kernel]
    return basis


def examine(s, beta):
    relations_dict = [{((i+1)%3, (i+2)%3): 1,
                       ((i+2)%3, (i+1)%3): 1,
                       (i, i): s, (3, 3): -beta[i]} for i in range(3)]
    tensor = base.potential(relations_dict)
    assert all(tensor[base.INDEX[word[1:]+word[:1]]] == -tensor[base.INDEX[word]]
               for word in base.WORDS)
    cuts = [((0, 1), (2, 3)), ((1, 2), (3, 0)), ((0, 2), (1, 3))]
    ranks = [rank(base.flatten(tensor, *cut)) for cut in cuts]
    singles = [rank(base.flatten(tensor, (i,), tuple(j for j in range(4) if j != i)))
               for i in range(4)]
    assert ranks == [6, 6, 6] and singles == [4, 4, 4, 4]
    relations = sp.Matrix(16, 6, lambda row, col:
                         (base.L+relations_dict)[col].get(divmod(row, 4), 0))
    assert rank(relations) == 6
    assert all(rank(relations.row_join(base.flatten(tensor, *cut))) == 6 for cut in cuts[:2])
    dimensions = [intersections(relations, degree) for degree in (3, 4)]
    assert dimensions == [4, 1]

    schur = [schur_data(tensor, *cut) for cut in cuts]
    adjacent = schur[0]["linear"].col_join(schur[1]["linear"])
    three = adjacent.col_join(schur[2]["linear"])
    adjacent_rank, three_rank = rank(adjacent), rank(three)
    assert three_rank == 186
    orbit = action_matrix(tensor)
    orbit_rank = rank(orbit)
    assert adjacent*orbit == sp.zeros(200, 64)
    symmetrizers = [symmetrizer_matrix(tensor, *pair) for pair in ((0, 2), (1, 3))]
    symmetrizer_ranks = [rank(matrix) for matrix in symmetrizers]
    identity = sp.Matrix(16, 1, list(sp.eye(4)))
    assert symmetrizer_ranks == [15, 15]
    assert all(matrix*identity == sp.zeros(256, 1) for matrix in symmetrizers)

    signs = [(-1 if word[1] < 3 else 1)*(-1 if word[3] < 3 else 1) for word in base.WORDS]
    symmetric_tensor = sp.Matrix([sign*value for sign, value in zip(signs, tensor)])
    multisets = sorted(set(tuple(sorted(word)) for word in base.WORDS))
    symmetric_space = sp.Matrix(256, 35, lambda i, j:
        signs[i] if tuple(sorted(base.WORDS[i])) == multisets[j] else 0)
    assert rank(symmetric_space.row_join(tensor)) == 35
    symmetric_constraint = adjacent*symmetric_space
    assert rank(symmetric_constraint) == 10
    symmetric_tangent = symmetric_space*sp.Matrix.hstack(*symmetric_constraint.nullspace())
    assert symmetric_tangent.cols == 25
    orbit_ci_rank = rank(orbit.row_join(symmetric_tangent))
    assert orbit_ci_rank == 70
    lie_basis = projective_diagonal_stabilizer(symmetric_tensor)
    assert len(lie_basis) == 61-orbit_rank

    pbw, pbw_labels = pbw_directions()
    assert adjacent*pbw == sp.zeros(200, pbw.cols)
    pbw_rank = rank(pbw)
    orbit_pbw_rank = rank(orbit.row_join(pbw))
    joint = rank(orbit.row_join(pbw).row_join(symmetric_tangent))
    assert 1-s**3 != 0  # The dual four quadrics are a base-point-free CI.
    expected = {
        (0, (1, 1, 1)): (179, 61, 5, 1, 13, 3),
        (0, (0, 0, 0)): (177, 58, 8, 4, 16, 5),
        (-2, (1, 1, 1)): (178, 59, 7, 3, 15, 4),
        (0, (1, 1, 0)): (179, 60, 6, 2, 14, 3),
    }[(s, tuple(beta))]
    observed = (adjacent_rank, orbit_rank, orbit_pbw_rank-orbit_rank,
                orbit_pbw_rank+orbit_ci_rank-joint-orbit_rank,
                joint-orbit_rank, 256-adjacent_rank-joint)
    assert observed == expected
    return {
        "s": s, "beta": list(beta), "alpha": 0,
        "singleton_ranks": singles, "all_three_flattening_ranks": ranks,
        "W3_W4": dimensions,
        "positive_opposite_symmetrizer_kernel_dimensions": [16-r for r in symmetrizer_ranks],
        "positive_opposite_symmetrizer_kernels": "k I4",
        "adjacent_equation_rank": adjacent_rank,
        "adjacent_affine_tangent_dimension": 256-adjacent_rank,
        "GL4_fourfold_affine_orbit_dimension": orbit_rank,
        "projective_orbit_dimension": orbit_rank-1,
        "projective_stabilizer_lie_dimension": 61-orbit_rank,
        "adjacent_tangent_mod_orbit_dimension": 256-adjacent_rank-orbit_rank,
        "three_cut_equation_rank": three_rank,
        "three_cut_affine_tangent_dimension": 70,
        "Clifford_tangent_mod_orbit_dimension": 70-orbit_rank,
        "projective_stabilizer_in_symmetric_coordinates_traceless_basis":
            [[[str(x) for x in matrix.row(i)] for i in range(4)] for matrix in lie_basis],
        "PBW_full_symmetric_alpha_derivative_labels": pbw_labels,
        "PBW_derivative_rank": pbw_rank,
        "PBW_derivative_mod_orbit_dimension": orbit_pbw_rank-orbit_rank,
        "PBW_plus_CI_mod_orbit_dimension": joint-orbit_rank,
        "PBW_CI_intersection_mod_orbit_dimension": orbit_pbw_rank+orbit_ci_rank-joint-orbit_rank,
        "remaining_adjacent_tangent_outside_PBW_plus_CI": 256-adjacent_rank-joint,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = {"status": "PASS", "arithmetic": "exact rational", "points": [],
              "scope": "Determinantal tangents and their linear quotients by the orbit, not coarse moduli tangents or full local rings."}
    for s, beta in ((0, (1, 1, 1)), (0, (0, 0, 0)), (-2, (1, 1, 1)), (0, (1, 1, 0))):
        result["points"].append(examine(s, beta))
    if args.output:
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
    print(json.dumps(result, ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
