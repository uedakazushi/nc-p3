#!/usr/bin/env python3
"""Second-order adjacent-rank obstructions at s_i=0, beta=(1,1,1).

Exact certificate, 2026-12-07.  The seven actual tensor parameters are
p-1, s_0,s_1,s_2, alpha_00,alpha_11,alpha_22, with q=1,beta=(1,1,1).
The s_i are independent.  No conclusion about a full local ring is made
by this finite rational computation.
"""

from itertools import combinations_with_replacement
import argparse
import json
from pathlib import Path

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as old


def family_directions():
    changes = [[{((i+1)%3, (i+2)%3): 1} for i in range(3)]]
    labels = ["p"]
    for i in range(3):
        derivative = [{} for _ in range(3)]
        derivative[i] = {(i, i): 1}
        changes.append(derivative)
        labels.append(f"s{i}")
    for i in range(3):
        derivative = [{} for _ in range(3)]
        derivative[i] = {(3, i): -sp.Rational(1, 2), (i, 3): -sp.Rational(1, 2)}
        changes.append(derivative)
        labels.append(f"alpha{i}{i}")
    return sp.Matrix.hstack(*(base.potential(change) for change in changes)), labels


def compute():
    relations = [{((i+1)%3, (i+2)%3): 1,
                  ((i+2)%3, (i+1)%3): 1, (3, 3): -1} for i in range(3)]
    tensor = base.potential(relations)
    cuts = [old.schur_data(tensor, (0, 1), (2, 3)), old.schur_data(tensor, (1, 2), (3, 0))]
    linear = cuts[0]["linear"].col_join(cuts[1]["linear"])
    assert linear.rank() == 179
    tangent = sp.Matrix.hstack(*linear.nullspace())
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    assert tangent.cols == 77 and cokernel.shape == (21, 200)
    orbit = old.orbit_matrix(tensor)
    assert orbit.cols == 61 and linear*orbit == sp.zeros(200, 61)
    pbw, labels = family_directions()
    assert linear*pbw == sp.zeros(200, 7)
    assert orbit.row_join(pbw).rank() == 68

    signs = [(-1 if word[1] < 3 else 1)*(-1 if word[3] < 3 else 1) for word in base.WORDS]
    multisets = sorted(set(tuple(sorted(word)) for word in base.WORDS))
    symmetric = sp.Matrix(256, 35, lambda i, j:
        signs[i] if tuple(sorted(base.WORDS[i])) == multisets[j] else 0)
    ci = symmetric*sp.Matrix.hstack(*(linear*symmetric).nullspace())
    assert ci.cols == 25 and orbit.row_join(ci).rank() == 70
    intersection = pbw[:, 1:4]
    assert orbit.row_join(intersection).rank() == 64
    assert orbit.row_join(ci).row_join(intersection).rank() == 70
    ci_extra, _ = old.extras(orbit.row_join(intersection), ci)
    assert ci_extra.cols == 6
    pbw_extra = pbw[:, [0, 4, 5, 6]]
    prefix = orbit.row_join(intersection).row_join(ci_extra).row_join(pbw_extra)
    assert prefix.rank() == 74
    remaining, _ = old.extras(prefix, (tangent-old.rotation(tangent))/2)
    assert remaining.cols == 3
    transverse = intersection.row_join(ci_extra).row_join(pbw_extra).row_join(remaining)
    full = orbit.row_join(transverse)
    assert full.rank() == 77
    pivot_rows = list(full.T.rref()[1])
    coefficient_map = full.extract(pivot_rows, range(77)).inv()
    pbw_coordinates = coefficient_map*pbw.extract(pivot_rows, range(7))
    assert full*pbw_coordinates == pbw
    pbw_plane = [0, 1, 2, 9, 10, 11, 12]
    assert pbw_coordinates[61:, :][pbw_plane, :].det() == -1
    rotation_coordinates = coefficient_map*old.rotation(transverse).extract(pivot_rows, range(16))
    assert full*rotation_coordinates == old.rotation(transverse)
    quotient_rotation = rotation_coordinates[61:, :]
    assert quotient_rotation == sp.diag(*([1]*10+[-1]*6))

    # Opposite-pair symmetric tangent, including the orbit directions.
    pairs = list(combinations_with_replacement(range(4), 2))
    classes = [(a, b) for a in pairs for b in pairs]
    bisymmetric = sp.Matrix(256, 100, lambda i, j:
        signs[i] if (tuple(sorted((base.WORDS[i][0], base.WORDS[i][2]))),
                     tuple(sorted((base.WORDS[i][1], base.WORDS[i][3])))) == classes[j] else 0)
    restricted = linear*bisymmetric
    assert restricted.rank() == 54
    bisymmetric_tangent = bisymmetric*sp.Matrix.hstack(*restricted.nullspace())
    assert bisymmetric_tangent.cols == 46
    assert orbit.row_join(bisymmetric_tangent).rank() == 76
    bisym_coordinates = coefficient_map*bisymmetric_tangent.extract(pivot_rows, range(46))
    assert full*bisym_coordinates == bisymmetric_tangent
    bisym_transverse = bisym_coordinates[61:, :]
    assert bisym_transverse.rank() == 15 and bisym_transverse[9, :] == sp.zeros(1, 46)

    # The actual family is affine-linear in its seven parameters.  These
    # identities therefore prove cyclicity for the whole family and exact
    # opposite symmetry on its p=1 six-parameter divisor.
    def permute(matrix, positions):
        result = sp.zeros(256, matrix.cols)
        for word in base.WORDS:
            target = tuple(word[i] for i in positions)
            result[base.INDEX[target], :] = matrix[base.INDEX[word], :]
        return result
    entire_family = tensor.row_join(pbw)
    assert permute(entire_family, (1, 2, 3, 0)) == -entire_family
    p_equals_one_family = tensor.row_join(pbw[:, 1:])
    assert permute(p_equals_one_family, (2, 1, 0, 3)) == p_equals_one_family
    assert permute(p_equals_one_family, (0, 3, 2, 1)) == p_equals_one_family

    monomials = list(combinations_with_replacement(range(16), 2))
    blocks = []
    for cut in cuts:
        left_blocks, right_blocks = [], []
        for i in range(16):
            dm = base.flatten(transverse[:, i], cut["left"], cut["right"])
            left_blocks.append(cut["u"]*dm[:, cut["cols"]]*cut["inverse"])
            right_blocks.append(dm[cut["rows"], :]*cut["v"])
        columns = []
        for i, j in monomials:
            quadratic = -left_blocks[i]*right_blocks[j]
            if i != j:
                quadratic -= left_blocks[j]*right_blocks[i]
            columns.append(sp.Matrix(list(quadratic)))
        blocks.append(sp.Matrix.hstack(*columns))
    quadratic = blocks[0].col_join(blocks[1])
    obstruction = cokernel*quadratic
    ci_set, pbw_set = set(range(9)), set(pbw_plane)
    ci_columns = [i for i, (a, b) in enumerate(monomials) if a in ci_set and b in ci_set]
    pbw_columns = [i for i, (a, b) in enumerate(monomials) if a in pbw_set and b in pbw_set]
    assert obstruction[:, ci_columns] == sp.zeros(21, len(ci_columns))
    assert quadratic[:, pbw_columns] == sp.zeros(200, len(pbw_columns))
    reduced, _ = obstruction.rref()
    obstruction_rank = obstruction.rank()
    rows = [old.integral_row(reduced.row(i)) for i in range(obstruction_rank)]
    variables = sp.symbols("z0:16")
    forms = [sp.Add(*(coefficient*variables[a]*variables[b]
                     for coefficient, (a, b) in zip(row, monomials) if coefficient))
             for row in rows]
    ranks = [(sp.hessian(form, variables)/2).rank() for form in forms]
    assert obstruction_rank == 10
    assert forms[:9] == [variables[9]*variables[i] for i in [3, 4, 5, 6, 7, 8, 13, 14, 15]]
    assert ranks == [2]*9+[6]
    bvars, cvars = sp.Matrix(variables[10:13]), sp.Matrix(variables[13:16])
    pairing = sp.Matrix(3, 3, lambda i, j: sp.diff(forms[9], bvars[i], cvars[j]))
    assert pairing.det() == 1
    canonical_b = pairing.T*bvars
    assert sp.expand((canonical_b.T*cvars)[0]-forms[9]) == 0

    result = {
        "status": "PASS", "arithmetic": "exact rational",
        "input": "p=q=1, independent s_i=0, alpha=0, beta=(1,1,1)",
        "family_parameters": labels,
        "linear_rank": 179, "orbit_rank": 61, "transverse_dimension": 16,
        "actual_PBW_differential_rank_mod_orbit": 7,
        "actual_PBW_nonzero_minor": -1,
        "CI_directions_mod_orbit": 9, "PBW_CI_intersection": 3,
        "rotation_eigenspace_dimensions": {"plus": 10, "minus": 6},
        "bisymmetric_constraint_rank": 54,
        "bisymmetric_tangent_mod_orbit_dimension": 15,
        "bisymmetric_transverse_equation": "y=z9=0",
        "whole_seven_parameter_family_cyclic": True,
        "p_equals_one_actual_six_parameter_divisor_is_bisymmetric": True,
        "quadratic_span_rank": obstruction_rank,
        "basis_quadrics": [str(form) for form in forms],
        "factorizations": [str(sp.factor(form)) for form in forms],
        "quadratic_form_ranks": ranks,
        "quadratic_pairing_determinant": 1,
        "canonical_b_change": [str(x) for x in canonical_b],
        "quadratic_ideal": "(y*a1,...,y*a6,y*c1,y*c2,y*c3,bprime1*c1+bprime2*c2+bprime3*c3)",
        "PBW_quadratic_restriction_before_cokernel": "zero",
        "CI_quadratic_restriction_after_cokernel": "zero",
        "coordinate_subspaces": {"CI": list(range(9)), "PBW": pbw_plane,
            "intersection_u": [0, 1, 2], "CI_extra_a": list(range(3, 9)),
            "p_y": [9], "alpha_diagonal_b": [10, 11, 12], "residual_c": [13, 14, 15]},
        "transverse_basis": [{"".join(map(str, base.WORDS[row])): str(transverse[row, col])
            for row in range(256) if transverse[row, col]} for col in range(16)],
        "Schur_pivot_rows_and_columns": [{"left": cut["left"], "right": cut["right"],
            "rows": cut["rows"], "columns": cut["cols"]} for cut in cuts],
        "scope": "Seven actual tensor directions and their quadratic Schur obstructions; full local-ring conclusions require additional mathematical arguments.",
    }
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = compute()
    if args.output:
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
    print(json.dumps({key: value for key, value in result.items()
                     if key not in {"transverse_basis", "Schur_pivot_rows_and_columns"}},
                    ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
