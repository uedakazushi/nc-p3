#!/usr/bin/env python3
"""Exact quadratic Schur obstructions at the sharp central PBW example.

Run from the repository root:
    python computations/verify_central_pbw_obstructions.py
    python computations/verify_central_pbw_obstructions.py --output /tmp/pbw-certificate.json

The default output is summary JSON on stdout.  --output stores the full
rational transverse basis certificate.  No files are written by default.
This checks the quadratic obstruction map, its radical ideal decomposition,
and the PBW immersion differential.  The manuscript supplies the separate
formal-slice/dimension argument identifying the entire initial ideal; this
script does not identify the full completed local ring with a quadratic ring.
"""

from itertools import combinations_with_replacement, product
import argparse
import json
from pathlib import Path

import sympy as sp

import verify_central_pbw_rank_six_tangent as base


def extras(prefix, candidates):
    count = prefix.cols
    pivots = prefix.row_join(candidates).rref()[1]
    selected = [i - count for i in pivots if i >= count]
    return candidates[:, selected], selected


def schur_data(w, left, right):
    matrix = base.flatten(w, left, right)
    cols = list(matrix.rref()[1])
    rows = list(matrix[:, cols].T.rref()[1])
    assert len(cols) == len(rows) == 6
    other_rows = [i for i in range(16) if i not in rows]
    other_cols = [i for i in range(16) if i not in cols]
    a = matrix.extract(rows, cols)
    inverse = a.inv()
    b = matrix.extract(rows, other_cols)
    c = matrix.extract(other_rows, cols)
    assert matrix.extract(other_rows, other_cols) == c * inverse * b
    u, v = sp.zeros(10, 16), sp.zeros(16, 10)
    for i, row in enumerate(other_rows):
        u[i, row] = 1
        for j, pivot in enumerate(rows):
            u[i, pivot] = -(c * inverse)[i, j]
    for j, col in enumerate(other_cols):
        v[col, j] = 1
        for i, pivot in enumerate(cols):
            v[pivot, j] = -(inverse * b)[i, j]
    assert u * matrix == sp.zeros(10, 16) and matrix * v == sp.zeros(16, 10)
    equations = sp.Matrix([
        [u[i, 4 * word[left[0]] + word[left[1]]]
         * v[4 * word[right[0]] + word[right[1]], j] for word in base.WORDS]
        for i, j in product(range(10), repeat=2)])
    assert equations.rank() == 100
    return {"left": left, "right": right, "rows": rows, "cols": cols,
            "inverse": inverse, "u": u, "v": v, "linear": equations}


def orbit_matrix(w):
    orbit = sp.zeros(256, 64)
    for factor, a, b in product(range(4), repeat=3):
        for word, value in zip(base.WORDS, w):
            if word[factor] == b:
                target = list(word)
                target[factor] = a
                orbit[base.INDEX[tuple(target)], 16 * factor + 4 * a + b] += value
    return orbit[:, list(orbit.rref()[1])]


def pbw_directions():
    derivatives = [[{((i + 1) % 3, (i + 2) % 3): 1} for i in range(3)],
                   [{(i, i): 1} for i in range(3)]]
    labels = ["p", "s"]
    for a, b in ((0, 1), (0, 2), (1, 2)):
        dp = [{} for _ in range(3)]
        dp[a] = {(3, b): -sp.Rational(1, 2), (b, 3): -sp.Rational(1, 2)}
        dp[b] = {(3, a): -sp.Rational(1, 2), (a, 3): -sp.Rational(1, 2)}
        derivatives.append(dp)
        labels.append(f"alpha{a}{b}")
    for i in range(3):
        dp = [{} for _ in range(3)]
        dp[i] = {(3, 3): -1}
        derivatives.append(dp)
        labels.append(f"beta{i}")
    return sp.Matrix.hstack(*(base.potential(dp) for dp in derivatives)), labels


def rotation(matrix):
    """gamma^-1 (one-position rotation) gamma, gamma=I tensor f tensor I tensor f."""
    result = sp.zeros(256, matrix.cols)
    signs = lambda word: (-1 if word[1] < 3 else 1) * (-1 if word[3] < 3 else 1)
    for word in base.WORDS:
        target = word[1:] + word[:1]
        result[base.INDEX[target], :] = signs(word) * signs(target) * matrix[base.INDEX[word], :]
    return result


def integral_row(row):
    values = list(row)
    denominator = sp.ilcm(*(sp.denom(x) for x in values))
    values = [int(denominator * x) for x in values]
    divisor = sp.igcd(*values)
    if divisor:
        values = [x // divisor for x in values]
        if next(x for x in values if x) < 0:
            values = [-x for x in values]
    return values


def build_transverse_data():
    w = base.potential(base.P)
    cuts = [schur_data(w, (0, 1), (2, 3)), schur_data(w, (1, 2), (3, 0))]
    linear = cuts[0]["linear"].col_join(cuts[1]["linear"])
    assert linear.rank() == 179
    third = schur_data(w, (0, 2), (1, 3))["linear"]
    tangent = sp.Matrix.hstack(*linear.nullspace())
    orbit = orbit_matrix(w)
    assert tangent.cols == 77 and orbit.cols == 61
    assert linear * orbit == sp.zeros(200, 61)
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    assert cokernel.shape == (21, 200)

    pbw, pbw_labels = pbw_directions()
    pbw_quotient, pbw_selected = extras(orbit, pbw)
    assert pbw_quotient.cols == 7
    intersection = pbw_quotient * sp.Matrix.hstack(*(third * pbw_quotient).nullspace())
    assert intersection.cols == 3

    multisets = sorted(set(tuple(sorted(word)) for word in base.WORDS))
    signs = [(-1 if word[1] < 3 else 1) * (-1 if word[3] < 3 else 1) for word in base.WORDS]
    sym = sp.Matrix(256, 35,
        lambda i, j: signs[i] if tuple(sorted(base.WORDS[i])) == multisets[j] else 0)
    ci = sym * sp.Matrix.hstack(*(linear * sym).nullspace())
    ci_extra, _ = extras(orbit.row_join(intersection), ci)
    assert ci_extra.cols == 6
    prefix = orbit.row_join(intersection).row_join(ci_extra)
    pbw_extra, pbw_extra_selected = extras(prefix, pbw_quotient)
    assert pbw_extra.cols == 4
    prefix = prefix.row_join(pbw_extra)
    odd_tangent = (tangent - rotation(tangent)) / 2
    remaining, _ = extras(prefix, odd_tangent)
    remaining_choice = "rotation-minus projection"
    if remaining.cols != 3:
        remaining, _ = extras(prefix, tangent)
        remaining_choice = "unprojected tangent"
    assert remaining.cols == 3
    transverse = intersection.row_join(ci_extra).row_join(pbw_extra).row_join(remaining)
    full_basis = orbit.row_join(transverse)
    assert transverse.cols == 16 and full_basis.rank() == 77
    assert linear * transverse == sp.zeros(200, 16)
    pivot_rows = list(full_basis.T.rref()[1])
    coefficient_map = full_basis.extract(pivot_rows, range(77)).inv()
    # beta_0=1 gives an actual seven-parameter PBW subfamily near the input.
    # Equivalently, normalize beta_0 by its formal square root with value 1.
    normalized_pbw = pbw[:, [0, 1, 2, 3, 4, 6, 7]]
    normalized_pbw_coefficients = coefficient_map * normalized_pbw.extract(pivot_rows, range(7))
    assert full_basis * normalized_pbw_coefficients == normalized_pbw
    normalized_pbw_transverse = normalized_pbw_coefficients[61:, :]
    pbw_plane = [0, 1, 2, 9, 10, 11, 12]
    assert normalized_pbw_transverse.rank() == 7
    assert normalized_pbw_transverse[[i for i in range(16) if i not in pbw_plane], :] == sp.zeros(9, 7)
    normalized_pbw_minor = normalized_pbw_transverse[pbw_plane, :].det()
    assert normalized_pbw_minor != 0
    rotated_coefficients = coefficient_map * rotation(transverse).extract(pivot_rows, range(16))
    assert full_basis * rotated_coefficients == rotation(transverse)
    rotation_on_quotient = rotated_coefficients[61:, :]
    assert rotation_on_quotient ** 4 == sp.eye(16)
    assert rotation_on_quotient == sp.diag(*([1] * 10 + [-1] * 6))
    return {
        "w": w, "cuts": cuts, "linear": linear, "orbit": orbit,
        "cokernel": cokernel, "transverse": transverse,
        "full_basis": full_basis, "pivot_rows": pivot_rows,
        "coefficient_map": coefficient_map,
        "normalized_pbw_minor": normalized_pbw_minor,
        "rotation": rotation_on_quotient,
        "PBW_outside_CI_coordinate_sources": [pbw_labels[pbw_selected[i]] for i in pbw_extra_selected],
        "remaining_basis_choice": remaining_choice,
    }


def compute_obstructions():
    data = build_transverse_data()
    cuts = data["cuts"]
    cokernel = data["cokernel"]
    transverse = data["transverse"]
    normalized_pbw_minor = data["normalized_pbw_minor"]
    rotation_on_quotient = data["rotation"]
    remaining_choice = data["remaining_basis_choice"]
    rotation_variable = sp.Symbol("T")
    monomials = list(combinations_with_replacement(range(16), 2))
    blocks = []
    for cut in cuts:
        left_blocks, right_blocks = [], []
        for i in range(16):
            dm = base.flatten(transverse[:, i], cut["left"], cut["right"])
            left_blocks.append(cut["u"] * dm[:, cut["cols"]] * cut["inverse"])
            right_blocks.append(dm[cut["rows"], :] * cut["v"])
        columns = []
        for i, j in monomials:
            quadratic = -left_blocks[i] * right_blocks[j]
            if i != j:
                quadratic -= left_blocks[j] * right_blocks[i]
            columns.append(sp.Matrix(list(quadratic)))
        blocks.append(sp.Matrix.hstack(*columns))
    quadratic = blocks[0].col_join(blocks[1])
    obstruction = cokernel * quadratic
    obstruction_rank = obstruction.rank()
    ci_indices = set(range(9))
    pbw_indices = {0, 1, 2, 9, 10, 11, 12}
    ci_columns = [k for k, (i, j) in enumerate(monomials) if i in ci_indices and j in ci_indices]
    pbw_columns = [k for k, (i, j) in enumerate(monomials) if i in pbw_indices and j in pbw_indices]
    assert obstruction[:, ci_columns] == sp.zeros(21, len(ci_columns))
    assert obstruction[:, pbw_columns] == sp.zeros(21, len(pbw_columns))
    assert quadratic[:, pbw_columns] == sp.zeros(200, len(pbw_columns))

    variables = sp.symbols("z0:16")
    reduced, _ = obstruction.rref()
    independent_rows = [integral_row(reduced.row(i)) for i in range(obstruction_rank)]
    forms = [sp.Add(*(coefficient * variables[i] * variables[j]
                     for coefficient, (i, j) in zip(row, monomials) if coefficient))
             for row in independent_rows]
    factorized = [sp.factor(form) for form in forms]
    ranks = [(sp.hessian(form, variables) / 2).rank() for form in forms]
    expected_products = [variables[9] * variables[i] for i in [3, 4, 5, 6, 7, 8, 13, 14, 15]]
    assert obstruction_rank == 10 and forms[:9] == expected_products and ranks == [2] * 9 + [6]
    bvars = sp.Matrix(variables[10:13])
    cvars = sp.Matrix(variables[13:16])
    pairing = sp.Matrix(3, 3, lambda i, j: sp.diff(forms[9], bvars[i], cvars[j]))
    assert pairing.det() == -36
    shifted_b = bvars + sp.Matrix([0, 0, -cvars[2] / 2])
    canonical_b = pairing.T * shifted_b
    assert sp.expand((canonical_b.T * cvars)[0] - forms[9]) == 0
    # Verify the ideal intersection by exact elimination.  Primality follows
    # algebraically: one factor is a coordinate ideal; the other contains y
    # and a rank-six (hence irreducible) quadratic form.
    aux = sp.Symbol("intersection_aux")
    y = variables[9]
    avars = list(variables[3:9])
    active_ring_vars = [y] + avars + list(bvars) + list(cvars)
    elimination = sp.groebner([aux * y, aux * forms[9]]
        + [(1 - aux) * x for x in avars + list(cvars)], aux, *active_ring_vars, order="lex")
    intersection_generators = [g.as_expr() for g in elimination.polys if not g.as_expr().has(aux)]
    obstruction_gb = sp.groebner(forms, *active_ring_vars, order="grevlex")
    intersection_gb = sp.groebner(intersection_generators, *active_ring_vars, order="grevlex")
    assert all(obstruction_gb.reduce(g)[1] == 0 for g in intersection_generators)
    assert all(intersection_gb.reduce(g)[1] == 0 for g in forms)
    active = sorted({str(x) for form in forms for x in form.free_symbols})
    common_factor = forms[0]
    for form in forms[1:]:
        common_factor = sp.gcd(common_factor, form)
    rotation_eigenspaces = {
        "plus": len((rotation_on_quotient - sp.eye(16)).nullspace()),
        "minus": len((rotation_on_quotient + sp.eye(16)).nullspace()),
        "quadratic_cyclotomic": len((rotation_on_quotient ** 2 + sp.eye(16)).nullspace()),
    }
    result = {
        "status": "PASS",
        "scope": "Quadratic Schur obstruction map only; no conclusion about the full local ring, all integrability, or an AS component.",
        "arithmetic": "exact rational",
        "linear_rank": 179,
        "linear_cokernel_dimension": 21,
        "transverse_dimension": 16,
        "quadratic_coefficient_matrix_shape": list(obstruction.shape),
        "quadratic_span_rank": obstruction_rank,
        "basis_quadrics": [str(form) for form in forms],
        "basis_factorizations": [str(form) for form in factorized],
        "basis_quadratic_form_ranks": ranks,
        "gcd_of_basis_quadrics": str(sp.factor(common_factor)),
        "active_variables": active,
        "restriction_to_PBW_7": "zero (already before cokernel projection)",
        "restriction_to_Clifford_9": "zero after cokernel projection",
        "normalized_PBW_family": {
            "normalization": "beta_0=1; parameters p,s,alpha01,alpha02,alpha12,beta1,beta2",
            "transverse_differential_rank": 7,
            "nonzero_seven_by_seven_minor": str(normalized_pbw_minor),
            "tangent_plane_coordinates": sorted(pbw_indices),
            "tangent_ideal": "(z3,z4,z5,z6,z7,z8,z13,z14,z15)",
        },
        "quadratic_ideal": {
            "notation": "u=z0..2, a=z3..8, y=z9, b=z10..12, c=z13..15",
            "pairing_matrix": [[str(x) for x in pairing.row(i)] for i in range(3)],
            "pairing_determinant": -36,
            "canonical_b_change": [str(x) for x in canonical_b],
            "canonical_generators": "y*a_i (i=1..6), y*c_j (j=1..3), sum_j b'_j*c_j",
            "radical_decomposition": "(y,Q) intersection (a1,...,a6,c1,c2,c3)",
            "intersection_verified_by_Groebner_elimination": True,
            "prime_component_dimensions": [14, 7],
            "intersection_dimension": 6,
            "Hilbert_series": "(1+t)/(1-t)^14 + t/(1-t)^7",
            "scope": "This proves the decomposition of the quadratic ideal; identifying a full initial ideal requires the separate dimension and PBW immersion argument.",
        },
        "rotation_eigenspace_dimensions": rotation_eigenspaces,
        "rotation_characteristic_polynomial": str(sp.factor(rotation_on_quotient.charpoly(rotation_variable).as_expr())),
        "rotation_matrix": [[str(x) for x in rotation_on_quotient.row(i)] for i in range(16)],
        "coordinate_subspaces": {"CI": list(range(9)), "PBW": sorted(pbw_indices),
                                  "intersection": [0, 1, 2],
                                  "PBW_outside_CI": list(range(9, 13)),
                                  "remaining": list(range(13, 16))},
        "PBW_outside_CI_coordinate_sources": data["PBW_outside_CI_coordinate_sources"],
        "remaining_basis_choice": remaining_choice,
        "transverse_basis": [{"".join(map(str, base.WORDS[row])): str(transverse[row, col])
                               for row in range(256) if transverse[row, col]}
                              for col in range(16)],
        "Schur_pivot_rows_and_columns": [{"left": cut["left"], "right": cut["right"],
                                           "rows": cut["rows"], "columns": cut["cols"]} for cut in cuts],
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write the full rational basis certificate")
    args = parser.parse_args()
    result = compute_obstructions()
    if args.output:
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    omitted = {"transverse_basis", "rotation_matrix", "Schur_pivot_rows_and_columns"}
    summary = {key: value for key, value in result.items() if key not in omitted}
    print(json.dumps(summary, ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
