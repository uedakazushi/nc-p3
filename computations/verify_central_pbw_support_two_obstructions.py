#!/usr/bin/env python3
"""Exact Schur and stabilizer certificate at the support-two central PBW boundary.

Input p=q=1, s_i=0, alpha=0, beta=(1,1,0).  An actual eight-parameter
tensor family has coordinates p-1,s_0,s_1,s_2,h_0,h_1,h_2,beta_2.
The residual projective stabilizer is G_m x C_2.  The computation keeps
its torus weights and finite involution on a geometric transverse space;
it does not identify this space with a coarse or a based moduli functor.
"""

from itertools import combinations_with_replacement
import argparse
import json
from pathlib import Path

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as old


LETTER_WEIGHTS = (1, 1, -1, 0)
WORD_WEIGHTS = tuple(sum(LETTER_WEIGHTS[i] for i in word)-1 for word in base.WORDS)


def swap(matrix):
    result = sp.zeros(256, matrix.cols)
    letters = (1, 0, 2, 3)
    for word in base.WORDS:
        target = tuple(letters[i] for i in word)
        result[base.INDEX[target], :] = matrix[base.INDEX[word], :]
    return result


def permute_positions(matrix, positions):
    result = sp.zeros(256, matrix.cols)
    for word in base.WORDS:
        target = tuple(word[i] for i in positions)
        result[base.INDEX[target], :] = matrix[base.INDEX[word], :]
    return result


def weight(vector):
    weights = {WORD_WEIGHTS[i] for i, value in enumerate(vector) if value}
    assert len(weights) == 1
    return next(iter(weights))


def eigen_candidates(matrix):
    candidates = []
    for i in range(matrix.cols):
        vector = matrix[:, i]
        if not any(vector):
            continue
        for sign in (1, -1):
            projected = (vector+sign*swap(vector))/2
            if any(projected):
                candidates.append((weight(projected), sign, i, projected))
    candidates.sort(key=lambda item: item[:3])
    return sp.Matrix.hstack(*(item[3] for item in candidates))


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
        labels.append(f"h{i}")
    changes.append([{}, {}, {(3, 3): -1}])
    labels.append("beta2")
    return sp.Matrix.hstack(*(base.potential(change) for change in changes)), labels


def compute():
    relations = [{((i+1)%3, (i+2)%3): 1,
                  ((i+2)%3, (i+1)%3): 1, (3, 3): -int(i < 2)} for i in range(3)]
    tensor = base.potential(relations)
    assert swap(tensor) == tensor and weight(tensor) == 0
    cuts = [old.schur_data(tensor, (0, 1), (2, 3)), old.schur_data(tensor, (1, 2), (3, 0))]
    linear = cuts[0]["linear"].col_join(cuts[1]["linear"])
    assert linear.rank() == 179
    tangent = sp.Matrix.hstack(*linear.nullspace())
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    orbit = old.orbit_matrix(tensor)
    assert tangent.cols == 77 and orbit.cols == 60 and cokernel.shape == (21, 200)
    assert linear*orbit == sp.zeros(200, 60)

    pbw, labels = family_directions()
    assert linear*pbw == sp.zeros(200, 8)
    assert orbit.row_join(pbw).rank() == 68
    family_weights = [weight(pbw[:, i]) for i in range(8)]
    assert family_weights == [0, 2, 2, -4, 1, 1, -3, -2]

    signs = [(-1 if word[1] < 3 else 1)*(-1 if word[3] < 3 else 1) for word in base.WORDS]
    multisets = sorted(set(tuple(sorted(word)) for word in base.WORDS))
    symmetric = sp.Matrix(256, 35, lambda i, j:
        signs[i] if tuple(sorted(base.WORDS[i])) == multisets[j] else 0)
    ci = symmetric*sp.Matrix.hstack(*(linear*symmetric).nullspace())
    assert ci.cols == 25 and orbit.row_join(ci).rank() == 70
    intersection = pbw[:, [1, 2, 3, 7]]
    assert orbit.row_join(intersection).rank() == 64
    assert orbit.row_join(ci).row_join(intersection).rank() == 70
    ci_extra, _ = old.extras(orbit.row_join(intersection), eigen_candidates(ci))
    assert ci_extra.cols == 6

    # Use a genuinely C2-odd representative for the p direction.
    y = (pbw[:, 0]-swap(pbw[:, 0]))/2
    assert orbit.row_join(pbw[:, 0]-y).rank() == 60
    b = pbw[:, 4:7]
    prefix = orbit.row_join(intersection).row_join(ci_extra).row_join(y).row_join(b)
    assert prefix.rank() == 74
    odd = (tangent-old.rotation(tangent))/2
    residual, _ = old.extras(prefix, eigen_candidates(odd))
    assert residual.cols == 3
    transverse = intersection.row_join(ci_extra).row_join(y).row_join(b).row_join(residual)
    assert transverse.cols == 17

    # An H-stable projective chart: ell=(coefficient tx0x1x2+tx1x0x2)/2=1.
    reference_rows = [base.INDEX[(3, 0, 1, 2)], base.INDEX[(3, 1, 0, 2)]]
    ell = lambda vector: (vector[reference_rows[0]]+vector[reference_rows[1]])/2
    assert ell(tensor) == 1
    for i in range(17):
        transverse[:, i] -= ell(transverse[:, i])*tensor
    weights = [weight(transverse[:, i]) for i in range(17)]
    full = orbit.row_join(transverse)
    assert full.rank() == 77
    pivot_rows = list(full.T.rref()[1])
    coefficient_map = full.extract(pivot_rows, range(77)).inv()
    pbw_coordinates = coefficient_map*pbw.extract(pivot_rows, range(8))
    assert full*pbw_coordinates == pbw
    pbw_plane = [0, 1, 2, 3, 10, 11, 12, 13]
    minor = pbw_coordinates[60:, :][pbw_plane, :].det()
    assert minor == -1

    # An affine-linear, exactly H-stable actual family uses p=1+v,q=1-v.
    # Its v derivative is twice the selected C2-odd y vector.
    equivariant_family = pbw.copy()
    equivariant_family[:, 0] = 2*y
    equivariant_coordinates = coefficient_map*equivariant_family.extract(pivot_rows, range(8))
    assert full*equivariant_coordinates == equivariant_family
    assert equivariant_coordinates[:60, :] == sp.zeros(60, 8)
    equivariant_minor = equivariant_coordinates[60:, :][pbw_plane, :].det()
    assert equivariant_minor == -2
    family_swap = sp.eye(8)
    family_swap[0, 0] = -1
    for i, j in ((1, 2), (4, 5)):
        family_swap[i, i] = family_swap[j, j] = 0
        family_swap[i, j] = family_swap[j, i] = 1
    assert swap(equivariant_family) == equivariant_family*family_swap
    assert [weight(equivariant_family[:, i]) for i in range(8)] == family_weights
    family_with_base = tensor.row_join(equivariant_family)
    assert permute_positions(family_with_base, (1, 2, 3, 0)) == -family_with_base
    divisor = tensor.row_join(equivariant_family[:, 1:])
    assert permute_positions(divisor, (2, 1, 0, 3)) == divisor
    assert permute_positions(divisor, (0, 3, 2, 1)) == divisor

    involution_coordinates = coefficient_map*swap(transverse).extract(pivot_rows, range(17))
    assert full*involution_coordinates == swap(transverse)
    involution = involution_coordinates[60:, :]
    assert transverse*involution == swap(transverse) and involution**2 == sp.eye(17)
    assert sp.diag(*weights)*involution == involution*sp.diag(*weights)
    rotated_coordinates = coefficient_map*old.rotation(transverse).extract(pivot_rows, range(17))
    assert full*rotated_coordinates == old.rotation(transverse)
    rotation = rotated_coordinates[60:, :]
    assert rotation == sp.diag(*([1]*11+[-1]*6))

    pairs = list(combinations_with_replacement(range(4), 2))
    classes = [(a, b) for a in pairs for b in pairs]
    bisymmetric = sp.Matrix(256, 100, lambda i, j:
        signs[i] if (tuple(sorted((base.WORDS[i][0], base.WORDS[i][2]))),
                     tuple(sorted((base.WORDS[i][1], base.WORDS[i][3])))) == classes[j] else 0)
    restricted = linear*bisymmetric
    bisymmetric_tangent = bisymmetric*sp.Matrix.hstack(*restricted.nullspace())
    bisym_coordinates = coefficient_map*bisymmetric_tangent.extract(pivot_rows, range(bisymmetric_tangent.cols))
    assert full*bisym_coordinates == bisymmetric_tangent
    bisym_quotient = bisym_coordinates[60:, :]
    assert restricted.rank() == 54 and bisymmetric_tangent.cols == 46
    assert bisym_quotient.rank() == 16 and bisym_quotient[10, :] == sp.zeros(1, 46)

    monomials = list(combinations_with_replacement(range(17), 2))
    blocks = []
    for cut in cuts:
        left_blocks, right_blocks = [], []
        for i in range(17):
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
    ci_set, pbw_set = set(range(10)), set(pbw_plane)
    ci_columns = [i for i, (a, b) in enumerate(monomials) if a in ci_set and b in ci_set]
    pbw_columns = [i for i, (a, b) in enumerate(monomials) if a in pbw_set and b in pbw_set]
    assert obstruction[:, ci_columns] == sp.zeros(21, len(ci_columns))
    assert obstruction[:, pbw_columns] == sp.zeros(21, len(pbw_columns))
    assert quadratic[:, pbw_columns] == sp.zeros(200, len(pbw_columns))
    reduced, _ = obstruction.rref()
    obstruction_rank = obstruction.rank()
    rows = [old.integral_row(reduced.row(i)) for i in range(obstruction_rank)]
    variables = sp.symbols("z0:17")
    forms = [sp.Add(*(coefficient*variables[a]*variables[b]
                     for coefficient, (a, b) in zip(row, monomials) if coefficient))
             for row in rows]
    form_weights = []
    for row in rows:
        support_weights = {weights[a]+weights[b] for coefficient, (a, b) in zip(row, monomials) if coefficient}
        assert len(support_weights) == 1
        form_weights.append(next(iter(support_weights)))
    assert obstruction_rank == 10
    assert forms[:9] == [variables[10]*variables[i] for i in [4, 5, 6, 7, 8, 9, 14, 15, 16]]
    quadratic_ranks = [(sp.hessian(form, variables)/2).rank() for form in forms]
    assert quadratic_ranks == [2]*9+[6]
    bvars, cvars = sp.Matrix(variables[11:14]), sp.Matrix(variables[14:17])
    pairing = sp.Matrix(3, 3, lambda i, j: sp.diff(forms[9], bvars[i], cvars[j]))
    assert pairing == sp.Matrix([[1, -2, 0], [1, 2, 0], [0, 0, -2]])
    canonical_b = pairing.T*bvars
    assert pairing.det() == -8 and sp.expand((canonical_b.T*cvars)[0]-forms[9]) == 0
    swapped_variables = involution*sp.Matrix(variables)
    swapped_Q = forms[9].subs(dict(zip(variables, swapped_variables)), simultaneous=True)
    assert sp.expand(swapped_Q+forms[9]) == 0 and form_weights[9] == 0
    expected_weights = [2, 2, -4, -2, -3, -3, 1, 1, 3, 3, 0, 1, 1, -3, -1, -1, 3]
    assert weights == expected_weights

    return {
        "status": "PASS", "arithmetic": "exact rational",
        "input": "p=q=1, independent s_i=0, alpha=0, beta=(1,1,0)",
        "linear_rank": 179, "affine_tangent_dimension": 77,
        "affine_orbit_rank": 60, "projective_orbit_dimension": 59,
        "geometric_transverse_dimension": 17,
        "residual_stabilizer": "G_m x C_2",
        "torus_on_generators": [1, 1, -1, 0],
        "torus_on_tensor_variations": "weight(word)-1, since g(lambda)^4*w=lambda*w",
        "family_parameters": labels, "family_parameter_weights": family_weights,
        "actual_PBW_differential_rank_mod_orbit": 8, "actual_PBW_nonzero_minor": str(minor),
        "H_equivariant_affine_family": "p=1+v,q=1-v,beta0=beta1=1; parameters v,s0,s1,s2,h0,h1,h2,beta2",
        "H_equivariant_family_nonzero_minor": str(equivariant_minor),
        "H_equivariant_family_cyclic_and_v0_divisor_bisymmetric": True,
        "CI_directions_mod_orbit": 10, "PBW_CI_intersection": 4,
        "coordinate_subspaces": {"u_intersection": [0, 1, 2, 3],
            "a_CI_extra": list(range(4, 10)), "y_p": [10], "b_alpha": [11, 12, 13], "c_residual": [14, 15, 16]},
        "transverse_torus_weights": weights,
        "transverse_involution_matrix": [[str(x) for x in involution.row(i)] for i in range(17)],
        "rotation_eigenspace_dimensions": {"plus": 11, "minus": 6},
        "bisymmetric_constraint_rank": restricted.rank(),
        "bisymmetric_tangent_dimension": bisymmetric_tangent.cols,
        "bisymmetric_tangent_mod_orbit_dimension": bisym_quotient.rank(),
        "bisymmetric_quotient_annihilator": [[str(x) for x in row] for row in bisym_quotient.T.nullspace()],
        "quadratic_span_rank": obstruction_rank,
        "basis_quadrics": [str(form) for form in forms],
        "factorizations": [str(sp.factor(form)) for form in forms],
        "quadratic_form_ranks": quadratic_ranks,
        "quadratic_form_weights": form_weights,
        "quadratic_pairing_determinant": -8,
        "canonical_b_change": [str(x) for x in canonical_b],
        "canonical_Q_character": {"torus_weight": 0, "involution_sign": -1},
        "canonical_quadratic_ideal": "(y*a_i,y*c_j,sum_j bprime_j*c_j), with four free u variables",
        "PBW_quadratic_restriction_before_cokernel": "zero",
        "transverse_basis": [{"".join(map(str, base.WORDS[row])): str(transverse[row, col])
            for row in range(256) if transverse[row, col]} for col in range(17)],
        "Schur_pivot_rows_and_columns": [{"left": cut["left"], "right": cut["right"],
            "rows": cut["rows"], "columns": cut["cols"]} for cut in cuts],
        "scope": "An H-equivariant geometric transverse tangent and its quadratic obstruction ideal. No claim of a coarse quotient, a represented based deformation functor, or a full formal local ring.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = compute()
    if args.output:
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
    print(json.dumps({key: value for key, value in result.items()
                     if key not in {"transverse_basis", "Schur_pivot_rows_and_columns", "transverse_involution_matrix"}},
                    ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
