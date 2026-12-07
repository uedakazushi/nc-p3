#!/usr/bin/env python3
"""Exact geometric certificate at beta=(1,0,0), 2026-12-07.

Computes the 19-variable Schur quadratic obstruction, its radical
five-prime decomposition, and the differential of two actual PBW
families.  No generated JSON is required as input.  This is not a
full formal local ring or a coarse quotient calculation.
"""

from itertools import combinations_with_replacement
import argparse
import json
from pathlib import Path

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as old


LETTER_WEIGHTS = ((1, 0), (0, 1), (0, -1), (0, 0))
WORD_WEIGHTS = tuple((sum(LETTER_WEIGHTS[i][0] for i in word)-1,
                      sum(LETTER_WEIGHTS[i][1] for i in word)) for word in base.WORDS)


def rank(matrix):
    return len(matrix.to_DM().to_field().rref()[1])


def reflection(matrix):
    result = sp.zeros(256, matrix.cols)
    letters = (0, 2, 1, 3)
    for word in base.WORDS:
        result[base.INDEX[tuple(letters[i] for i in word)], :] = matrix[base.INDEX[word], :]
    return result


def position_permutation(matrix, positions):
    result = sp.zeros(256, matrix.cols)
    for word in base.WORDS:
        result[base.INDEX[tuple(word[i] for i in positions)], :] = matrix[base.INDEX[word], :]
    return result


def weight(vector):
    weights = {WORD_WEIGHTS[i] for i, value in enumerate(vector) if value}
    assert len(weights) == 1
    return next(iter(weights))


def weight_parts(matrix):
    result = []
    for column in range(matrix.cols):
        groups = {}
        for row, value in enumerate(matrix[:, column]):
            if value:
                groups.setdefault(WORD_WEIGHTS[row], {})[row] = value
        for character, entries in groups.items():
            vector = sp.zeros(256, 1)
            for row, value in entries.items():
                vector[row] = value
            result.append((character, column, vector))
    return sorted(result, key=lambda item: (item[0], item[1]))


def rotation_part(matrix, sign):
    r1 = old.rotation(matrix)
    r2 = old.rotation(r1)
    r3 = old.rotation(r2)
    return (matrix+sign*r1+r2+sign*r3)/4


def family_directions():
    changes = [[{((i+1)%3, (i+2)%3): 1,
                 ((i+2)%3, (i+1)%3): -1} for i in range(3)]]
    labels = ["v"]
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
    for i in (1, 2):
        derivative = [{} for _ in range(3)]
        derivative[i] = {(3, 3): -1}
        changes.append(derivative)
        labels.append(f"beta{i}")
    return sp.Matrix.hstack(*(base.potential(change) for change in changes)), labels


def compute():
    relations = [{((i+1)%3, (i+2)%3): 1,
                  ((i+2)%3, (i+1)%3): 1, (3, 3): -int(i == 0)} for i in range(3)]
    tensor = base.potential(relations)
    assert reflection(tensor) == tensor and weight(tensor) == (0, 0)
    cuts = [old.schur_data(tensor, (0, 1), (2, 3)), old.schur_data(tensor, (1, 2), (3, 0))]
    linear = cuts[0]["linear"].col_join(cuts[1]["linear"])
    assert rank(linear) == 178
    tangent = sp.Matrix.hstack(*linear.nullspace())
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    orbit = old.orbit_matrix(tensor)
    assert tangent.cols == 78 and orbit.cols == 59 and cokernel.shape == (22, 200)
    assert linear*orbit == sp.zeros(200, 59)

    frame_extra, _ = old.extras(orbit, tangent)
    frame = orbit.row_join(frame_extra)
    frame_rows = list(frame.T.rref()[1])
    frame_inverse = frame.extract(frame_rows, range(78)).inv()
    coordinates = lambda matrix: frame_inverse*matrix.extract(frame_rows, range(matrix.cols))

    def H_complement(prefix, candidates, target):
        selected = sp.zeros(256, 0)
        prefix_coordinates = coordinates(prefix)
        current_rank = rank(prefix_coordinates)
        for character, _, vector in weight_parts(candidates):
            if character[1] < 0:
                vector = reflection(vector)
                character = (character[0], -character[1])
            if character[1] == 0:
                blocks = [(vector+sign*reflection(vector))/2 for sign in (1, -1)]
                blocks = [block for block in blocks if any(block)]
            else:
                blocks = [vector.row_join(reflection(vector))]
            for block in blocks:
                block_coordinates = coordinates(block)
                new_rank = rank(prefix_coordinates.row_join(block_coordinates))
                added = new_rank-current_rank
                assert added in (0, block.cols)
                if not added or selected.cols+added > target:
                    continue
                selected = selected.row_join(block)
                prefix_coordinates = prefix_coordinates.row_join(block_coordinates)
                current_rank = new_rank
                if selected.cols == target:
                    return selected
        return selected

    pbw, labels = family_directions()
    assert linear*pbw == sp.zeros(200, 9)
    assert rank(orbit.row_join(pbw)) == 68
    family_weights = [weight(pbw[:, i]) for i in range(9)]
    assert family_weights == [(0, 0), (2, 0), (-1, 3), (-1, -3),
                             (1, 0), (-1, 2), (-1, -2), (-1, 1), (-1, -1)]
    full_family = tensor.row_join(pbw)
    assert position_permutation(full_family, (1, 2, 3, 0)) == -full_family
    family_divisor = tensor.row_join(pbw[:, 1:])
    assert position_permutation(family_divisor, (2, 1, 0, 3)) == family_divisor
    assert position_permutation(family_divisor, (0, 3, 2, 1)) == family_divisor

    signs = [(-1 if word[1] < 3 else 1)*(-1 if word[3] < 3 else 1) for word in base.WORDS]
    multisets = sorted(set(tuple(sorted(word)) for word in base.WORDS))
    symmetric = sp.Matrix(256, 35, lambda i, j:
        signs[i] if tuple(sorted(base.WORDS[i])) == multisets[j] else 0)
    ci = symmetric*sp.Matrix.hstack(*(linear*symmetric).nullspace())
    assert ci.cols == 25 and rank(orbit.row_join(ci)) == 70
    intersection = pbw[:, [1, 2, 3, 7, 8]]
    assert rank(orbit.row_join(intersection)) == 64
    assert rank(orbit.row_join(ci).row_join(intersection)) == 70
    ci_extra = H_complement(orbit.row_join(intersection), ci, 6)
    assert ci_extra.cols == 6
    y, b = pbw[:, 0], pbw[:, 4:7]
    prefix = orbit.row_join(intersection).row_join(ci_extra).row_join(y).row_join(b)
    assert rank(prefix) == 74

    pairs = list(combinations_with_replacement(range(4), 2))
    classes = [(a, b) for a in pairs for b in pairs]
    bisymmetric = sp.Matrix(256, 100, lambda i, j:
        signs[i] if (tuple(sorted((base.WORDS[i][0], base.WORDS[i][2]))),
                     tuple(sorted((base.WORDS[i][1], base.WORDS[i][3])))) == classes[j] else 0)
    restricted = linear*bisymmetric
    bisymmetric_tangent = bisymmetric*sp.Matrix.hstack(*restricted.nullspace())
    bisymmetric_with_orbit_rank = rank(orbit.row_join(bisymmetric_tangent))
    c = H_complement(prefix, rotation_part(bisymmetric_tangent, -1), 3)
    if c.cols < 3:
        c = c.row_join(H_complement(prefix.row_join(c), rotation_part(bisymmetric_tangent, 1), 3-c.cols))
    assert c.cols == 3
    prefix = prefix.row_join(c)
    d = H_complement(prefix, rotation_part(tangent, 1), 1)
    if d.cols < 1:
        d = H_complement(prefix, rotation_part(tangent, -1), 1)
    assert d.cols == 1
    transverse = intersection.row_join(ci_extra).row_join(y).row_join(b).row_join(c).row_join(d)
    assert transverse.cols == 19

    # Average the chart functional also under gamma^-1 rotation gamma.
    # This keeps the chosen representatives strictly H x C4 stable.
    reference_rows = [base.INDEX[(3, 0, 1, 2)], base.INDEX[(3, 0, 2, 1)]]
    def ell(matrix):
        result = sp.zeros(1, matrix.cols)
        rotated = matrix
        for _ in range(4):
            result += (rotated[reference_rows[0], :]+rotated[reference_rows[1], :])/8
            rotated = old.rotation(rotated)
        return result
    assert ell(tensor) == sp.ones(1, 1)
    transverse -= tensor*ell(transverse)
    weights = [weight(transverse[:, i]) for i in range(19)]
    full = orbit.row_join(transverse)
    assert rank(full) == 78 and linear*transverse == sp.zeros(200, 19)
    pivot_rows = list(full.T.rref()[1])
    coefficient_map = full.extract(pivot_rows, range(78)).inv()
    pbw_coordinates = coefficient_map*pbw.extract(pivot_rows, range(9))
    assert full*pbw_coordinates == pbw
    pbw_plane = list(range(5))+[11, 12, 13, 14]
    minor = pbw_coordinates[59:, :][pbw_plane, :].det()
    assert minor != 0

    reflected_coordinates = coefficient_map*reflection(transverse).extract(pivot_rows, range(19))
    involution = reflected_coordinates[59:, :]
    assert transverse*involution == reflection(transverse) and involution**2 == sp.eye(19)
    wa, wz = sp.diag(*(x[0] for x in weights)), sp.diag(*(x[1] for x in weights))
    assert wa*involution == involution*wa and wz*involution == -involution*wz
    rotated_coordinates = coefficient_map*old.rotation(transverse).extract(pivot_rows, range(19))
    rotation = rotated_coordinates[59:, :]
    assert transverse*rotation == old.rotation(transverse) and rotation**4 == sp.eye(19)
    rotation_dimensions = {"plus": len((rotation-sp.eye(19)).nullspace()),
                           "minus": len((rotation+sp.eye(19)).nullspace()),
                           "quadratic_cyclotomic": len((rotation**2+sp.eye(19)).nullspace())}
    assert rotation_dimensions == {"plus": 13, "minus": 6, "quadratic_cyclotomic": 0}
    bisym_coordinates = coefficient_map*bisymmetric_tangent.extract(pivot_rows, range(bisymmetric_tangent.cols))
    assert full*bisym_coordinates == bisymmetric_tangent
    bisym_quotient = bisym_coordinates[59:, :]
    assert rank(restricted) == 54 and bisymmetric_tangent.cols == 46
    assert bisymmetric_with_orbit_rank == 76 and rank(bisym_quotient) == 17
    assert bisym_quotient[[11, 18], :] == sp.zeros(2, bisym_quotient.cols)

    monomials = list(combinations_with_replacement(range(19), 2))
    blocks = []
    for cut in cuts:
        left_blocks, right_blocks = [], []
        for i in range(19):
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
    ci_set, pbw_set = set(range(11)), set(pbw_plane)
    ci_columns = [i for i, (a, b) in enumerate(monomials) if a in ci_set and b in ci_set]
    pbw_columns = [i for i, (a, b) in enumerate(monomials) if a in pbw_set and b in pbw_set]
    assert obstruction[:, ci_columns] == sp.zeros(22, len(ci_columns))
    assert quadratic[:, pbw_columns] == sp.zeros(200, len(pbw_columns))
    reduced, _ = obstruction.rref()
    obstruction_rank = rank(obstruction)
    rows = [old.integral_row(reduced.row(i)) for i in range(obstruction_rank)]
    variables = sp.symbols("z0:19")
    forms = [sp.Add(*(coefficient*variables[a]*variables[b]
                     for coefficient, (a, b) in zip(row, monomials) if coefficient))
             for row in rows]
    form_weights = []
    for row in rows:
        characters = {(weights[a][0]+weights[b][0], weights[a][1]+weights[b][1])
                      for coefficient, (a, b) in zip(row, monomials) if coefficient}
        assert len(characters) == 1
        form_weights.append(next(iter(characters)))

    return {
        "status": "PASS", "arithmetic": "exact rational", "input": "s=0, beta=(1,0,0), alpha=0",
        "linear_rank": 178, "left_cokernel_dimension": 22,
        "affine_tangent_dimension": 78, "affine_orbit_rank": 59, "projective_orbit_dimension": 58,
        "geometric_transverse_dimension": 19,
        "residual_stabilizer": "G_m(a) x (G_m(z) semidirect C_2)",
        "letter_biweights": LETTER_WEIGHTS,
        "tensor_normalization_character": [1, 0],
        "family_parameters": labels, "family_weights": family_weights,
        "actual_PBW_differential_rank_mod_orbit": 9, "actual_PBW_nonzero_minor": str(minor),
        "CI_directions_mod_orbit": 11, "PBW_CI_intersection": 5,
        "transverse_biweights": weights,
        "transverse_reflection_matrix": [[str(x) for x in involution.row(i)] for i in range(19)],
        "transverse_rotation_matrix": [[str(x) for x in rotation.row(i)] for i in range(19)],
        "rotation_eigenspace_dimensions": rotation_dimensions,
        "representatives_strictly_H_and_rotation_stable": True,
        "bisymmetric_constraint_rank": rank(restricted),
        "bisymmetric_affine_tangent_dimension": bisymmetric_tangent.cols,
        "orbit_plus_bisymmetric_rank": bisymmetric_with_orbit_rank,
        "bisymmetric_tangent_mod_orbit_dimension": rank(bisym_quotient),
        "bisymmetric_quotient_annihilator": [[str(x) for x in row] for row in bisym_quotient.T.nullspace()],
        "coordinate_subspaces": {"u_intersection": list(range(5)), "a_CI_extra": list(range(5, 11)),
            "y_v": [11], "b_alpha": [12, 13, 14], "c_bisymmetric_residual": [15, 16, 17],
            "d_extra_outside_bisymmetric_and_PBW": [18]},
        "quadratic_span_rank": obstruction_rank,
        "quadratic_coefficient_matrix_shape": list(obstruction.shape),
        "basis_quadrics": [str(form) for form in forms],
        "factorizations": [str(sp.factor(form)) for form in forms],
        "quadratic_form_ranks": [(sp.hessian(form, variables)/2).rank() for form in forms],
        "quadratic_form_biweights": form_weights,
        "transverse_basis": [{"".join(map(str, base.WORDS[row])): str(transverse[row, col])
            for row in range(256) if transverse[row, col]} for col in range(19)],
        "Schur_pivot_rows_and_columns": [{"left": cut["left"], "right": cut["right"],
            "rows": cut["rows"], "columns": cut["cols"]} for cut in cuts],
        "scope": "A single exact geometric tangent and quadratic obstruction probe; no full formal ring, coarse quotient, or branch-exhaustion claim.",
    }


def leading_analysis(source):
    z = sp.symbols("z0:19")
    forms = [sp.sympify(form, locals=dict(zip(map(str, z), z))) for form in source["basis_quadrics"]]
    y, d = z[11], z[18]
    D = list(z[1:5])+[z[13], z[14]]
    A = [z[5], z[6]]
    C = list(z[7:11])+[z[16], z[17]]
    c0, free = z[15], [z[0], z[12]]
    Q = 2*z[12]*z[15]-z[13]*z[17]+z[14]*z[16]
    assert forms[13] == Q
    expected_forms = [d*x for x in z[1:5]]+[(4*y-d)*x for x in A]
    expected_forms += [(8*y+d)*x for x in z[7:11]]+[y*c0]
    expected_forms += [(8*y+d)*x for x in z[16:18]]+[Q,d*z[13],d*z[14],d*c0]
    assert all(sp.expand(actual-expected) == 0 for actual, expected in zip(forms, expected_forms))
    assert len(forms) == len(expected_forms) == 17
    bilinear = forms[:13]+forms[14:]
    ring_variables = [d, y]+D+A+C+[c0]+free
    gb = sp.groebner(bilinear, *ring_variables, order="lex")
    leading = [polynomial.monoms()[0] for polynomial in gb.polys]
    assert all(max(exponents) <= 1 for exponents in leading)
    expected_gb = [d*x for x in D]+[(d-4*y)*x for x in A]+[(d+8*y)*x for x in C]+[d*c0,y*c0]
    expected_gb += [y*x*a for x in D for a in A]
    expected_gb += [y*x*c for x in D for c in C]
    expected_gb += [y*a*c for a in A for c in C]
    monic = lambda polynomial: sp.Poly(polynomial, *ring_variables, domain=sp.QQ).monic().as_expr()
    assert len(gb.polys) == 76 and {monic(p.as_expr()) for p in gb.polys} == {monic(p) for p in expected_gb}
    primes = {
        "B_16": [y, d, Q],
        "PBW_first_9": [d]+A+C+[c0],
        "PBW_second_9": [d+8*y]+D+A+[c0],
        "extra_5": [d-4*y]+D+C+[c0],
        "extra_4": D+A+C+[c0],
    }
    prime_bases = {name: sp.groebner(generators, *ring_variables, order="lex")
                   for name, generators in primes.items()}
    for name, generators in primes.items():
        prime_gb = prime_bases[name]
        assert all(prime_gb.reduce(form)[1] == 0 for form in forms)
        assert all(any(other.reduce(generator)[1] != 0 for generator in generators)
                   for other_name, other in prime_bases.items() if other_name != name)
    assert all(other.reduce(Q)[1] == 0 for name, other in prime_bases.items() if name != "B_16")
    assert sp.hessian(Q, z).rank() == 6

    # Reconstruct only the already-certified tangent basis and its orbit.
    relations = [{((i+1)%3, (i+2)%3): 1,
                  ((i+2)%3, (i+1)%3): 1, (3, 3): -int(i == 0)} for i in range(3)]
    tensor = base.potential(relations)
    transverse = sp.Matrix(256, 19, lambda row, col:
        sp.Rational(source["transverse_basis"][col].get("".join(map(str, base.WORDS[row])), "0")))
    orbit = old.orbit_matrix(tensor)
    frame = orbit.row_join(transverse)
    assert frame.cols == 78
    frame_rows = list(frame.T.rref()[1])
    inverse = frame.extract(frame_rows, range(78)).inv()
    pi, h = (3, 1, 2, 0), (1, -1, -1, 1)
    def psi(matrix):
        result = sp.zeros(256, matrix.cols)
        for word in base.WORDS:
            target = tuple(pi[i] for i in word)
            result[base.INDEX[target], :] = h[word[1]]*h[word[3]]*matrix[base.INDEX[word], :]
        return result
    second_relations = [{((i+1)%3, (i+2)%3): 1,
                         ((i+2)%3, (i+1)%3): 1} for i in range(3)]
    second_relations[0][(0, 0)] = 1
    assert psi(base.potential(second_relations)) == tensor
    derivatives = [[{((i+1)%3, (i+2)%3): 1} for i in range(3)]]
    for i in (1, 2):
        derivative = [{} for _ in range(3)]
        derivative[i] = {(i, i): 1}
        derivatives.append(derivative)
    for i in range(3):
        derivative = [{} for _ in range(3)]
        derivative[i] = {(3, i): -sp.Rational(1, 2), (i, 3): -sp.Rational(1, 2)}
        derivatives.append(derivative)
    for i in range(3):
        derivative = [{} for _ in range(3)]
        derivative[i] = {(3, 3): -1}
        derivatives.append(derivative)
    second = psi(sp.Matrix.hstack(*(base.potential(derivative) for derivative in derivatives)))
    coefficients = inverse*second.extract(frame_rows, range(9))
    assert frame*coefficients == second
    projected = coefficients[59:, :]
    assert projected.rank() == 9
    linear_constraints = [d+8*y]+D+A+[c0]
    constraint_matrix = sp.Matrix([[sp.diff(form, variable) for variable in z] for form in linear_constraints])
    assert constraint_matrix.rank() == 10 and constraint_matrix*projected == sp.zeros(10, 9)
    minor_rows = list(projected.T.rref()[1])
    minor = projected[minor_rows, :].det()
    assert minor != 0
    assert all(projected.T*sp.hessian(form, z)*projected == sp.zeros(9, 9) for form in forms)
    first_plane = sp.eye(19)[:, list(range(5))+[11,12,13,14]]
    ci_plane = sp.eye(19)[:, :11]
    assert first_plane.row_join(projected).rank() == 16
    assert ci_plane.row_join(projected).rank() == 15

    # Also check the exact H-linear p=1+v,q=1-v version of this second family.
    equivariant_second = second.copy()
    equivariant_second[:, 0] = psi(base.potential(
        [{((i+1)%3, (i+2)%3): 1, ((i+2)%3, (i+1)%3): -1} for i in range(3)]))
    equivariant_coefficients = inverse*equivariant_second.extract(frame_rows, range(9))
    assert frame*equivariant_coefficients == equivariant_second
    equivariant_projection = equivariant_coefficients[59:, :]
    assert equivariant_projection.rank() == 9 and constraint_matrix*equivariant_projection == sp.zeros(10, 9)
    expected_weights = [(0, 0), (0, 3), (0, -3), (1, 0), (1, 2), (1, -2),
                        (2, 0), (2, 1), (2, -1)]
    assert [weight(equivariant_second[:, i]) for i in range(9)] == expected_weights
    family_reflection = sp.eye(9)
    family_reflection[0, 0] = -1
    for i, j in ((1, 2), (4, 5), (7, 8)):
        family_reflection[i, i] = family_reflection[j, j] = 0
        family_reflection[i, j] = family_reflection[j, i] = 1
    assert reflection(equivariant_second) == equivariant_second*family_reflection
    assert position_permutation(equivariant_second[:, 1:], (2,1,0,3)) == equivariant_second[:, 1:]
    assert position_permutation(equivariant_second[:, 1:], (0,3,2,1)) == equivariant_second[:, 1:]
    equivariant_minor = equivariant_projection[minor_rows, :].det()
    result = {
        "status": "PASS", "arithmetic": "exact rational",
        "bilinear_Groebner_basis_size": len(gb.polys),
        "bilinear_initial_ideal_squarefree": True,
        "quadratic_prime_decomposition": {name: [str(form) for form in generators]
                                           for name, generators in primes.items()},
        "prime_dimensions": [16, 9, 9, 5, 4],
        "decomposition_proof": "Squarefree initial ideal proves the bilinear ideal radical; cases in (y,d) give its five linear components. Q belongs to the four non-origin primes, so the modular law replaces (y,d) by (y,d,Q).",
        "second_PBW_family_projected_rank": 9,
        "second_PBW_tangent_ideal": [str(form) for form in linear_constraints],
        "second_PBW_nonzero_minor": str(minor),
        "second_PBW_minor_rows": minor_rows,
        "second_PBW_projection": [[str(x) for x in projected.row(i)] for i in range(19)],
        "H_linear_second_PBW_nonzero_minor": str(equivariant_minor),
        "H_linear_second_PBW_family_weights": expected_weights,
        "two_actual_PBW_tangent_intersection_dimension": 2,
        "second_PBW_CI_tangent_intersection_dimension": 5,
        "second_family_v_zero_bisymmetric_identity": True,
        "known_actual_family_tangent_components": ["PBW_first_9", "PBW_second_9"],
        "unresolved_quadratic_components": ["extra_5", "extra_4"],
        "scope": "Exact quadratic-ideal decomposition and second actual PBW-family differential. The extra 5/4-dimensional quadratic components have not been integrated or excluded.",
    }
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = compute()
    result["leading_analysis"] = leading_analysis(result)
    if args.output:
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
    omitted = {"transverse_basis", "Schur_pivot_rows_and_columns", "transverse_reflection_matrix", "transverse_rotation_matrix"}
    summary = {key: value for key, value in result.items() if key not in omitted}
    summary["leading_analysis"] = {key: value for key, value in result["leading_analysis"].items()
                                   if key != "second_PBW_projection"}
    print(json.dumps(summary, ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
