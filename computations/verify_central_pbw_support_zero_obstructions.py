"""Exact quadratic Schur obstruction at the support-zero central PBW base."""

from collections import Counter
from itertools import combinations, combinations_with_replacement

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_support_one_obstructions as support_one


def weight(word):
    return tuple(word.count(i) - 1 for i in range(3))


def weight_parts(vector):
    characters = {weight(word) for word, coefficient in zip(base.WORDS, vector)
                  if coefficient}
    for character in sorted(characters):
        yield character, sp.Matrix([
            coefficient if weight(word) == character else 0
            for word, coefficient in zip(base.WORDS, vector)
        ])


def quadratic_columns(cut, slice_basis, pairs):
    matrices = [base.flatten(vector, cut["left"], cut["right"])
                for vector in slice_basis]
    left = [cut["u"] * matrix[:, cut["cols"]] * cut["inverse"]
            for matrix in matrices]
    right = [matrix[cut["rows"], :] * cut["v"] for matrix in matrices]
    columns = []
    for i, j in pairs:
        coefficient = -left[i] * right[j]
        if i != j:
            coefficient -= left[j] * right[i]
        columns.append(sp.Matrix(list(coefficient)))
    return sp.Matrix.hstack(*columns)


def check_quadratic_ideal(reduced_rows, pairs):
    variables = sp.symbols("v s0:3 h0:3 b1 b2 b0 z0:11")
    v, s0, s1, s2, h0, h1, h2, b1, b2, b0 = variables[:10]
    z0, z1, z2, u, z4, z5, w, z7, z8, z9, z10 = variables[10:]
    blocks = [(s0, h0, b0), (s1, h1, b1), (s2, h2, b2),
              (z4, z5, z9), (z0, z1, z2), (z7, z8, z10)]
    forms = [u - 2*w, u + w, u - w/2, v - u/8 + w/8, v - w/8, v + u/8]
    expected = [form * variable for form, block in zip(forms, blocks)
                for variable in block]
    expected.append(h0*z8 - h1*z5 + h2*z1)
    expected_rows = []
    for expression in expected:
        polynomial = sp.Poly(expression, variables)
        expected_rows.append([
            polynomial.coeff_monomial(variables[i] * variables[j])
            for i, j in pairs
        ])
    assert reduced_rows == sp.Matrix(expected_rows).rref()[0]

    # Enumerate closures of independent subsets of the six linear forms.
    normals = sp.Matrix([[form.coeff(t) for t in (v, u, w)] for form in forms])
    flats = {}
    for rank in range(4):
        for indices in combinations(range(6), rank):
            span = normals[list(indices), :]
            if span.rank() != rank:
                continue
            closure = tuple(i for i in range(6)
                            if span.col_join(normals[i, :]).rank() == rank)
            flats[closure] = rank
    assert {flat for flat, rank in flats.items() if rank == 2} == {
        (0, 1, 2), (0, 3, 4), (1, 4, 5), (2, 3, 5), (0, 5), (1, 3), (2, 4)
    }
    assert Counter(flats.values()) == {0: 1, 1: 6, 2: 7, 3: 1}


def slice_data():
    relations = [{((i + 1) % 3, (i + 2) % 3): 1,
                  ((i + 2) % 3, (i + 1) % 3): 1} for i in range(3)]
    tensor = base.potential(relations)
    cuts = [schur.schur_data(tensor, left, right)
            for left, right in [((0, 1), (2, 3)), ((1, 2), (3, 0))]]
    linear = cuts[0]["linear"].col_join(cuts[1]["linear"])
    orbit = schur.orbit_matrix(tensor)
    tangent = linear.nullspace()
    family, _ = support_one.family_directions()
    family = family.row_join(base.potential([{(3, 3): -1}, {}, {}]))
    assert len(tangent) == 79 and orbit.cols == 58
    assert linear * family == sp.zeros(200, 10)
    assert linear * orbit == sp.zeros(200, 58)
    prefix = orbit.row_join(family)
    assert prefix.rank() == 68

    candidates = sp.Matrix.hstack(*(part for vector in tangent
                                    for _, part in weight_parts(vector)))
    extra, _ = schur.extras(prefix, candidates)
    slice_basis = family.row_join(extra).columnspace()
    assert len(slice_basis) == 21
    weights = []
    for vector in slice_basis:
        ((character, _),) = weight_parts(vector)
        weights.append(character)

    return cuts, linear, slice_basis, weights


def compute():
    cuts, linear, slice_basis, weights = slice_data()
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    pairs = list(combinations_with_replacement(range(21), 2))
    first, second = [quadratic_columns(cut, slice_basis, pairs) for cut in cuts]
    equations = cokernel * first.col_join(second)
    assert all(equations[:, column].is_zero_matrix
               for column, (_, j) in enumerate(pairs) if j < 10)
    monomial_weights = [tuple(a + b for a, b in zip(weights[i], weights[j]))
                        for i, j in pairs]
    multiplicities = Counter()
    reduced_rows = equations.rref()[0]
    for row in reduced_rows.tolist():
        characters = {character for character, entry in zip(monomial_weights, row)
                      if entry}
        assert len(characters) <= 1
        multiplicities.update(characters)
    expected = Counter(dict.fromkeys(weights, 1))
    assert len(expected) == 19 and multiplicities == expected
    check_quadratic_ideal(reduced_rows[:19, :], pairs)
    print("Support-zero slice dimension: 21. Independent quadratic equations: 19.")
    for character, count in sorted(multiplicities.items()):
        print(character, count)


if __name__ == "__main__":
    compute()
