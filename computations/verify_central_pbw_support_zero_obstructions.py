"""Exact quadratic Schur obstruction at the support-zero central PBW base."""

from collections import Counter
from itertools import combinations_with_replacement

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


def compute():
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

    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    pairs = list(combinations_with_replacement(range(21), 2))
    first, second = [quadratic_columns(cut, slice_basis, pairs) for cut in cuts]
    equations = cokernel * first.col_join(second)
    assert all(equations[:, column].is_zero_matrix
               for column, (_, j) in enumerate(pairs) if j < 10)
    monomial_weights = [tuple(a + b for a, b in zip(weights[i], weights[j]))
                        for i, j in pairs]
    multiplicities = Counter()
    for row in equations.rref()[0].tolist():
        characters = {character for character, entry in zip(monomial_weights, row)
                      if entry}
        assert len(characters) <= 1
        multiplicities.update(characters)
    expected = Counter(dict.fromkeys(weights, 1))
    assert len(expected) == 19 and multiplicities == expected
    print("Support-zero slice dimension: 21. Independent quadratic equations: 19.")
    for character, count in sorted(multiplicities.items()):
        print(character, count)


if __name__ == "__main__":
    compute()
