"""Certify the weights of the support-zero cubic nilradical classes."""

from collections import Counter

import sympy as sp

from verify_central_pbw_rank_six_tangent import WORDS
from verify_central_pbw_support_zero_obstructions import slice_data, weight


def compute():
    cuts, jacobian, _, weights = slice_data()
    row_weights = []
    for cut in cuts:
        for row in range(16):
            if row in cut["rows"]:
                continue
            for column in range(16):
                if column not in cut["cols"]:
                    row_weights.append(weight((row // 4, row % 4, column // 4, column % 4)))
    assert all(not coefficient or row_weight == weight(word)
               for row, row_weight in zip(jacobian.tolist(), row_weights)
               for word, coefficient in zip(WORDS, row))
    cokernel = sp.Matrix.hstack(*jacobian.T.nullspace()).T
    characters = Counter()
    for row in cokernel.tolist():
        (character,) = {row_weight for row_weight, coefficient in zip(row_weights, row)
                        if coefficient}
        characters[character] += 1
    assert sum(characters.values()) == 23

    # Each pair records one mixed variable and one square in the opposite row.
    pairs = [(4, 17), (4, 20), (18, 1), (18, 9), (5, 14), (5, 19),
             (15, 2), (15, 7), (6, 10), (6, 12), (11, 3), (11, 8)]
    assert weights[0] == (0, 0, 0)
    nilpotent_characters = {
        tuple(a + b for a, b in zip(weights[first], weights[second]))
        for first, second in pairs
    }
    assert len(nilpotent_characters) == 12
    assert nilpotent_characters.isdisjoint(characters)
    assert tuple(a + b for a, b in zip(weights[1], weights[18])) == (1, 0, 0)
    linear = sp.Matrix([[16, -1, 0]]) / 24
    assert (linear * sp.Matrix([1, 16, 8]))[0] == 0
    assert (linear * sp.Matrix([1, -8, -4]))[0] == 1
    assert sp.Matrix([[1, -8, -4], [1, 4, -4], [1, 4, 8]]).det() != 0
    print("Twelve distinct radical cubic characters are absent from the Schur cokernel.")


if __name__ == "__main__":
    compute()
