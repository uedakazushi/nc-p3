"""Exact character certificate for support-zero formal-branch exhaustion.

The manuscript proves the filtered-domain and actual-Ore-ideal arguments.
This script checks their finite character input against the original Schur
slice: six disjoint row cones, the three opposite mixed pairs, and the
characters of the equations used to exclude those pairs.
"""

from collections import Counter
from itertools import combinations, product

import sympy as sp

from verify_central_pbw_support_zero_obstructions import slice_data, weight


ROWS = [(1, 4, 9), (2, 5, 7), (3, 6, 8),
        (14, 15, 19), (10, 11, 12), (17, 18, 20)]
EXPECTED = [
    [(2, -1, -1), (1, -1, -1), (0, -1, -1)],
    [(-1, 2, -1), (-1, 1, -1), (-1, 0, -1)],
    [(-1, -1, 2), (-1, -1, 1), (-1, -1, 0)],
    [(2, -1, 0), (1, -1, 1), (0, -1, 2)],
    [(2, 0, -1), (1, 1, -1), (0, 2, -1)],
    [(-1, 2, 0), (-1, 1, 1), (-1, 0, 2)],
]


def four_character(character):
    return tuple(character) + (-sum(character),)


def compute():
    cuts, linear, _, weights = slice_data()
    assert [weights[j] for j in (0, 13, 16)] == [(0, 0, 0)] * 3
    characters = [[weights[j] for j in row] for row in ROWS]
    assert characters == EXPECTED
    assert len({character for row in characters for character in row}) == 18

    negative_pairs = []
    for row in characters:
        mixed = four_character(row[1])
        negative = tuple(j for j, value in enumerate(mixed) if value == -1)
        assert len(negative) == 2
        negative_pairs.append(negative)
        # This functional is -1 on every row variable.  Consequently no
        # product of two or more row variables has weight zero or a row weight.
        assert all(four_character(character)[j] == -1
                   for character in row for j in negative)
        assert all(four_character(character)[j] >= 0
                   for character in row for j in range(4) if j not in negative)
        assert tuple(row[0][j] + row[2][j] for j in range(3)) == tuple(
            2*row[1][j] for j in range(3))
    assert len(set(negative_pairs)) == 6

    def cone_membership(character):
        if character == (0, 0, 0):
            return set(range(6))
        full = four_character(character)
        return {i for i, pair in enumerate(negative_pairs)
                if full[pair[0]] == full[pair[1]] < 0
                and all(full[j] >= 0 for j in range(4) if j not in pair)}

    for i, row in enumerate(characters):
        assert all(cone_membership(character) == {i} for character in row)

    # In a domain, every nonnegative integral combination of two weights of
    # nonzero eigenvectors must lie in the union of the support cones.  A
    # single forbidden combination therefore excludes that pair.
    excluded, opposite = [], []
    for i, j in combinations(range(6), 2):
        for a, b in product(range(3), repeat=2):
            first, second = characters[i][a], characters[j][b]
            for m, n in [(1, 1), (1, 2)]:
                combined = tuple(m*x + n*y for x, y in zip(first, second))
                if not cone_membership(combined):
                    excluded.append((i, a, j, b, m, n))
                    break
            else:
                assert first == tuple(-x for x in second)
                opposite.append((i, a, j, b))
    assert len(excluded) == 132
    assert opposite == [(0, 1, 5, 1), (1, 1, 3, 1), (2, 1, 4, 1)]

    # The required row-character and weight-zero equations are present in
    # the original 23-dimensional Schur cokernel, not merely in a guessed
    # list of formal equations.
    row_weights = []
    for cut in cuts:
        for row in range(16):
            if row in cut["rows"]:
                continue
            for column in range(16):
                if column not in cut["cols"]:
                    row_weights.append(weight((row // 4, row % 4,
                                               column // 4, column % 4)))
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    multiplicities = Counter()
    for vector in cokernel.tolist():
        (character,) = {character for character, value in zip(row_weights, vector)
                        if value}
        multiplicities[character] += 1
    assert sum(multiplicities.values()) == 23
    assert all(multiplicities[character] > 0
               for row in characters for character in row)
    assert multiplicities[(0, 0, 0)] > 0

    print("Six row cones checked against the original 21-dimensional Schur slice.")
    print("132 of 135 cross-row pairs have a forbidden positive weight combination.")
    print("Only the three opposite mixed pairs remain; their actual exclusion uses q.")
    print("Same-row higher products have neither weight zero nor a row-variable weight.")
    print("All required equation characters occur in the 23-dimensional Schur cokernel.")


if __name__ == "__main__":
    compute()
