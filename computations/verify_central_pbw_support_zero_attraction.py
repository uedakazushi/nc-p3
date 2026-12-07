"""Certify the support-zero attracting normal coordinates and maximal chambers."""

from collections import Counter
from itertools import combinations, permutations, product

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_reversible import signed_frame


LETTERS = range(4)
PURE = list(permutations(LETTERS, 2))
MIXED = list(combinations(LETTERS, 2))
CHAMBERS = ((0, 1, 4, 6), (0, 3, 5, 9), (0, 6, 8, 9))


def check_basis():
    _, linear, basis, _ = slice_data()
    pure = [
        sp.Matrix([int(sorted(word) == sorted((i, i, i, j))) for word in base.WORDS])
        for i, j in PURE
    ]
    mixed = [
        sp.Matrix([int(word == (i, j, i, j)) - int(word == (j, i, j, i))
                   for word in base.WORDS])
        for i, j in MIXED
    ]
    directions = signed_frame(sp.Matrix.hstack(*pure, *mixed))
    assert (linear * directions).is_zero_matrix
    tensor = signed_frame(sp.Matrix([int(len(set(word)) == 4) for word in base.WORDS]))
    frame = schur.orbit_matrix(tensor).row_join(sp.Matrix.hstack(*basis))
    rows = list(frame.T.rref()[1])
    coordinates = frame[rows, :].inv() * directions[rows, :]
    assert frame * coordinates == directions
    transverse = coordinates[-21:, :]
    assert transverse.rank() == 18
    assert transverse[[0, 13, 16], :].is_zero_matrix
    parameters = sp.Matrix(sp.symbols("a0:12") + sp.symbols("b0:6"))
    _, _, _, _, h0, h1, h2, _, _, _, _, z1, _, _, _, z5, _, _, z8, _, _ = transverse * parameters
    b0, b1, b2, b3, b4, b5 = parameters[12:]
    assert sp.expand(h0*z8 - h1*z5 + h2*z1) == -b0*b5 + b1*b4 - b2*b3


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def cross(first, second):
    return tuple(first[(i + 1) % 3] * second[(i + 2) % 3]
                 - first[(i + 2) % 3] * second[(i + 1) % 3] for i in range(3))


def check_chambers():
    characters = [tuple(3*int(k == i) + int(k == j) - 1 for k in LETTERS)
                  for i, j in PURE]
    characters += [tuple(2*int(k in edge) - 1 for k in LETTERS) for edge in MIXED]
    walls = [character[:3] for character in characters]
    supports = set()
    for first, second in permutations(walls, 2):
        ray = cross(first, second)
        if not any(ray):
            continue
        edge = cross(first, ray)
        flags = [(dot(wall, ray), dot(wall, edge), dot(wall, first)) for wall in walls]
        for signs in product((-1, 1), repeat=3):
            supports.add(frozenset(i for i, flag in enumerate(flags)
                                   if next(sign*value for sign, value in zip(signs, flag)
                                           if value) > 0))
    maximal = {support for support in supports if not any(support < other for other in supports)}
    assert len(supports) == 168
    assert Counter(map(len, maximal)) == {9: 36, 11: 12}

    def support(cocharacter):
        return frozenset(i for i, char in enumerate(characters) if dot(cocharacter, char) > 0)

    assert maximal == {support(perm) for chamber in CHAMBERS for perm in permutations(chamber)}
    assert [len(support(chamber)) for chamber in CHAMBERS] == [9, 9, 11]


if __name__ == "__main__":
    check_basis()
    check_chambers()
    print("Reversible Pfaffian model and three maximal attracting chamber types verified.")
