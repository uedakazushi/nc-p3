#!/usr/bin/env python3
"""Universal rational tensor spaces for the CY mixed-reversal lemma.

Reconstruct from permutations only, without an external coefficient table.
This checks linear identities in all of V^tensor4, not AS regularity.
"""
import itertools
import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix


WORDS = list(itertools.product(range(4), repeat=4))
INDEX = {word: j for j, word in enumerate(WORDS)}


def permute(matrix, slots):
    """Act on coefficient rows by the specified slot permutation."""
    return matrix.extract([INDEX[tuple(word[j] for j in slots)]
                           for word in WORDS], range(matrix.cols))


def kernel(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).nullspace().transpose().to_Matrix()


def rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).rank()


def cyclic_basis():
    seen = set()
    columns = []
    for word in WORDS:
        if word in seen:
            continue
        orbit = []
        current = word
        while current not in orbit:
            orbit.append(current)
            current = current[-1:] + current[:-1]
        seen.update(orbit)
        if len(orbit) % 2:
            continue
        column = [0] * 256
        for j, current in enumerate(orbit):
            column[INDEX[current]] = (-1)**j
        columns.append(column)
    return sp.Matrix.hstack(*(sp.Matrix(c) for c in columns))


def certificate():
    basis = cyclic_basis()
    assert basis.cols == 66 and rank(basis) == 66
    assert permute(basis, (3, 0, 1, 2)) == -basis
    double = permute(basis, (1, 0, 3, 2))
    mixed = basis * kernel(basis + double)
    assert mixed.cols == 45 and rank(mixed) == 45
    assert permute(mixed, (2, 1, 0, 3)) == mixed
    assert permute(mixed, (0, 3, 2, 1)) == mixed
    opposite_conditions = (permute(basis, (2, 1, 0, 3)) - basis).col_join(
        permute(basis, (0, 3, 2, 1)) - basis)
    opposite = basis * kernel(opposite_conditions)
    assert opposite.cols == 45
    assert rank(mixed.row_join(opposite)) == 45

    swap12 = permute(basis, (1, 0, 2, 3))
    swap34 = permute(basis, (0, 1, 3, 2))
    ss = basis + swap12 + swap34 + double  # four times SS projection
    no_ss = basis * kernel(ss)
    assert no_ss.cols == 46
    kk = no_ss - permute(no_ss, (1, 0, 2, 3)) - permute(
        no_ss, (0, 1, 3, 2)) + permute(no_ss, (1, 0, 3, 2))
    volume = sp.zeros(256, 1)
    for word in itertools.permutations(range(4)):
        inversions = sum(word[a] > word[b] for a in range(4) for b in range(a+1, 4))
        volume[INDEX[word], 0] = (-1)**inversions
    assert rank(kk) == 1 and rank(kk.row_join(volume)) == 1
    assert rank(mixed.row_join(volume).row_join(no_ss)) == 46
    return {'status': 'PASS', 'field': 'Q', 'all_words': 256,
            'anti_cyclic_dimension': 66, 'mixed_dimension': 45,
            'both_opposite_symmetric_dimension': 45,
            'no_ss_dimension': 46, 'kk_projection': 'exactly the volume line',
            'scope': 'Universal linear identities only; no AS or component classification inferred from finite ranks.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
