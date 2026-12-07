"""Identify the twelve coordinate hyperplanes realized by pure-square Ore families."""

from itertools import permutations

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_reversible import signed_frame


def compute():
    _, _, basis, _ = slice_data()
    symmetric = sp.Matrix([int(len(set(word)) == 4) for word in base.WORDS])
    orbit = schur.orbit_matrix(signed_frame(symmetric))
    frame = orbit.row_join(sp.Matrix.hstack(*basis))
    rows = list(frame.T.rref()[1])
    inverse = frame[rows, :].inv()

    # Letters are z,x,y,w. A pure-square change has the same coefficient
    # at every placement of the two copies of the replacing letter.
    pure = []
    for first, second, source in [(1, 2, 0), (0, 3, 1), (0, 3, 2)]:
        letters = sorted([source, source] + [i for i in range(4)
                                            if i not in (first, second)])
        direction = sp.Matrix([int(sorted(word) == letters) for word in base.WORDS])
        for start in range(3):
            for word in base.WORDS:
                left, right = word[start:start+2]
                if left > right:
                    continue
                prefix, suffix = word[:start], word[start+2:]
                entry = direction[base.INDEX[word]]
                if left != right:
                    assert entry == direction[base.INDEX[prefix + (right, left) + suffix]]
                else:
                    other = symmetric[base.INDEX[prefix + (first, second) + suffix]]
                    assert entry == (other if left == source else 0)
        pure.append(direction)

    changes = {(0, 1): -1, (0, 2): 1, (1, 3): -1, (2, 3): 1}
    quantum = sp.Matrix([
        sum(value for (i, j), value in changes.items() if word.index(i) > word.index(j))
        if len(set(word)) == 4 else 0 for word in base.WORDS
    ])
    family = sp.Matrix.hstack(quantum, *pure)

    planes = [
        ((1, 9, 17, 20), (1, -8, -4)),
        ((2, 7, 14, 19), (1, 4, -4)),
        ((3, 8, 10, 12), (1, 4, 8)),
    ]
    hyperplanes = {}
    for plane, (square_indices, entries) in enumerate(planes):
        line = sp.zeros(21, 1)
        for index, entry in zip((0, 13, 16), entries):
            line[index] = entry
        for omitted in square_indices:
            retained = [i for i in square_indices if i != omitted]
            hyperplanes[plane, omitted] = line.row_join(sp.eye(21)[:, retained])

    seen = set()
    for permutation in permutations(range(4)):
        indices = [base.INDEX[tuple(permutation[i] for i in word)] for word in base.WORDS]
        permuted = signed_frame(family[indices, :])
        coordinates = inverse * permuted[rows, :]
        assert frame * coordinates == permuted
        projection = coordinates[-21:, :]
        assert projection.rank() == 4
        (match,) = [key for key, candidate in hyperplanes.items()
                    if candidate.row_join(projection).rank() == 4]
        seen.add(match)
    assert seen == set(hyperplanes)
    print("All twelve pure-square coordinate hyperplanes occur as Ore-family tangents.")


if __name__ == "__main__":
    compute()
