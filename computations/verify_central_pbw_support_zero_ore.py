"""Compute support-zero tangents of the quantum and single-relation Ore families."""

from itertools import combinations

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_reversible import signed_frame


def compute():
    _, _, vectors, _ = slice_data()
    basis = sp.Matrix.hstack(*vectors)
    symmetric = sp.Matrix([int(len(set(word)) == 4) for word in base.WORDS])
    orbit = schur.orbit_matrix(signed_frame(symmetric))
    frame = orbit.row_join(basis)
    rows = list(frame.T.rref()[1])
    inverse = frame[rows, :].inv()

    def transverse(directions):
        coordinates = inverse * directions[rows, :]
        assert frame * coordinates == directions
        return coordinates[-21:, :]

    pairs = list(combinations(range(3), 2))
    quantum = signed_frame(sp.Matrix([
        [int(len(set(word)) == 4 and word.index(i) > word.index(j)) for i, j in pairs]
        for word in base.WORDS
    ]))
    torus_indices = [0, 13, 16]
    torus = sp.eye(21)[:, torus_indices]
    quantum_image = transverse(quantum)
    assert quantum_image.rank() == torus.row_join(quantum_image).rank() == 3

    ore = sp.Matrix.hstack(quantum[:, 0] - quantum[:, 1], quantum[:, 2],
                           basis[:, 1], basis[:, 4], basis[:, 9])
    blocks = [(1, 4, 9), (2, 5, 7), (3, 6, 8),
              (14, 15, 19), (10, 11, 12), (17, 18, 20)]
    normals = sp.Matrix([[0, 1, -2], [0, 1, 1], [0, 2, -1],
                         [8, -1, 1], [8, 0, -1], [8, 1, 0]])
    found = set()
    for pair in combinations(range(4), 2):
        permutation = list(pair) + [i for i in range(4) if i not in pair]
        permutation = [permutation[0], permutation[2], permutation[3], permutation[1]]
        inverse_permutation = [permutation.index(i) for i in range(4)]
        words = [base.INDEX[tuple(inverse_permutation[i] for i in word)]
                 for word in base.WORDS]
        image = transverse(signed_frame(signed_frame(ore)[words, :]))
        assert image.rank() == 5
        active = [i for i, block in enumerate(blocks) if not image[list(block), :].is_zero_matrix]
        (index,) = active
        assert (normals[index, :] * image[torus_indices, :]).is_zero_matrix
        found.add(index)
    assert found == set(range(6))
    print("The quantum family realizes the 3-plane; six Ore families realize the 5-planes.")


if __name__ == "__main__":
    compute()
