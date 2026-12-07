"""Compare the four central PBW families with the ten-dimensional cone components."""

from itertools import combinations

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_reversible import signed_frame


def compute():
    _, _, vectors, _ = slice_data()
    relations = [{((i + 1) % 3, (i + 2) % 3): 1,
                  ((i + 2) % 3, (i + 1) % 3): 1} for i in range(3)]
    tensor = base.potential(relations)
    directions = sp.Matrix.hstack(*vectors)
    frame = schur.orbit_matrix(tensor).row_join(directions)
    rows = list(frame.T.rref()[1])
    inverse = frame[rows, :].inv()

    blocks = [(1, 4, 9), (2, 5, 7), (3, 6, 8),
              (14, 15, 19), (10, 11, 12), (17, 18, 20)]
    flats = [(0, 3, 4), (1, 4, 5), (2, 3, 5), (0, 1, 2)]
    lines = [(1, 16, 8), (1, -8, 8), (1, -8, -16), (1, 0, 0)]
    ambient_families = []
    for center, (flat, line) in enumerate(zip(flats, lines)):
        permutation = list(range(4))
        permutation[center], permutation[3] = permutation[3], permutation[center]
        words = [base.INDEX[tuple(permutation[i] for i in word)] for word in base.WORDS]
        family = signed_frame(signed_frame(directions[:, :10])[words, :])
        ambient_families.append(family)
        coordinates = inverse * family[rows, :]
        assert frame * coordinates == family
        transverse = coordinates[-21:, :]
        line_vector = sp.zeros(21, 1)
        for i, coefficient in zip((0, 13, 16), line):
            line_vector[i] = coefficient
        expected = sp.eye(21)[:, [i for block in flat for i in blocks[block]]]
        expected = expected.row_join(line_vector)
        assert transverse.rank() == 10 and expected.row_join(transverse).rank() == 10

    for first, second in combinations(ambient_families, 2):
        # Affine trace families have an actual three-parameter common subfamily.
        common = sp.Matrix.hstack(*first.row_join(-second).nullspace())[:10, :]
        assert common.cols == 3 and common[0, :].is_zero_matrix
        assert common.rank() == 3
    print("Four distinct 10-dimensional cones and six actual 3-dimensional intersections.")


if __name__ == "__main__":
    compute()
