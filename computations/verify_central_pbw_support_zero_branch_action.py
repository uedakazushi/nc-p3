"""Verify the stabilizer permutations of the support-zero branch tangent spaces."""

from itertools import permutations

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_reversible import signed_frame


def compute():
    _, _, directions, _ = slice_data()
    tangent = sp.Matrix.hstack(*directions)
    symmetric = sp.Matrix([int(len(set(word)) == 4) for word in base.WORDS])
    orbit = schur.orbit_matrix(signed_frame(symmetric))
    frame = orbit.row_join(tangent)
    pivot_rows = list(frame.T.rref()[1])
    inverse = frame[pivot_rows, :].inv()
    signed_tangent = signed_frame(tangent)
    unit = sp.eye(21)
    torus_indices = [0, 13, 16]

    blocks = [(1, 4, 9), (2, 5, 7), (3, 6, 8),
              (14, 15, 19), (10, 11, 12), (17, 18, 20)]
    edges = [(0, 3), (1, 3), (2, 3), (0, 2), (0, 1), (1, 2)]
    forms = sp.Matrix([[0, 1, -2], [0, 1, 1], [0, 2, -1],
                       [8, -1, 1], [8, 0, -1], [8, 1, 0]])

    def space(rows, variables):
        return (unit[:, torus_indices] * sp.Matrix.hstack(*forms[list(rows), :].nullspace())
                ).row_join(unit[:, variables])

    branches = {
        ("quantum", ()): unit[:, torus_indices],
        ("reversible", ()): unit[:, [i for i in range(21) if i not in torus_indices]],
    }
    for i, edge in enumerate(edges):
        branches["ore", edge] = space((i,), list(blocks[i]))
    for letter in range(4):
        rows = [i for i, edge in enumerate(edges) if letter in edge]
        branches["pbw", (letter,)] = space(rows, [j for i in rows for j in blocks[i]])
    for i, j, omitted in [(0, 5, (4, 18)), (1, 3, (5, 15)), (2, 4, (6, 11))]:
        partition = tuple(sorted((edges[i], edges[j])))
        branches["squares", partition] = space(
            (i, j), [k for k in blocks[i] + blocks[j] if k not in omitted]
        )

    for permutation in permutations(range(4)):
        inverse_permutation = [permutation.index(i) for i in range(4)]
        indices = [base.INDEX[tuple(inverse_permutation[i] for i in word)]
                   for word in base.WORDS]
        transformed = signed_frame(signed_tangent[indices, :])
        coordinates = inverse * transformed[pivot_rows, :]
        assert frame * coordinates == transformed
        action = coordinates[-21:, :]
        for (kind, label), source in branches.items():
            if kind == "squares":
                target_label = tuple(sorted(tuple(sorted(permutation[i] for i in pair))
                                            for pair in label))
            else:
                target_label = tuple(sorted(permutation[i] for i in label))
            target = branches[kind, target_label]
            assert target.row_join(action * source).rank() == target.cols == source.cols
    print("All 24 permutations act on the fifteen branch labels as claimed.")


if __name__ == "__main__":
    compute()
