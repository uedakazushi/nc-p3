"""Verify the stabilizer permutations of the support-zero branch tangent spaces."""

from itertools import combinations, permutations

from verify_central_pbw_support_zero_pure_square_family import word_classes

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_reversible import signed_frame


def check_intersections(branches):
    fixed = {
        ("ore", "ore"): 1, ("pbw", "pbw"): 3, ("squares", "squares"): 0,
        ("ore", "quantum"): 2, ("pbw", "quantum"): 1, ("quantum", "squares"): 1,
        ("quantum", "reversible"): 0, ("ore", "reversible"): 3,
        ("pbw", "reversible"): 9, ("reversible", "squares"): 4,
        ("pbw", "squares"): 2,
    }
    for (first, second) in combinations(branches, 2):
        (kind, label), (other_kind, other_label) = sorted((first, second))
        if (kind, other_kind) == ("ore", "pbw"):
            dimension = 4 if other_label[0] in label else 0
        elif (kind, other_kind) == ("ore", "squares"):
            dimension = 3 if label in other_label else 0
        else:
            dimension = fixed[kind, other_kind]
        left, right = branches[first], branches[second]
        assert left.cols + right.cols - left.row_join(right).rank() == dimension


def check_pure_square_quantum_background():
    p = sp.symbols("p")
    ratios = {(0, 1): 1/p, (0, 2): p, (0, 3): 1,
              (1, 2): 1, (1, 3): 1/p, (2, 3): p}
    values = (0, 0, 0, 1, p, 1/p)
    table = word_classes()
    for word in base.WORDS:
        if len(set(word)) != 4:
            continue
        for index in range(3):
            first, second = word[index:index+2]
            if first < second:
                swapped = word[:index] + (second, first) + word[index+2:]
                assert sp.cancel(values[table[swapped]]
                                 - ratios[first, second] * values[table[word]]) == 0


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
    check_intersections(branches)
    check_pure_square_quantum_background()
    print("All 24 label permutations, 105 pairwise tangent intersections, and pure-square ratios verified.")


if __name__ == "__main__":
    compute()
