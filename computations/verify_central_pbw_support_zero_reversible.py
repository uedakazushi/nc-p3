"""Check the bisymmetric transverse tangent at the square complete intersection."""

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as schur
from verify_central_pbw_bisymmetric import gamma
from verify_central_pbw_support_zero_obstructions import slice_data


def signed_frame(matrix):
    return sp.Matrix.hstack(*(gamma(matrix[:, index]) for index in range(matrix.cols)))


def permutation_difference(matrix, positions, eigenvalue=1):
    indices = [base.INDEX[tuple(word[i] for i in positions)] for word in base.WORDS]
    return matrix[indices, :] - eigenvalue * matrix


def bisymmetric_equations(matrix):
    return permutation_difference(matrix, (2, 1, 0, 3)).col_join(
        permutation_difference(matrix, (0, 3, 2, 1))
    )


def compute():
    _, _, vectors, _ = slice_data()
    relations = [{((i + 1) % 3, (i + 2) % 3): 1,
                  ((i + 2) % 3, (i + 1) % 3): 1} for i in range(3)]
    tensor = base.potential(relations)
    symmetric = gamma(tensor)
    assert symmetric == sp.Matrix([int(len(set(word)) == 4) for word in base.WORDS])
    orbit = signed_frame(schur.orbit_matrix(tensor))
    full = orbit.row_join(signed_frame(sp.Matrix.hstack(*vectors)))
    orbit_equations = bisymmetric_equations(orbit)
    equations = bisymmetric_equations(full)
    assert orbit_equations.rank() == 30 and equations.rank() == 33
    reduced, pivots = equations.rref()
    assert pivots[-3:] == (58, 71, 74)
    assert reduced[30:33, 58:] == sp.eye(21)[[0, 13, 16], :]

    hessian = sp.zeros(21)
    for i, j, coefficient in ((4, 18, 1), (5, 15, -1), (6, 11, 1)):
        hessian[i, j] = hessian[j, i] = coefficient
    rotation = (1, 2, 3, 0)
    for sign, dimension, rank in ((1, 12, 0), (-1, 6, 6)):
        eigen_equations = equations.col_join(permutation_difference(full, rotation, sign))
        tangent = sp.Matrix.hstack(*eigen_equations.nullspace())[-21:, :]
        assert tangent.rank() == dimension
        assert (tangent.T * hessian * tangent).rank() == rank

    diagonal = sp.zeros(256, 16)
    for word, value in zip(base.WORDS, symmetric):
        if not value:
            continue
        for position, source in enumerate(word):
            for target in range(4):
                changed = word[:position] + (target,) + word[position + 1:]
                diagonal[base.INDEX[changed], 4 * target + source] += value
    assert diagonal.rank() == 13
    print("Bisymmetric transverse tangent: +12, -6. Quadratic rank on -6: 6.")


if __name__ == "__main__":
    compute()
