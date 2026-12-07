"""Lower-bound the pure-square generic Jacobian rank by a finite-field jet."""

import numpy as np
import sympy as sp

from verify_central_pbw_rank_six_tangent import WORDS
from verify_central_pbw_support_zero_pure_square_family import word_classes


PRIME = 101
PRECISION = 5


def constant(value):
    result = np.zeros(PRECISION, dtype=np.int64)
    result[0] = value
    return result


def multiply(first, second):
    return np.convolve(first, second)[:PRECISION] % PRIME


def matrix_product(first, second):
    result = np.zeros((first.shape[0], second.shape[1], PRECISION), dtype=np.int64)
    for degree in range(PRECISION):
        for index in range(degree + 1):
            result[:, :, degree] += first[:, :, index] @ second[:, :, degree - index]
    return result % PRIME


def matrix_inverse(matrix):
    inverse = np.zeros_like(matrix)
    start = np.array(sp.Matrix(matrix[:, :, 0]).inv_mod(PRIME), dtype=np.int64)
    inverse[:, :, 0] = start
    for degree in range(1, PRECISION):
        coefficient = sum(matrix[:, :, j] @ inverse[:, :, degree - j]
                          for j in range(1, degree + 1))
        inverse[:, :, degree] = -start @ (coefficient % PRIME) % PRIME
    return inverse


def trace_values():
    h = constant(0)
    h[1] = 1
    p = constant(1) + h
    d = multiply(h, h)
    parameter = multiply(d, d)
    E = constant(1)
    for degree in range(1, PRECISION):
        defect = (2 * p - multiply(multiply(p, p) + constant(1) + parameter, E)
                  + multiply(parameter, multiply(E, multiply(E, E))))
        E[degree] = int(defect[degree]) * pow(2, -1, PRIME) % PRIME
    q = constant(1)
    for degree in range(1, PRECISION):
        q[degree] = -int(multiply(E, q + p)[degree]) % PRIME
    assert not np.any((multiply(E, q + p) - 2 * constant(1)) % PRIME)
    assert not np.any((multiply(p, q) + multiply(parameter, multiply(E, E))
                       - constant(1) - parameter) % PRIME)
    return h, d, multiply(d, E), constant(1), p, q


def jacobian(tensor, left, right):
    matrix = np.zeros((16, 16, PRECISION), dtype=np.int64)
    for word, coefficient in tensor.items():
        matrix[4 * word[left[0]] + word[left[1]],
               4 * word[right[0]] + word[right[1]], :] = coefficient
    columns = list(sp.Matrix(matrix[:, :, 0]).rref()[1])
    rows = list(sp.Matrix(matrix[:, columns, 0]).T.rref()[1])
    other_columns = [i for i in range(16) if i not in columns]
    other_rows = [i for i in range(16) if i not in rows]
    inverse = matrix_inverse(matrix[rows, :, :][:, columns, :])
    u = np.zeros((10, 16, PRECISION), dtype=np.int64)
    v = np.zeros((16, 10, PRECISION), dtype=np.int64)
    u[np.arange(10), other_rows, 0] = 1
    v[other_columns, np.arange(10), 0] = 1
    u[:, rows, :] = -matrix_product(matrix[other_rows, :, :][:, columns, :], inverse) % PRIME
    v[columns, :, :] = -matrix_product(inverse, matrix[rows, :, :][:, other_columns, :]) % PRIME
    assert not np.any(matrix_product(u, matrix))
    assert not np.any(matrix_product(matrix, v))
    result = np.zeros((100, 256, PRECISION), dtype=np.int64)
    for index, word in enumerate(WORDS):
        lhs = u[:, 4 * word[left[0]] + word[left[1]], :]
        rhs = v[4 * word[right[0]] + word[right[1]], :, :]
        result[:, index, :] = matrix_product(lhs[:, None, :], rhs[None, :, :]).reshape(100, PRECISION)
    return result


def rank_bounds(matrix, max_valuation):
    rank = 0
    bounds = []
    for degree in range(max_valuation + 1):
        while True:
            pivots = np.argwhere(matrix[rank:, rank:, 0] != 0)
            if not len(pivots):
                break
            row, column = pivots[0] + rank
            matrix[[rank, row]] = matrix[[row, rank]]
            matrix[:, [rank, column]] = matrix[:, [column, rank]]
            pivot = matrix[rank, rank, :].copy()
            inverse = constant(pow(int(pivot[0]), -1, PRIME))
            for i in range(1, PRECISION):
                inverse[i] = -int(np.dot(inverse[:i], pivot[i:0:-1])) * int(inverse[0]) % PRIME
            matrix[rank, rank:, :] = np.array([
                multiply(entry, inverse) for entry in matrix[rank, rank:, :]
            ])
            correction = matrix_product(matrix[rank + 1:, rank:rank + 1, :],
                                        matrix[rank:rank + 1, rank:, :])
            matrix[rank + 1:, rank:, :] = (matrix[rank + 1:, rank:, :] - correction) % PRIME
            rank += 1
        bounds.append(rank)
        # The residual matrix has no constant term. Dividing by the
        # uniformizer lowers the known precision by exactly one.
        matrix[rank:, rank:, :-1] = matrix[rank:, rank:, 1:]
        matrix[rank:, rank:, -1] = 0
    return bounds


def compute():
    values = trace_values()
    tensor = {word: values[index] for word, index in word_classes().items()}
    matrices = [jacobian(tensor, (0, 1), (2, 3)), jacobian(tensor, (1, 2), (3, 0))]
    bounds = rank_bounds(np.concatenate(matrices, axis=0), max_valuation=3)
    assert bounds == [177, 191, 191, 193]
    print("Two-cut Jacobian has at least 193 independent rows on the pure-square arc.")


if __name__ == "__main__":
    compute()
