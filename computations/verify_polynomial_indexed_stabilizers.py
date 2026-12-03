"""Lie stabilizers of two signed-cyclic families under four independent changes of generators."""
from itertools import product

import sympy as sp

I = range(4)


def word(i, j):
    matrix = sp.zeros(4)
    matrix[i, j] = 1
    return matrix


def comm(i, j):
    return word(i, j) - word(j, i)


def central_extension():
    # Cyclic derivatives of a Hesse cubic, deformed by a symmetric quadratic times the central x0.
    relations = [comm(0, i) for i in (1, 2, 3)]
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        mixed = sum((word(a, 0) for a in (1, 2, 3)), sp.zeros(4))
        relations.append(comm(j, k) + 2 * (word(j, k) + word(k, j)) + 3 * word(i, i) + mixed)
    return relations


def differential_extension():
    relations = [comm(1, 2), comm(2, 3), comm(3, 1)]
    # d_i multiplies x_j x_k, so it does not contribute to the divergence.
    b = (1, 2, 4)
    d = (2, 3, 5)
    c = tuple(-2 - b[(n + 1) % 3] for n in range(3))
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        field = word(i, i) + b[i-1]*word(i, j) + c[i-1]*word(i, k) + d[i-1]*word(j, k)
        relations.append(comm(0, i) - field)
    return relations


def stabilizer(relations):
    columns = sp.Matrix.hstack(*(r.reshape(16, 1) for r in relations))
    quotient = sp.Matrix.hstack(*columns.T.nullspace()).T
    left, right = [], []
    for i, j in product(I, repeat=2):
        move = word(i, j)
        left.append(sp.Matrix.vstack(*(quotient*(move*r).reshape(16, 1) for r in relations)))
        right.append(sp.Matrix.vstack(*(quotient*(r*move.T).reshape(16, 1) for r in relations)))
    left, right = sp.Matrix.hstack(*left), sp.Matrix.hstack(*right)
    # x_n = eta^n g gives the four characters of the cyclic slot shift.
    return [16 - (left + eta*right).to_DM().rank() for eta in (1, -1, sp.I, -sp.I)]


if __name__ == '__main__':
    for relations, expected in ((central_extension(), [1, 1, 1, 1]),
                                (differential_extension(), [4, 1, 1, 1])):
        modes = stabilizer(relations)
        print('GL mode dimensions:', modes)
        assert modes == expected
