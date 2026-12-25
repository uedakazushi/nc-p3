"""The configuration of twenty rational curves and stabilizer counts on the diagonal quotient."""
from itertools import combinations

import sympy as sp


def intersection():
    # First four curves are R_h. Each four-element block is D_j and its three leaves.
    matrix = -2*sp.eye(20)
    for i, j in combinations(range(4), 2):
        matrix[i, j] = matrix[j, i] = 2
    for j in range(4, 20, 4):
        for k in [0, j+1, j+2, j+3]:
            matrix[j, k] = matrix[k, j] = 1
    return matrix


def stabilizers():
    # Outside the four branch points, each of the six involutions fixes one
    # four-point orbit of the cyclic covering group.
    return (4*4//(16//4), 6*4*4//(16//2), 6*4//(16//2))


def lattice():
    m = intersection()
    return m.rank(), m[1:, 1:].det(method='domain-ge'), m.nullspace()[0].T


if __name__ == '__main__':
    print('order-four quotients, nodes, nodes per graph:', stabilizers())
    print('rank, signed determinant, relation:', lattice())
