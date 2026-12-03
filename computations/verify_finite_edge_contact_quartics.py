"""Rank certificates for quartics containing the contact planes of a fixed edge."""
from itertools import combinations, combinations_with_replacement

import numpy as np

from verify_octic_double_defect_link_quartic import PRIME, determinant_mod, reduce_mod


def kernel(matrix):
    reduced, pivots = reduce_mod(matrix)
    free = sorted(set(range(matrix.shape[1])).difference(pivots))
    result = np.zeros((matrix.shape[1],len(free)), dtype=np.int64)
    result[free] = np.eye(len(free), dtype=np.int64)
    result[pivots] = -reduced[:len(pivots),free] % PRIME
    return result


def monomials(values, degree):
    indices = np.array(list(combinations_with_replacement(range(values.shape[-1]), degree)))
    result = np.ones(values.shape[:-1]+(len(indices),), dtype=np.int64)
    for i in range(degree):
        result = result*values[...,indices[:,i]] % PRIME
    return result


def plane_equations(tensor, points, multipliers):
    # A quartic composed with x*y is a quartic in x for each multiplier y.
    products = np.einsum('mij,xi->xmj',tensor,points) % PRIME
    indices = list(combinations(range(6),4))
    minors = np.array([[determinant_mod(matrix[list(rows)]) for rows in indices]
                       for matrix in products], dtype=np.int64)
    assert len(reduce_mod(minors)[1]) == 15
    annihilator = kernel(minors.T).T
    values = np.einsum('xmj,yj->yxm',products,multipliers) % PRIME
    return ((annihilator[None,:,:] @ monomials(values,4)) % PRIME).reshape(-1,126)


def main():
    sample = np.random.default_rng(712)
    x = sample.integers(PRIME, size=(35,4))
    y = sample.integers(PRIME, size=(35,4))
    for points in (x,y):
        assert len(reduce_mod(monomials(points,4))[1]) == 35
    tensor = sample.integers(-3,4,size=(6,4,4))
    for matrix, points, multipliers in [(tensor,x,y),(tensor.transpose(0,2,1),y,x)]:
        assert len(reduce_mod(plane_equations(matrix,points,multipliers))[1]) == 126
    print("PASS: either family of contact planes alone excludes all nonzero quartics on a general edge.")


if __name__ == '__main__':
    main()
