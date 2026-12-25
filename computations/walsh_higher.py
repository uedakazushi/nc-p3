"""The negative-weight comparison for a trivial extension of a Kronecker algebra."""

from itertools import product

import sympy as sp


def relations(n):
    """Loop commutators modulo the left and right preprojective relations."""
    coords = {}
    for r, (i, j, k, ell) in enumerate(product(range(n), repeat=4)):
        if k == ell:
            coords[r, n*i+j] = 1
        if i == ell:
            coords[r, n*n+n*j+k] = -1
        if i == j:
            coords[r, 2*n*n+n*ell+k] = -1
        if j == k:
            coords[r, 3*n*n+n*ell+i] = -1
    return sp.SparseMatrix(n**4, 4*n*n, coords)


def commutant(n):
    a = relations(n)
    # Project the solutions to their first two blocks, then quotient
    # by one scalar loop at each vertex.
    rank = a.to_DM().to_sparse().rank()
    fixed = a[:, 2*n*n:].to_DM().to_sparse().rank()
    return 2*n*n-rank+fixed-2


def orbit(n, start, steps):
    a, b = start
    yield a, b
    for _ in range(steps):
        a, b = n*b-a, (n*n-1)*b-n*a
        yield a, b


if __name__ == '__main__':
    print('Loop space after relations:', [(n, commutant(n)) for n in (2, 3, 8)])
    print('Inverse Serre dimensions:', list(orbit(8, (0, 1), 3)))
