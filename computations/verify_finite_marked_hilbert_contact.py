#!/usr/bin/env python3
"""Check primitive kernels and exact contact lengths on Artin control rings."""

from itertools import combinations

import sympy as sp


def multiplication_matrices(a, d):
    monomials = [(i, j) for i in range(a) for j in range(d)]
    index = {term: n for n, term in enumerate(monomials)}
    u = sp.zeros(len(monomials))
    v = sp.zeros(len(monomials))
    for n, (i, j) in enumerate(monomials):
        if i + 1 < a:
            u[index[i + 1, j], n] = 1
        if j + 1 < d:
            v[index[i, j + 1], n] = 1
    return monomials, u, v


def check_local_ring(a, d):
    monomials, u, v = multiplication_matrices(a, d)
    hilbert = [sum(i + j == n for i, j in monomials) for n in range(a + d - 1)]
    dimension = len(monomials)
    assert max(hilbert) == a
    for s in (sp.zeros(dimension), u, v, u + v, u * v, u**2 + v**2):
        quotient_length = dimension - s.rank()
        for n, value in enumerate(hilbert):
            indices = [k for k, (i, j) in enumerate(monomials) if i + j >= n]
            kernel_length = len(indices) - s.extract(indices, indices).rank()
            assert value <= kernel_length <= quotient_length
    assert dimension - (u + v).rank() == a
    assert dimension - u.row_join(v).rank() == 1


def check_transported_kernels():
    u, v = sp.symbols("u v")
    left = sp.Matrix([[1, u, 0], [0, 1, v], [0, 0, 1]])
    right = sp.Matrix([[1, 0, 0], [v, 1, 0], [0, u, 1]])
    b = sp.Matrix([[1, 0, v], [0, 1, u], [0, 0, 1]])
    c = sp.Matrix([[1, v, 0], [0, 1, 0], [u, 0, 1]])
    diagonal = sp.diag(1, u + v, 0)
    h = left * diagonal * right
    x = -b * h * c.inv()
    last = sp.eye(3)[:, 2]
    row, column = last.T * left.inv(), c * right.inv() * last
    assert (b * h + x * c).applyfunc(sp.expand).is_zero_matrix
    assert (row * h).applyfunc(sp.expand).is_zero_matrix
    assert (x * column).applyfunc(sp.expand).is_zero_matrix
    assert (row * b.inv() * x).applyfunc(sp.expand).is_zero_matrix
    assert (h * c.inv() * column).applyfunc(sp.expand).is_zero_matrix
    for matrix in (x, h):
        minors = [sp.expand(matrix.extract(rows, cols).det())
                  for rows in combinations(range(3), 2)
                  for cols in combinations(range(3), 2)]
        assert all(sp.rem(minor, u + v, u) == 0 for minor in minors)
        assert any(minor in (u + v, -u - v) for minor in minors)


def main():
    check_transported_kernels()
    for a, d in [(2, 2), (2, 4), (3, 3), (3, 5), (4, 4)]:
        check_local_ring(a, d)
    print("PASS two-sided unit-kernel transfer, principal minors, Hilbert bounds and sharp local examples.")


if __name__ == "__main__":
    main()
