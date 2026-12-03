#!/usr/bin/env python3
"""2026-12-03 / v1. Unit pivots and scheme-theoretic eigenvalue transfer."""

from itertools import combinations, product

import sympy as sp

from check_finite_edge_completion_search import fixed_input


def minors(M):
    pairs = tuple(combinations(range(3), 2))
    return [M.extract(i, j).det() for i, j in product(pairs, repeat=2)]


def verify():
    x, d, n = sp.symbols("x d n")
    D, N, R = fixed_input()
    M = x*sp.eye(3)+d*D+n*N+R
    assert sp.groebner(minors(M), x, n, d) == sp.groebner([x, n, d**2], x, n, d)
    # The rank-one slice itself is genuinely double. Its lifted left and right
    # eigenvectors are independent modulo the maximal ideal of QQ[t]/(t**2).
    t = sp.symbols("t")
    H = R+t*D
    left = sp.Matrix([[1, 0, t], [0, 1, 0]])
    right = sp.Matrix([[0, -t], [1, 0], [0, 1]])
    for block in (left*H, H*right):
        assert all(sp.rem(f, t**2, t) == 0 for f in block)
    assert left[:, :2].det() == 1 and right[1:, :].det() == 1
    assert any(sp.rem(f, t**3, t) != 0 for f in minors(H))
    # A unit pivot in a 3x3 matrix makes the remaining Schur entries
    # exactly the scaled minors. This is an identity over arbitrary base rings.
    A = sp.Matrix(3, 3, sp.symbols("a0:9"))
    adj = A[0, 0]*A[1:, 1:]-A[1:, :1]*A[:1, 1:]
    assert all(adj[i-1, j-1] == A.extract((0, i), (0, j)).det()
               for i, j in product((1, 2), repeat=2))
    print("PASS length-two fixed rank-one scheme, actual lifted kernel rows/columns, and ring-level unit pivot.")


if __name__ == "__main__":
    verify()
