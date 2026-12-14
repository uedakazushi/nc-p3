#!/usr/bin/env python3
"""A rigid scalar primitive fourth root. No external coefficients or AS tables."""

from itertools import combinations, permutations, product
from math import comb
from unittest.mock import patch

import sympy as s
from flint import nmod, nmod_mat
from sympy.matrices.normalforms import smith_normal_form

import finite_rank_recognition as paths

I = s.I
V = range(4)
pairs = list(product(V, repeat=2))
P = 97


def tensor():
    # Lexicographically first rotations, no adjacent equal letters or squares.
    seeds = []
    for w in product(V, repeat=4):
        if any(w[j - 1] == w[j] for j in V):
            continue
        if all(w < w[j:] + w[:j] for j in (1, 2, 3)):
            seeds.append(w)
    a = (1 + I) / 2
    entries = [1, 1, 1, 1, 2, -1, -a, a, I, -I, 0, 1, 0, I, I, 0, 1, 2]
    W = {}
    for w, c in zip(seeds, entries, strict=True):
        for _ in V:
            assert w not in W
            W[w] = s.expand(c)
            w, c = w[-1:] + w[:-1], -I * c
    M = s.Matrix([[W.get(a + b, 0) for b in pairs] for a in pairs])
    assert (M.T + M).is_zero_matrix and M.rank() == 6 and M.reshape(4, 64).rank() == 4
    return M, {w for w in W if W[w]}


def local_points(G, y, size, length):
    # Build a standard monomial basis. Verify generation by one linear form.
    assert G.is_zero_dimensional
    heads = [p.LM(order=G.order).exponents for p in G.polys]
    basis = [(0, 0, 0)]
    for v in basis:
        for i in range(3):
            w = tuple(v[j] + int(j == i) for j in range(3))
            if w not in basis and not any(
                all(a >= b for a, b in zip(w, h)) for h in heads
            ):
                basis.append(w)
    assert len(basis) == size
    rows = []
    for v in basis:
        term = s.prod(b**c for b, c in zip(y, v)) * (y[0] + 2 * y[1] + 3 * y[2])
        rem = s.Poly(G.reduce(s.expand(term))[1], *y).as_dict()
        rows.append([rem.get(w, 0) for w in basis])
    M = s.Matrix(rows)
    powers = [s.eye(size)[:1, :]]
    for _ in range(size - 1):
        powers.append((powers[-1] * M).applyfunc(s.expand))
    assert s.Matrix.vstack(*powers).to_DM().to_field().rank() == size
    z = s.Symbol("z")
    f = s.Poly(M.charpoly(z).as_expr(), z, extension=I)
    assert s.gcd(f, f.diff()).as_expr() == z ** (length - 1)


def rigidity(M, support):
    X = s.symbols("x:4")
    B = s.Matrix([list(s.Matrix([X]) * v.reshape(4, 4)) for v in M.columnspace()])
    minors = [
        s.expand(B[list(J), :].det(method="berkowitz"))
        for J in combinations(range(6), 4)
    ]
    for i, (n, m) in enumerate([(10, 6), (8, 4), (6, 2), (8, 4)]):
        E = B.diff(X[i])
        assert E.rank() == 3 and E[:, i].is_zero_matrix
        y = X[:i] + X[i + 1 :]
        G = s.groebner(
            [f.subs(X[i], 1) for f in minors], *y, extension=I, order="grevlex"
        )
        local_points(G, y, n, m)
    assert [
        g
        for g in permutations(V)
        if {tuple(g[j] for j in w) for w in support} == support
    ] == [tuple(V)]
    weights = s.Matrix(
        [[int(x == j) for x in w for j in range(3)] + [1] for w in sorted(support)]
    )
    assert all(abs(d) == 1 for d in smith_normal_form(weights, domain=s.ZZ).diagonal())


def reduce97(rows, size):
    """The same free column convention as Paths, here over F_97."""
    rows = list(rows)
    mat = nmod_mat(len(rows), size, P)
    for i, row in enumerate(rows):
        for j, c in row.items():
            mat[i, j] = c
    r, rank = mat.rref()
    pivots = [next(j for j in range(size) if r[i, j]) for i in range(rank)]
    free = [j for j in range(size) if j not in pivots]
    images = {j: {i: nmod(1, P)} for i, j in enumerate(free)}
    for i, j in enumerate(pivots):
        images[j] = {k: -r[i, h] for k, h in enumerate(free) if r[i, h]}
    return free, images


def certificate(M):
    def mod(c):
        a, b = s.expand(c).as_real_imag()
        v = a + 22 * b
        return nmod(int(v.p), P) / int(v.q)

    assert mod(I) ** 2 == -nmod(1, P)
    m = nmod_mat(16, 16, [mod(c) for c in M], P)
    assert m.rank() == 6 and nmod_mat(4, 64, m.entries(), P).rank() == 4
    rows = [{j: m[i, j] for j in range(16) if m[i, j]} for i in range(16)]
    free, images = reduce97(rows, 16)
    assert len(free) == 10
    dual = [{k: v[t] for k, v in images.items() if t in v} for t in range(10)]
    with patch.multiple(paths, reduction=reduce97, ONE=nmod(1, P)):
        B = paths.Paths([dual] * 4)
        for n, h in enumerate([4, 6, 4, 1, 0], 1):
            assert B.check(n, h)
        A = paths.Paths([rows] * 4)
        for n in range(1, 6):
            assert A.check(n, comb(n + 3, 3))
        centers = A.center()
        assert centers and len(centers) == 5
        cut = [[] for _ in V]
        for i, j in product(V, repeat=2):
            row = centers[j + 1][i].copy()
            paths.add(row, centers[0][i], -(j + 1))
            cut[i].append(row)
        D = paths.Paths([rows] * 4, cut)
        for n in range(1, 14):
            assert D.check(n, sum(sum(w) == n for w in product(V, repeat=4)))
        assert D.top_socle(12)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    M, support = tensor()
    certificate(M)
    rigidity(M, support)
    print(
        "Scalar fourth root: cut and socle over F_97, point lengths and rigidity over QQ(i) verified."
    )
