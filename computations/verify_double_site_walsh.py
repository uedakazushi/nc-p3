"""Simple branching on the 30-nodal quartic component Q_30. Exact tests over Q and F_1009."""
from itertools import combinations, product
from math import comb
from random import Random
from unittest.mock import patch

from flint import nmod, nmod_mat
import numpy as np
import sympy as s

import finite_rank_recognition as fr
import verify_two_mark_dominance as two
from verify_double_site_divisor import (
    K, PRIME as p, point_algebra, recover, relations, residue, system, witness,
)


def reflected_points():
    """Reflect the original rational direction, keeping the same square root."""
    L, T, original = witness()
    H, V, R, q, v = system(L, T)
    B = s.Matrix.hstack(*H.nullspace())[:24, :]
    z = s.symbols("z:4")
    A = s.Poly(V.xreplace(dict(zip(q, B*s.Matrix(z)))), *v)
    r = s.Poly(R, *v)
    rows = [(r.coeff_monomial(m), A.coeff_monomial(m)) for m in r.monoms()+A.monoms()]
    f = next(g for g in (rows[0][0]*y-rows[0][1]*x for x, y in rows) if g != 0)
    J = s.hessian(f, z)
    assert J.det() and not J.free_symbols
    w = s.Matrix([1, 3, 7, 4])
    k = f.subs(dict.fromkeys(z, 0))
    assert s.expand(f - k - s.Matrix(z).dot(J*s.Matrix(z))/2) == 0
    b = s.cancel(-2*k/w.dot(J*w))
    assert b < 0 and residue(b)
    root = min(s.sqrt_mod(residue(b), p, all_roots=True))

    def at(y):
        return [root*residue(t) % p for t in B*y]

    assert at(w) == original
    for vec in [(1, 3, 4, 4), (2, 3, 5, 1), (3, 1, 4, 6)]:
        d = s.Matrix(vec)
        y = w - 2*d*w.dot(J*d)/d.dot(J*d)
        assert y.dot(J*y) == w.dot(J*w)
        yield recover(L, T, at(y))


def cycles(rel):
    rng = Random(772)
    a, unit = point_algebra(rel[0], [rng.randrange(1, 30) for _ in K])
    M = a[0]*0
    for j in K:
        M += a[j]*rng.randrange(p)
    powers = [M**i for i in range(20)]
    assert nmod_mat([[int(x[j, unit]) for j in range(20)] for x in powers], p).rank() == 20
    factors = M.charpoly().factor()[1]
    assert [(f.degree(), m) for f, m in factors if m != 1] == [(1, 2)]
    return sorted(f.degree() for f, m in factors if m == 1)


def two_marks(W, rel):
    x = np.array([W[t] for t in product(K, repeat=4)], dtype=np.int64).reshape((4,)*4)
    pts = np.array([
        [[960, 31, 798, 782], [839, 30, 885, 1], [537, 575, 33, 1], [461, 342, 894, 1]],
        [[547, 695, 444, 335], [357, 231, 941, 1], [938, 241, 406, 1], [507, 619, 382, 1]],
    ], dtype=np.int64)
    mat, inv = two.mat, two.inv
    assert mat(x.transpose(0, 2, 1, 3).reshape(16, 16)).rank() == 16
    for mark in pts:
        for i in K:
            a, b = mark[i], mark[(i+1) % 4]
            U = np.array([r.tolist() for r in rel[i]], dtype=np.int64)
            assert not np.any((a @ U @ b) % p)
            assert mat(np.hstack([U @ b, a @ U])).rank() == 6
    V = two.normalized(x, *pts)
    assert not np.any(two.coeff(V[None]))
    (A, g, h), (C, j, k), (B, f, i), (D, l, m) = [
        (r[0, 1:, 1:], r[1:, 0, 1:], r[1:, 1:, 0].T) for r in V
    ]
    R, S = (C@D+g@i) % p, (A@B+j@m) % p
    assert all(mat(t).det() for t in (A, B, C, D, R, S, g, h))
    Ep, Fp = R@inv(D@C) % p, S.T@inv(A.T@B.T) % p
    u = g@inv(A) % p
    J = (C@D@inv(D@C) - u@A@B@inv(B@A)@inv(u)) % p
    assert int(mat(J).det()) == 899 and Ep[0, 1] and Fp[0, 1]
    assert np.any(V[:, 1:, 1:, 1:])
    H = two.ker(two.odd(V))
    assert H.shape == (32, 4)
    assert int(mat(two.odd(two.vary(V, 1))).det()) == 296
    rows, rank = mat(two.even(V, H)).rref()
    assert rank == 2
    a = two.arr(rows)[0]
    form = np.diag(2*a[:5])
    for (j, k), c in zip(combinations(range(1, 5), 2), a[5:]):
        form[j, k] = form[k, j] = c
    assert mat(form).rank() == 5
    print("PASS: two simple marks, opposite rank 16, determinants 899 and 296, quadric rank 5")


def central_cut(rel):
    edges = [[{k: nmod(int(c), p) for k, c in enumerate(r) if c} for r in family]
             for family in rel]
    with patch.object(fr, "ONE", nmod(1, p)), patch.object(fr, "fmpq_mat", lambda m, n: nmod_mat(m, n, p)):
        paths = fr.Paths(edges)
        for n in range(1, 6):
            assert paths.check(n, comb(n+3, 3))
        Z = paths.center()
        assert len(Z) == 5
        cut = fr.Paths(edges, [[z[h] for z in Z[1:]] for h in K])
        for n in range(1, 14):
            assert cut.check(n, sum(sum(t) == n for t in product(K, repeat=4)))
    print("PASS: paths through 5, center 5, quotient through 13 at all four vertices")


if __name__ == "__main__":
    assert p == 1009 and np.dtype(int).itemsize >= 8
    points = list(reflected_points())
    edges = [relations(W) for W in points]
    assert list(map(cycles, edges)) == [[1, 1, 2, 3, 11], [1, 17], [18]]
    print("PASS: three residual cycle types over F1009")
    with patch.object(two, "p", p):
        two_marks(points[0], edges[0])
    central_cut(edges[0])
