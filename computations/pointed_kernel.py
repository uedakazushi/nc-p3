"""Poisson ranks, cotangent Lie algebra and the elliptic interpolation pencil."""

from itertools import combinations
from math import comb, lcm

from flint import fmpz_mat

import sympy as sp

from interpolation_pencil import evaluate, marks
from pointed_poisson import alternating


def coefficients(d):
    p = marks(d)

    def slope(i, j):
        x, y = p[i]
        w, v = p[j]
        return (y+v)/(x-w) if x != w else (3*x*x-25)/(2*y)

    return alternating(len(p), slope)


def tangent_matrix(c, z):
    """The indicated matrix represents the bivector before taking the quotient."""
    n = len(z)
    P = sp.Matrix(n, n, lambda i, j: c[i, j]*(z[i]-z[j])**2)
    V = sp.Matrix([[1, w, w**2] for w in z])
    K = sp.Matrix.hstack(*V.T.nullspace())
    return P, V, K


def rank(c, z):
    P, _, K = tangent_matrix(c, z)
    return (K.T*P*K).rank()


def rank_table(n):
    d = (n+1)//2
    p = marks(d)[:n]
    c = coefficients(d)[:n, :n]
    ranks = []
    for e in range(2, d):
        z = [x**(e//2) if e % 2 == 0 else y*x**((e-3)//2) for x, y in p]
        ranks.append(rank(c, z))
    ranks.append(rank(c, list(range(n))))
    return tuple(ranks)


def differential(n):
    """Differentiate the bivector and the constraints on the two covectors."""
    d = (n+1)//2
    c = coefficients(d)[:n, :n]
    p = marks(d)[:n]
    z = [x for x, y in p]
    # Pull the degree-two pencil back by translation through minus half a step.
    tangent = sp.Matrix([-y for x, y in p])
    P, V, K = tangent_matrix(c, z)
    assert K.T*P*K == sp.zeros(n-3)
    D = V.gauss_jordan_solve(P*K)[0]
    t = K.T*tangent
    assert t != sp.zeros(n-3, 1)
    for j in range(n):
        dot = sp.zeros(n)
        for i in range(n):
            dot[j, i] = 2*c[j, i]*(z[j]-z[i])
            dot[i, j] = -dot[j, i]
        U = K[j, :].T*(D[1, :]+2*z[j]*D[2, :])
        bracket = K.T*dot*K-U+U.T
        # [a,b] = a(tangent)b - b(tangent)a as a cotangent vector.
        assert bracket == t*K[j, :]-K[j, :].T*t.T
    return n*comb(n-3, 2)


def casimir(d):
    """Test s0 ds1-s1 ds0 with exact complementary derivatives."""
    n = 2*d
    z = [sp.Integer(i) for i in range(n)]
    P, _, K = tangent_matrix(coefficients(d), z)
    sections = []
    for q in (None, (0, 0)):
        M = sp.Matrix(evaluate(d, q))
        A = M.row_join(sp.diag(*z)*M)
        s = A.det()
        assert s
        inv = A.inv()
        ds = sp.Matrix([s*(M[i, :]*inv[d:, i])[0] for i in range(n)])
        sections.append((s, ds))
    (a, u), (b, v) = sections
    w = a*v-b*u
    assert w != sp.zeros(n, 1)
    assert K.T*P*w == sp.zeros(n-3, 1)
    assert sp.Matrix([[1, t, t*t] for t in z]).T*w == sp.zeros(3, 1)
    return (K.T*P*K).rank()


def rigidity(n):
    """Linear conditions at the pair collisions; eliminate both affine constants."""
    c = coefficients((n+1)//2)[:n, :n]
    pairs = list(combinations(range(1, n), 2))
    cols = {pair: j for j, pair in enumerate(pairs)}
    rows = []
    for i, j in combinations(range(n), 2):
        f = {k: c[i, k]-c[j, k] for k in range(n) if k not in (i, j)}
        u = next(iter(f))
        v = next(k for k in f if f[k] != f[u])
        for k in f:
            if k in (u, v):
                continue
            row = [sp.Integer(0)]*len(pairs)
            for a, b in ((u, f[v]-f[k]), (v, f[k]-f[u]), (k, f[u]-f[v])):
                for t, s in ((i, b), (j, -b)):
                    if t and a:
                        row[cols[min(t, a), max(t, a)]] += s if t < a else -s
            scale = lcm(*(int(r.q) for r in row))
            rows.append([int(scale*r) for r in row])
    R = fmpz_mat(rows)
    return R.ncols(), R.rank()


def main():
    for n in (7, 8, 12):
        print('marks, ranks and bracket entries', n, rank_table(n), differential(n))
        print('coefficients and rank at collisions', rigidity(n))
    print('Casimir tests at ranks', [casimir(d) for d in (4, 6)])


if __name__ == '__main__':
    main()
