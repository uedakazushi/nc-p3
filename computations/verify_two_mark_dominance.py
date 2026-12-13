"""Two marked points: Walsh pencil over F53 and binary determinant over F41."""

import sympy as sp
from verify_three_exterior_spaces import coordinates, matrices, nmod_mat, one, K
import numpy as np
from itertools import product, combinations

p = 53


def mat(a):
    return nmod_mat((a % p).tolist(), p)


def arr(m):
    return np.array(m.tolist(), dtype=int)


def inv(a):
    return arr(mat(a).inv())


def ker(a):
    m, n = mat(a).nullspace()
    return arr(m)[:, :n]


def frame(w, f, n):
    return np.moveaxis(np.tensordot(f, w, axes=(1, n)), 0, n) % p


def normalized(w, a, b):
    for n in K:
        z = next(
            np.stack([a[n], b[n], r, s])
            for r, s in combinations(np.eye(4, dtype=int), 2)
            if mat(np.stack([a[n], b[n], r, s])).det()
        )
        w = frame(w, z, n)
    for n in range(2):
        t = np.moveaxis(w, (n, n + 2), (0, 1))[1:, 1:, 0, 0]
        if not t[0, 0]:
            return
        a = np.eye(4, dtype=int)
        a[2:, 1] = -t[1:, 0] * pow(int(t[0, 0]), -1, p) % p
        w = frame(w, a, n)
        a[1:, 1:] = inv(a[1:, 1:] @ t).T
        w = frame(w, a, n + 2)
    for n in K:
        z = np.moveaxis(w, n, 0)
        a = np.eye(4, dtype=int)
        l = [1, 1, 1]
        l[(n + 2) % 4 - int(n < 2)] = 0
        a[2:, 0] = -z[(slice(2, None), *l)]
        w = frame(w, a, n)
    V = np.stack(
        [
            w[1:, 1:, 0, 1:],
            w[1:, 1:, 1:, 0].transpose(1, 0, 2),
            w[0, 1:, 1:, 1:].transpose(1, 0, 2),
            w[1:, 0, 1:, 1:].transpose(2, 0, 1),
        ]
    )
    assert (
        not np.any(V[:, :, 0, 0])
        and not np.any(V[:, 0, :, 0])
        and not np.any(V[:, 0, 0, :])
    )
    if any(not mat(r[0, 1:, 1:]).det() for r in V):
        return
    return V


def coeff(V):
    G, Q, F, P = V.transpose(1, 0, 2, 3, 4)
    a = np.einsum("nabj,ncjd->nabcd", G, F) - np.einsum("ncbj,najd->nabcd", F, G)
    b = np.einsum("nbaj,ndjc->nabcd", Q, P) - np.einsum("ndaj,nbjc->nabcd", P, Q)
    return (a + b).reshape(-1, 81) % p


idx = np.count_nonzero(list(product(range(3), repeat=4)), axis=1)


def odd(V):
    U = np.tile(V, (33, 1, 1, 1, 1))
    U[:, :, 1:, 1:, 1:] = np.vstack(
        [np.zeros(32, dtype=int), np.eye(32, dtype=int)]
    ).reshape(33, 4, 2, 2, 2)
    e = coeff(U)
    assert not np.any(e[:, idx < 3]) and not np.any(e[0, idx == 3])
    return e[1:, idx == 3].T


def even(V, H):
    r = H.shape[1]
    pairs = list(combinations(range(r), 2))
    L = np.stack(
        [
            np.zeros(r, dtype=int),
            *np.eye(r, dtype=int),
            *(np.eye(r, dtype=int)[a] + np.eye(r, dtype=int)[b] for a, b in pairs),
        ]
    )
    U = np.tile(V, (len(L), 1, 1, 1, 1))
    U[:, :, 1:, 1:, 1:] = (L @ H.T % p).reshape(len(L), 4, 2, 2, 2)
    e = coeff(U)[:, idx == 4]
    e[1:] -= e[0]
    for i, (a, b) in enumerate(pairs):
        e[r + 1 + i] -= e[a + 1] + e[b + 1]
    return e.T % p


def vary(V, x):
    (A, g, h), (C, j, k), (B, f, i), (D, l, m) = [
        (r[0, 1:, 1:], r[1:, 0, 1:], r[1:, 1:, 0].T) for r in V
    ]
    R = (C @ D + g @ i) % p
    Ep = R @ inv(D @ C) % p
    t = (np.eye(2, dtype=int) + x * Ep) % p
    W = V.copy()
    W[0, 1:, 1:, 0] = t @ h.T % p
    W[1, 1:, 1:, 0] = (-inv(D) @ t @ h.T @ B.T).T % p
    W[3, 1:, 0, 1:] = l @ inv(D) @ inv(t) @ D % p
    W[2, 1:, 0, 1:] = (-inv(A.T) @ W[3, 1:, 0, 1:] @ C).T % p
    return W


def points():
    u, v, w = coordinates()
    first, second = matrices()
    z = [
        one(
            nmod_mat(
                [
                    [sum(a[i] * second[j, 4 * i + l] for i in K) for l in K]
                    for j in range(16)
                ],
                53,
            )
        )
        for a in u
    ]
    return arr(first).reshape(4, 4, 4, 4), np.array(list(zip(u, v, w, z)), dtype=int)


def walsh():
    assert p == 53
    w, pts = points()
    V = normalized(w, pts[0], pts[4])
    assert not np.any(coeff(V[None]))
    (A, g, h), (C, j, k), (B, f, i), (D, l, m) = [
        (r[0, 1:, 1:], r[1:, 0, 1:], r[1:, 1:, 0].T) for r in V
    ]
    R, S = (C @ D + g @ i) % p, (A @ B + j @ m) % p
    assert all(mat(x).det() for x in (A, B, C, D, R, S, g, h, j, k, f, i, l, m))
    E, Ep = R @ inv(C @ D) % p, R @ inv(D @ C) % p
    assert E[0, 1] and Ep[0, 1]
    u = g @ inv(A) % p
    J = C @ D @ inv(D @ C) - u @ A @ B @ inv(B @ A) @ inv(u)
    assert mat(J).rank() == 2
    M = odd(V)
    H = ker(M)
    assert H.shape == (32, 4)
    assert mat(odd(vary(V, 1))).det() == 38
    e = even(V, H)
    rows, rank = mat(e).rref()
    assert rank == 2

    def hess(row):
        a = np.diag(2 * row[:5])
        for (s, t), c in zip(combinations(range(1, 5), 2), row[5:]):
            a[s, t] = a[t, s] = c
        return a

    a, b = map(hess, arr(rows)[:2])
    x = sp.Symbol("x")
    assert sp.Poly(
        (sp.Matrix(a) + x * sp.Matrix(b)).det() - 22 * x**2 * (x + 25) ** 2,
        x,
        modulus=p,
    ).is_zero
    assert all(mat(c).rank() == 4 for c in (a, a - 25 * b, b))
    print("PASS F53: rank 28, quadric pencil ranks and determinant, moving u'")


def specialization():
    global p
    p = 41
    A, B, C, D, u, E, up = [
        np.array(r, dtype=int) % p
        for r in (
            [[2, 2], [-4, 0]],
            [[4, 3], [2, 0]],
            [[3, 1], [-1, 4]],
            [[-2, 0], [-2, -3]],
            [[0, 4], [-2, 0]],
            [[171 * pow(778, -1, p), -3], [1, 3]],
            [[-13481 * 6, 83089], [9477 * 3, 9973 * 4]],
        )
    ]
    up = up * pow(4668, -1, p) % p
    F = inv(u) @ E @ u % p
    R, S = E @ C @ D % p, F @ A @ B % p
    Ep, Fp = R @ inv(D @ C) % p, S.T @ inv(A.T @ B.T) % p
    assert all(mat(x).det() for x in (A, B, C, D, u, R, S, up))
    assert mat(C @ D @ inv(D @ C) - u @ A @ B @ inv(B @ A) @ inv(u)).rank()
    assert Ep[0, 1] or Ep[1, 0] or Ep[0, 0] != Ep[1, 1]
    assert not np.any((Ep @ up - up @ Fp) % p)
    I = np.eye(2, dtype=int)
    v, vp = inv(u) @ (I - E) % p, inv(up) @ (I - Ep) % p
    assert mat(v).det() and mat(vp).det()
    g, j = u @ A % p, v @ C % p
    m, i = -inv(C) @ u @ A @ B % p, -inv(A) @ v @ C @ D % p
    h, l = (up @ A.T).T % p, vp @ D % p
    k, f = -inv(D) @ up @ A.T @ B.T % p, (-inv(A.T) @ vp @ D @ C).T % p
    V = np.zeros((4, 3, 3, 3), dtype=int)
    for r, (a, b, c) in zip(V, [(A, g, h), (C, j, k), (B, f, i), (D, l, m)]):
        r[0, 1:, 1:], r[1:, 0, 1:], r[1:, 1:, 0] = a, b, c.T
    X = sp.Symbol("X")
    q = X**4 - 4 * X**3 - 10 * X**2 + 5 * X + 9
    assert sp.Poly(q, X, modulus=p).is_irreducible
    values = set()
    for x in range(p):
        d = int(mat(I + x * Ep).det())
        if not d:
            continue
        b = int(mat(odd(vary(V, x))).det())
        values.add(b * pow(d, 8, p) * pow(int(q.subs(X, x)), -4, p) % p)
    assert len(values) == 1 and 0 not in values
    print("PASS F41: irreducible quartic, scalar", values.pop())


if __name__ == "__main__":
    assert __debug__
    walsh()
    specialization()
