"""Opposite single-block solutions, rank certificate over F101."""

import numpy as np
import verify_two_mark_dominance as w


def verify():
    w.p = p = 101
    I = np.eye(2, dtype=int)
    A = np.array([[2, 1], [2, 3]])
    C = np.diag([2, 3])
    B = np.diag([1, 3])
    D = np.array([[1, 1], [1, 2]])
    R = np.array([[2, 2], [2, 1]])
    delta = -pow(3, -1, p) % p
    S = delta * (3 * A + 4 * B - 12 * I) % p
    assert all(w.mat(x).rank() == 2 for x in (A, B, C, D, R, S))
    E = R @ w.inv(C @ D) % p
    W = R @ w.inv(D @ C) % p
    F = S @ w.inv(A @ B) % p
    Y = S @ w.inv(B @ A) % p

    def node(P, Q):
        P, Q = (I - P) % p, (I - Q) % p
        assert w.mat(P).rank() == w.mat(Q).rank() == 1
        i, j = np.argwhere(P)[0]
        k, l = np.argwhere(Q)[0]
        x = P[:, [j]] @ Q[[k], :] % p
        y = pow(int(P[i, j] * Q[k, l] * Q.trace()), -1, p) * Q[:, [l]] @ P[[i], :] % p
        assert not np.any((x @ y - P) % p) and not np.any((y @ x - Q) % p)
        return x, y

    u, v = node(E, F)
    r, s = node(W, Y.T)
    g = u @ A % p
    j = v @ C % p
    m = -w.inv(C) @ g @ B % p
    i = -w.inv(A) @ j @ D % p
    h = w.inv(B) @ r.T % p
    l = (B @ A).T @ s @ D % p
    f = (-w.inv(A).T @ l @ C).T % p
    k = -w.inv(D) @ r % p
    V = np.zeros((4, 3, 3, 3), dtype=int)
    for part, (a, b, c) in zip(V, [(A, g, h), (C, j, k), (B, f, i), (D, l, m)]):
        part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = a, b, c.T
    M = w.odd(V % p)
    assert w.mat(M).rank() == 24
    assert all(w.mat(M[:, i : i + 8]).rank() == 6 for i in (0, 16))
    print("PASS: odd rank 24, two opposite single-block kernels over F101")


if __name__ == "__main__":
    verify()
