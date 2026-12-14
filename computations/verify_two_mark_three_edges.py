"""Rank witness on the three-edge family, reduced at 101."""

import numpy as np
import verify_two_mark_dominance as w


def verify():
    w.p = p = 101
    I = np.eye(2, dtype=int)
    A = np.array([[1, 1], [1, 2]])
    C = np.array([[2, 1], [1, 3]])
    H = np.diag([0, 1])
    B = I + 2 * H
    D = I + 3 * H
    tau = 4
    sigma = 11 * pow(3, -1, p) % p
    m = H @ (tau * A - 2 * I) % p
    i = -pow(2, -1, p) * H @ (sigma * C - 3 * I) % p
    j = -A @ i @ w.inv(D) % p
    g = -C @ m @ w.inv(B) % p
    R = (C @ D + g @ i) % p
    S = (A @ B + j @ m) % p
    assert not np.any((S - A - tau * A @ H @ A) % p)
    assert not np.any((R - C - sigma * C @ H @ C) % p)
    W = R @ w.inv(D @ C) % p
    Y = S @ w.inv(B @ A) % p
    r = np.array([[1, 11 * pow(24, -1, p)], [2 * pow(3, -1, p), 1]]) % p
    assert not np.any((W @ r - r @ Y.T) % p)
    s = w.inv(r) @ (I - W) % p
    h = w.inv(B) @ r.T % p
    l = (B @ A).T @ s @ D % p
    f = (-w.inv(A).T @ l @ C).T % p
    k = -w.inv(D) @ r % p
    assert not np.any((R - D @ C - h.T @ f.T) % p)
    assert not np.any((S - B @ A - k.T @ l.T) % p)
    assert all(w.mat(x).rank() == 1 for x in (g, m, i, j, f, l))
    assert all(w.mat(x).rank() == 2 for x in (A, B, C, D, R, S, h, k))
    V = np.zeros((4, 3, 3, 3), dtype=int)
    for part, (a, b, c) in zip(V, [(A, g, h), (C, j, k), (B, f, i), (D, l, m)]):
        part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = a, b, c.T
    assert w.mat(w.odd(V % p)).rank() == 26
    print("PASS: three rank-one edges, odd rank 26 over F101")


if __name__ == "__main__":
    verify()
