"""Double-root incidence types, exact over F101."""

import numpy as np
import verify_two_mark_flags as v
from verify_two_mark_fixed_products import N, I, intertwiner, commutator_pair, p, w
from verify_two_mark_distinct_traces import init

X = np.array([[2, 3], [5, 6]])
Z = np.array([[3, 1], [7, 8]])


def fg(K, T):
    if np.array_equal(K, I):
        return T, T + I
    return commutator_pair(K)


def test(E, F, W, Y, u=None, V=None, r=None, S=None):
    a, b = fg(w.inv(F) @ Y % p, X)
    c, d = fg(w.inv(E) @ W % p, Z)
    if u is None:
        u = intertwiner(E, F, X)
    if r is None:
        r = intertwiner(W, Y.T, Z)
    if V is None:
        V = w.inv(u) @ (I - E) % p
    if S is None:
        S = w.inv(r) @ (I - W) % p
    assert not any(
        np.any(x % p)
        for x in (u @ V - I + E, V @ u - I + F, r @ S - I + W, S @ r - I + Y.T)
    )
    up = r @ w.inv(b @ a).T % p
    vp = (b @ a).T @ S % p
    data = [
        (a, u @ a, (up @ a.T).T),
        (c, V @ c, -w.inv(d) @ up @ a.T @ b.T),
        (b, (-w.inv(a.T) @ vp @ d @ c).T, -w.inv(a) @ V @ c @ d),
        (d, vp @ d, -w.inv(c) @ u @ a @ b),
    ]
    U = np.zeros((4, 3, 3, 3), int)
    for part, (k, g, h0) in zip(U, data):
        part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = k, g, h0.T
    assert all(v.det(q) for q in (a, b, c, d))
    return v.det(w.odd(U % p))


def verify():
    T = I + N
    B = I + N.T
    U = 3 * I
    rows = [
        (U, U, U + N, U + N.T, X),
        (U, U, U, U, X, None, Z),
        (I, T, B, B, N, np.array([[-1, 3], [0, 0]])),
        (
            I,
            T,
            I,
            B,
            N,
            np.array([[-1, 3], [0, 0]]),
            np.array([[0, 1], [0, 2]]),
            np.array([[-5, 2], [0, 0]]),
        ),
        (T, T, T, B),
        (T, T, B, I + 2 * N),
        (U + N, U + N, U + 2 * N, U + 5 * N),
        (T, T, B, T),
    ]
    results = [test(*data) for data in rows]
    print(results)
    assert p == 101 and results == [88, 95, 80, 25, 97, 30, 23, 92]
    init(3 * I + N, 6, 2, 5)
    m = v.pairing(0, 0)
    assert w.mat(m).rank() == 3
    for h in [v.cd.decode(m[0]), v.ab.decode(m.T[0])]:
        assert w.mat(np.stack([v.I3, h, h @ h]).reshape(3, 9)).rank() == 3
    rows = [
        v.pairing(i, (7 * i**3 + i * i + 3 * i) % p).flatten()
        for i in [0, 2, 3, 4, 6, 7, 8, 10, 13, 14, 15, 16]
    ]
    assert w.mat(np.stack(rows)).rank() == 12
    print("PASS: both slices regular, rank three and twelve independent evaluations.")


if __name__ == "__main__":
    verify()
