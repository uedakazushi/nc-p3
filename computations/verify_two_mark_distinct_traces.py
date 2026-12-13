"""Three one-dimensional spectra and one scalar fiber, exact over F101."""

import verify_two_mark_flags as v
from verify_two_mark_flags import det, columns
from verify_two_mark_fixed_products import N, I, intertwiner, commutator_pair, p, w
import numpy as np


def init(E, sig, x=2, y=5):
    def J(x):
        return np.array([[x, 1], [x * (sig - x) - v.det(E), sig - x]]) % p

    v.E = E
    v.W, v.Y = J(x), J(y)
    v.A, v.B = commutator_pair(w.inv(E) @ v.Y % p)
    v.C, v.D = commutator_pair(w.inv(E) @ v.W % p)
    v.R = intertwiner(v.W, v.Y.T, np.array([[13, 35], [62, 91]]))
    v.ab, v.cd = v.Flags(v.A, v.B), v.Flags(v.C, v.D)


def check(m, dst):
    H = dst.decode(m[0])
    lam = next(l for l in range(p) if w.mat(H - l * v.I3).rank() == 1)
    V, L = w.ker(H.T - lam * v.I3), w.ker(H - lam * v.I3)
    assert det(V.T @ L)

    def recover(j, cols, v0):
        X = np.stack([r[j].flatten() for r in dst.pairs])
        rows = columns(X[:, cols].T, 3)
        return (v0 @ w.inv(X[rows][:, cols]) % p @ X[rows] % p).reshape(2, 2)

    c0 = V[:, 0]
    d0 = L @ np.array([[0, 1], [-1, 0]]) @ L.T @ c0 % p
    c, d = recover(0, dst.i, c0), recover(1, dst.j, w.inv(dst.G) @ d0 % p)
    assert det(c @ d)
    if dst is v.cd:
        a, b = v.ab.pairs[0]
    else:
        a, b = c, d
        c, d = v.cd.pairs[0]
    u, r = I, v.R
    up = r @ w.inv(b @ a).T % p
    V = I - v.E
    vp = w.inv(up) @ (I - v.W) % p
    data = [
        (a, u @ a, (up @ a.T).T),
        (c, V @ c, -w.inv(d) @ up @ a.T @ b.T),
        (b, (-w.inv(a.T) @ vp @ d @ c).T, -w.inv(a) @ V @ c @ d),
        (d, vp @ d, -w.inv(c) @ u @ a @ b),
    ]
    U = np.zeros((4, 3, 3, 3), int)
    for part, (k, g, h0) in zip(U, data):
        part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = k, g, h0.T
    assert w.mat(w.odd(U % p)).rank() == 28


def run(E, sig, x, y, indices):
    init(E, sig, x, y)
    m = v.pairing(0, 0)
    assert w.mat(m).rank() == 8
    for dst, r in [(v.cd, m), (v.ab, m.T)]:
        h = dst.decode(r[0])
        rk = w.mat(np.stack([v.I3, h, h @ h]).reshape(3, 9)).rank()
        if sig == -6:
            assert rk == 3
        else:
            assert rk == 2
            check(r, dst)
    rows = []
    for i in indices:
        j = (7 * i**3 + i * i + 3 * i) % p
        rows.append(v.pairing(i, j).flatten())
    assert w.mat(np.stack(rows)).rank() == len(indices) == (13 if sig == -6 else 9)
    print("PASS: trace", sig, "rank 8, both slices, span", len(indices))


def scalar(x, y):
    E = I
    F = I + N

    def J(x):
        return np.array([[x, 1], [x * (8 - x) - 1, 8 - x]]) % p

    W, Y = J(x), J(y)
    a, b = commutator_pair(w.inv(F) @ Y % p)
    c, d = commutator_pair(W)
    R = intertwiner(W, Y.T, np.array([[13, 35], [62, 91]]))
    u, V = N, np.diag([-1, 0])
    vals = []
    ts = []
    for t in range(19):
        r = (I + t * W) @ R % p
        if not v.det(r):
            continue
        up = r @ w.inv(b @ a).T % p
        vp = w.inv(up) @ (I - W) % p
        data = [
            (a, u @ a, (up @ a.T).T),
            (c, V @ c, -w.inv(d) @ up @ a.T @ b.T),
            (b, (-w.inv(a.T) @ vp @ d @ c).T, -w.inv(a) @ V @ c @ d),
            (d, vp @ d, -w.inv(c) @ u @ a @ b),
        ]
        U = np.zeros((4, 3, 3, 3), int)
        for part, (k, g, h0) in zip(U, data):
            part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = k, g, h0.T
        vals.append(v.det(w.odd(U % p)) * pow(v.det(r), 8, p) % p)
        ts.append(t)
        if len(ts) == 17:
            break
    assert len(ts) == 17
    f = v.polynomial(v.interpolate(ts, vals))

    assert f.degree() == 16 and f.LC() == 9
    g = v.polynomial([8, 1]) * v.polynomial([36, 1]) * v.polynomial([-44, 30, 1])
    assert f == 9 * g**4 and g.gcd(g.diff()).degree() == 0
    print("PASS: one scalar, four distinct roots.")


if __name__ == "__main__":
    assert p == 101
    scalar(2, 5)
    run(I + N, 8, 2, 8, [0, 3, 4, 5, 6, 8, 9, 10, 11])
    run(3 * I + N, -6, 2, 5, [0, 1, 2, 4, 5, 6, 7, 8, 10, 12, 14, 18, 23])
    run(np.diag([1, 9]), 6, 2, 7, [0, 2, 3, 6, 7, 9, 12, 13, 15])
