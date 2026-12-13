"""Common simple root one: seven boundary strata and the double node."""

import numpy as np
import verify_two_mark_flags as v
from verify_two_mark_flags import I, p, w
from verify_two_mark_distinct_traces import init
from verify_two_mark_contact import limiting_matrix
from verify_two_mark_flags import det


def init1():
    init(np.diag([1, 9]), 10, 2, 7)


def odd(a, b, c, d, h, k):
    P = (9 * I - v.W) * pow(8, -1, p) % p
    u = np.diag([h, 1])
    r = (I + (k - 1) * P) @ v.R % p
    V = I - v.E
    S = w.inv(v.R) @ (I - v.W) % p
    up = r @ w.inv(b @ a).T % p
    vp = (b @ a).T @ S % p
    data = [
        (a, u @ a, (up @ a.T).T),
        (c, V @ c, -w.inv(d) @ up @ a.T @ b.T),
        (b, (-w.inv(a.T) @ vp @ d @ c).T, -w.inv(a) @ V @ c @ d),
        (d, vp @ d, -w.inv(c) @ u @ a @ b),
    ]
    U = np.zeros((4, 3, 3, 3), int)
    for part, (l, g, h0) in zip(U, data):
        part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = l, g, h0.T
    return U % p


def pts(m, flag):
    H = flag.decode(m[0])
    lam = next(l for l in range(p) if w.mat(H - l * v.I3).rank() == 1)
    V, L = w.ker(H.T - lam * v.I3), w.ker(H - lam * v.I3)
    assert det(V.T @ L) == (71 if flag is v.cd else 0)

    def recover(j, cols, v0):
        X = np.stack([r[j].flatten() for r in flag.pairs])
        rows = v.columns(X[:, cols].T, 3)
        return (v0 @ w.inv(X[rows][:, cols]) % p @ X[rows] % p).reshape(2, 2)

    pts = [flag.pairs[0]]
    for op in [0, 1]:

        def adjust(t):
            a, b = flag.pairs[0]
            return (a @ (I + t * b) % p, b) if not op else (a, b @ (I + t * a) % p)

        ev = lambda t: int(flag.encode(*adjust(t)) @ m[0]) % p
        j = -ev(0) * pow(ev(1) - ev(0), -1, p) % p
        A, B = adjust(j)
        assert det(A) * det(B) and not ev(j)
        pts.append((A, B))
    if flag is v.ab:
        assert np.array_equal((V.T @ L) % p, np.diag([1, 0]))
        for i, j in [(1, 0), (0, 1)]:
            c = recover(0, flag.i, V[:, i])
            d = recover(1, flag.j, w.inv(flag.G) @ L[:, j] % p)
            assert not det(c @ d) and not np.any((v.E @ c @ d - v.Y @ d @ c) % p)
            assert (
                w.mat(
                    limiting_matrix(
                        v.C, v.D, c, d, I - v.E, inputs=(v.E, v.Y, -v.R.T % p, I)
                    )
                ).rank()
                == 42
            )
        return pts
    for i in range(1):
        c0 = V @ np.array([1, i]) % p
        d0 = L @ np.array([[0, 1], [-1, 0]]) @ L.T @ c0 % p
        c, d = recover(0, flag.i, c0), recover(1, flag.j, w.inv(flag.G) @ d0 % p)
        if det(c @ d):
            pts.append((c, d))
            assert i == 0
            break
    return pts


def node():
    U = odd(v.A, v.B, v.C, v.D, 0, 0)
    H = w.ker(w.odd(U))
    assert H.shape == (32, 8)
    ev = w.even(U, H)
    c, hh = ev[:, 0], ev[:, 1:]
    U[::2, 1:, 0, 1:] = 0
    U[::2, 1:, 1:, 0] = 0
    V = w.even(U, H)[:, 0]
    G = w.ker(np.stack([c, V]))
    R = G.T @ hh % p
    assert G.shape == (16, 14) and w.mat(R).rank() == 5
    row = R[3]
    m = np.diag(row[:8])
    m[np.triu_indices(8, 1)] = row[8:]
    assert det(m + m.T)


def verify():
    assert p == 101
    init1()
    for j, alpha, beta, l in [(0, 19, -31, -9), (1, 8, -45, -24)]:
        a, b, c, d = v.A, v.B, v.C, v.D
        d = d @ (I + j * c) % p
        c = c @ (I + j * d) % p
        assert det(c @ d)
        for h, k in np.ndindex(9, 9):
            assert (
                det(w.odd(odd(a, b, c, d, h, k)))
                == l * ((k + alpha * h) * (k + beta * h)) ** 4 % p
            )
    node()
    m = v.pairing(0, 0)
    assert w.mat(m).rank() == 1
    ab, cd = pts(m.T, v.ab), pts(m, v.cd)
    for i, j in [(1, 1), (1, 2), (2, 1), (2, 2), (0, 3)]:
        U = odd(*ab[i], *cd[j], 1, 1)
        assert w.mat(w.odd(U)).rank() == (26 if i == 0 else 28)
    print(
        "PASS: two homogeneous evaluations, node ranks 24,5,8 and strata 28,28,28,28,26,42,42."
    )


if __name__ == "__main__":
    verify()
