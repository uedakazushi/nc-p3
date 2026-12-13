"""Pencil certificates on the equal-trace and repeated-eigenvalue surfaces."""

import numpy as np
import sympy as sp
import verify_two_mark_flags as v
from verify_two_mark_flags import (
    p,
    w,
    x,
    I3,
    commutator_pair,
    intertwiner,
    Flags,
    inputs,
    value,
    pairing,
    det,
    polynomial,
    interpolate,
)


def setup(f0, sigma, seed):
    def make(x):
        return np.array([[x, 1], [x * (sigma - x) - 3 * f0, sigma - x]]) % p

    v.E = np.diag([3, f0])
    v.W, v.Y = make(seed), make(seed + 3)
    v.A, v.B = commutator_pair(w.inv(v.E) @ v.Y % p)
    v.C, v.D = commutator_pair(w.inv(v.E) @ v.W % p)
    v.R = intertwiner(v.W, v.Y.T, np.array([[13, 35], [62, 91]]))
    v.ab, v.cd = Flags(v.A, v.B), Flags(v.C, v.D)


def pencil0(first, xs):
    i = 0

    def pair(t):
        return (t, i) if first else (i, t)

    vals = []
    ts = []
    for t in range(p):
        u, r = inputs(*pair(t))
        if not det(u @ r):
            continue
        vals.append(
            value(*v.ab.pairs[0], *v.cd.pairs[0], u, r) * pow(det(u @ r), 8, p) % p
        )
        ts.append(t)
        if len(ts) == 17:
            break
    F = polynomial(interpolate(ts, vals))
    R = F.sqf_part().monic()
    assert R.degree() == 4 and F.monic() == R**4

    Z = [(int(R.eval(t)) * pairing(*pair(t)) % p).flatten() for t in xs]
    assert all(R.eval(t) for t in xs)
    return interpolate(xs, Z).reshape(5, 8, 8)


def wedge(M, dst):
    out = []
    for t in range(13):
        H = np.stack(
            [dst.decode(x) for x in sum(pow(t, j, p) * y for j, y in enumerate(M)) % p]
        )

        def red(H):
            return (H - H[:, 0, 0, None, None] * I3).reshape(-1, 9)[:, 1:] % p

        A, B = red(H), red(H @ H)
        i, j = np.triu_indices(8, 1)
        out.append(((A[:, i] * B[:, j] - A[:, j] * B[:, i]) % p).flatten())
    U = interpolate(list(range(13)), out)

    assert w.mat(U).rank() == 9


def minors(M, d):
    i, j = np.triu_indices(8, 1)
    vals = []
    for t in range(9):
        a = sum(pow(t, k, p) * y for k, y in enumerate(M)) % p
        vals.append(
            (
                a[i[:, None], i] * a[j[:, None], j]
                - a[i[:, None], j] * a[j[:, None], i]
            ).flatten()
            % p
        )
    U = interpolate(list(range(9)), vals)
    assert U[-1].any()
    rows, r = w.mat(U.T).rref()
    g = sp.Poly(0, x, modulus=p)
    for h in w.arr(rows)[:r]:
        g = g.gcd(polynomial(h))
    assert g == sp.Poly(d, x, modulus=p).monic()


def verify(f, sigma, seed, values, expected):
    setup(f, sigma, seed)
    m = pairing(0, 0)
    for src, dst, h, d in [
        (v.ab, v.cd, m, expected[0]),
        (v.cd, v.ab, m.T, expected[1]),
    ]:
        a, b = src.pairs[0]
        H = dst.decode(h[0])
        assert int(sp.discriminant(sp.Matrix(H).charpoly().as_expr())) % p == d
        for vec in [src.encode(a, b @ a), src.encode(a @ b, b)]:
            J = dst.decode(vec @ h % p)
            assert (
                w.mat(
                    np.stack([I3, H, J, H @ H, H @ J + J @ H, J @ J]).reshape(6, 9)
                ).rank()
                == 6
            )
    for first, xs in zip([True, False], values):
        M = pencil0(first, xs)
        minors(M, 1 + (3 + f if first else sigma) * x + 3 * f * x * x)
        wedge(M, v.cd)
        wedge(M.transpose(0, 2, 1), v.ab)
    print(
        "PASS: trace",
        sigma,
        "discriminants",
        expected,
        "four ranks six, two gcd and four ranks nine.",
    )


if __name__ == "__main__":
    assert p == 101
    verify(5, 8, 2, [list(range(5))] * 2, (87, 56))
    verify(12, 12, 4, [[0, 1, 2, 4, 6], [0, 3, 4, 5, 8]], (58, 32))
