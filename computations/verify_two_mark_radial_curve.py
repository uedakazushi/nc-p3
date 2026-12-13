"""A pencil over every common scale, including the node of the product equation."""

from math import comb
import numpy as np
import sympy as sp
import verify_two_mark_radial_rulings as rr
import verify_two_mark_radial as rad
from verify_two_mark_flags import (
    columns,
    I3,
    det,
    w,
    p,
    polynomial,
    interpolate,
    inputs,
    x,
)
from verify_two_mark_radial import E, flags, coefficients, minor_gcd, value

D = np.convolve([1, -8, 15], [1, -9, 15])
d = np.array([1, 9, 15])


def make(i):
    ts = [0, 1, 2, 4, 5]
    rad.samples = [(i, t) for t in ts]
    a = coefficients()
    vs = []
    for j in range(p):
        u, r = inputs(i, j)
        if det(r):
            vs.append(j)
        if len(vs) == 17:
            break
    F = polynomial(
        interpolate(
            vs,
            [
                value(*ab.pairs[0], *cd.pairs[0], *inputs(i, t))
                * pow(det(inputs(i, t)[1]), 8, p)
                % p
                for t in vs
            ],
        )
    )
    G = F.sqf_part().monic()
    assert G.degree() == 4 and G**4 == F.monic()
    H = (
        w.inv(np.array([[pow(t, k, p) for k in range(5)] for t in ts]))
        % p
        @ np.diag([int(G.eval(t)) for t in ts])
        % p
        @ a
        % p
    )
    return H


def divide(c, P):
    c = c.copy()
    r = []
    for i in range(len(c) - len(P) + 1):
        v = c[i].copy()
        c[i : i + len(P)] = (c[i : i + len(P)] - np.array(P)[:, None, None] * v) % p
        r.append(v)
    assert not c.any()
    return np.stack(r)


def evaluate(c, z, k=0):
    return (
        sum((comb(i, k) * pow(z, i - k, p) % p) * v for i, v in enumerate(c) if i >= k)
        % p
    )


def trcoeff(dst, m):
    result = []
    for z in range(9):
        row = []
        for t in range(9):
            h = evaluate(evaluate(m, z), t).reshape(8, 8)
            H = np.stack([dst.decode(y) for y in h])
            S = H * 3 - np.trace(H, axis1=1, axis2=2)[:, None, None] * I3
            row.append(np.trace(S @ S, axis1=1, axis2=2) % p)
        result.append(interpolate(list(range(9)), row).flatten())
    T = interpolate(list(range(9)), result).reshape(9, 9, 8)
    return divide(T.transpose(1, 0, 2), np.convolve(d, d)).transpose(1, 0, 2)


def coeffs(dst, h):
    ts = list(range(13))
    ind = np.triu_indices(8, 1)
    a, b = np.array(ind)
    res = []
    for z in ts:
        m = sum(pow(z, i, p) * y for i, y in enumerate(h)) % p
        rows = []
        for t in ts:
            T = sum(pow(t, i, p) * y for i, y in enumerate(m)).reshape(8, 8) % p
            H = np.stack([dst.decode(y) for y in T])

            def red(M):
                return (M - M[:, 0, 0, None, None] * I3).reshape(-1, 9)[:, 1:] % p

            A, B = red(H), red(H @ H)
            vals = (A[:, a] * B[:, b] - A[:, b] * B[:, a]) % p
            rows.append(vals.flatten())
        q = interpolate(ts, rows)
        d = np.convolve([1, 9, 15], [1, 9, 15])
        r = np.zeros_like(q)[:9]
        for i in range(9):
            r[i] = q[i]
            q[i : i + 5] = (q[i : i + 5] - d[:, None] * r[i]) % p
        assert not q.any()
        res.append(r.flatten())
    return interpolate(ts, res).reshape(13, 9, -1)


def m2(m):
    a, b = np.triu_indices(8, 1)
    A = m.reshape(5, 5, 8, 8)
    B = np.zeros((9, 9, 28, 28), int)
    for i, j in np.ndindex(5, 5):
        B[i : i + 5, j : j + 5] += (
            A[i, j][a[:, None], a] * A[..., b[:, None], b]
            - A[i, j][a[:, None], b] * A[..., b[:, None], a]
        )
    return divide(B.reshape(9, 9, -1).transpose(1, 0, 2) % p, [1, 9, 15]).transpose(
        1, 0, 2
    )


def minors(m):
    rng = np.random.default_rng(704)
    B = [(rng.choice(8, 4, False), rng.choice(8, 4, False)) for _ in range(24)]
    ts = [t for t in range(20) if (1 + 9 * t + 15 * t * t) % p][:11]
    L = []
    for z in range(17):
        H = evaluate(m, z)
        values = []
        for t in ts:
            a = evaluate(H, t).reshape(8, 8)
            values.append(
                [
                    det(a[i][:, j]) * pow(int(1 + 9 * t + 15 * t * t), -3, p) % p
                    for i, j in B
                ]
            )
        L.append(interpolate(ts, values).flatten())
    return interpolate(list(range(17)), L).reshape(17, 11, -1)


def jet(c, z, t, k):
    return np.stack([evaluate(evaluate(c, z, i), t, k - i) for i in range(k + 1)])


def rank26(src, dst, m, z, t):
    H = dst.decode(jet(m, z, t, 2)[0].reshape(8, 8)[0])
    lam = next(l for l in range(p) if w.mat(H - l * I3).rank() == 1)
    V, L = w.ker(H.T - lam * I3), w.ker(H - lam * I3)
    assert det(V.T @ L)

    def recover(j, cols, v):
        X = np.stack([r[j].flatten() for r in dst.pairs])
        rows = columns(X[:, cols].T, 3)
        return (v @ w.inv(X[rows][:, cols]) % p @ X[rows] % p).reshape(2, 2)

    c0 = V[:, 0]
    d0 = L @ np.array([[0, 1], [-1, 0]]) @ L.T @ c0 % p
    c, d = recover(0, dst.i, c0), recover(1, dst.j, w.inv(dst.G) @ d0 % p)
    assert det(c @ d)
    if src is ab:
        a, b = ab.pairs[0]
    else:
        a, b = c, d
        c, d = cd.pairs[0]
    u, r = inputs(42, t)
    P = (flags.I - z * W) % p
    S = w.inv(flags.R) @ P % p * pow(int(np.trace(P)), -1, p) % p
    assert np.array_equal(r @ S % p, P) and np.array_equal(
        S @ r % p, (flags.I - z * flags.Y.T) % p
    )
    up = r @ w.inv(b @ a).T % p
    v = w.inv(u) @ (flags.I - z * E) % p
    vp = (b @ a).T @ S % p
    data = [
        (a, u @ a, (up @ a.T).T),
        (c, v @ c, -w.inv(d) @ up @ a.T @ b.T),
        (b, (-w.inv(a.T) @ vp @ d @ c).T, -w.inv(a) @ v @ c @ d),
        (d, vp @ d, -w.inv(c) @ u @ a @ b),
    ]
    U = np.zeros((4, 3, 3, 3), int)
    for part, (k, g, h0) in zip(U, data):
        part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = k, g, h0.T
    assert w.mat(w.odd(U % p)).rank() == 26


def fiber(c, expected):
    assert c[-1].any()
    g = sp.Poly(0, x, modulus=p)
    for y in c.T:
        g = g.gcd(polynomial(y))
    assert g == sp.Poly(expected, x, modulus=p).monic()


def full(c, z, t, n):
    assert all(not jet(c, z, t, k).any() for k in range(n))
    assert w.mat(jet(c, z, t, n)).rank() == n + 1


def verify(m):
    for t in (0, 76):
        u, r = inputs(42, t)
        v = w.inv(u) @ W @ r % p
        assert det(u @ r) and (v[0, 1] == v[1, 0]) == (t == 76)
    g = m2(m)
    assert not g[-1].any()
    g = g[:-1]
    bad = (x - 11) * (x - 30)
    assert minor_gcd(g, 7, True) == sp.Poly(x**5 * bad**6, x, modulus=p)
    assert w.mat(g[-1]).rank() == 7
    poles = (x + 11) * (x + 30)
    fiber(g[0], poles * (x + 25) ** 2)
    for t in [71, 90]:
        full(g, 0, t, 1)
    full(g, 0, 76, 2)
    F = minors(m)
    for z in rr.roots:
        fiber(evaluate(F, z), (x + z) ** 5 if z in [11, 30] else 1)
        if z in [11, 30]:
            full(F, z, p - z, 5)
    for src, dst, u in [
        (ab, cd, m),
        (cd, ab, m.reshape(5, 5, 8, 8).transpose(0, 1, 3, 2).reshape(5, 5, 64)),
    ]:
        c = divide(coeffs(dst, u), D)
        assert minor_gcd(c, 9, True) == sp.Poly(x**8 * bad**10, x, modulus=p)
        fiber(c[0], poles * (x + 25) ** 3)
        fiber(c[-1], poles)
        for a in [c, c[::-1]]:
            for t in [71, 90]:
                full(a, 0, t, 1)
        full(c, 0, 76, 3)
        T = trcoeff(dst, u)
        for z in rr.roots:
            e = int(z in [11, 30])
            fiber(evaluate(c, z), (x + z) ** (4 * e))
            fiber(evaluate(T, z), (x + z) ** (2 * e))
            if e:
                full(c, z, p - z, 4)
                full(T, z, p - z, 2)
                rank26(src, dst, u, z, p - z)
    print(
        "PASS: both pencils of slices, endpoints, orders 1/2/3/4/5 and four node ranks 26."
    )


if __name__ == "__main__":
    rr.split()
    ab, cd, W = flags.ab, flags.cd, flags.W
    verify(make(42))
