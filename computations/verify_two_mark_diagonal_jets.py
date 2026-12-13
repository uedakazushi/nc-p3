"""Mixed diagonal coefficients by exact inverses on the two parity blocks."""

import numpy as np
import sympy as s
from verify_two_mark_spectral import e, f, k, t, z, ctx, polynomial, product

u, v, w, y = s.symbols("u v w y")


def build():
    A = s.Matrix([[u, 1], [t, u / k]])
    B = s.Matrix([[v, 1], [k * t + (k - 1) * u * v, k * v]])
    C = s.Matrix([[w, 1], [z, w / k]])
    D = s.Matrix([[y, 1], [k * z + (k - 1) * w * y, k * y]])
    E, W = s.diag(e, f), s.diag(e * k, f / k)
    assert (E * A * B - W * B * A).applyfunc(s.cancel) == s.zeros(2) and (
        E * C * D - W * D * C
    ).applyfunc(s.cancel) == s.zeros(2)
    v0 = s.eye(2) - E
    up = (B * A).inv().T
    vp = up.inv() * (s.eye(2) - W)
    data = [
        (A, A, (up * A.T).T),
        (C, v0 * C, -D.inv() * up * A.T * B.T),
        (B, (-A.T.inv() * vp * D * C).T, -A.inv() * v0 * C * D),
        (D, vp * D, -C.inv() * A * B),
    ]
    j = s.symbols("x:32")

    def blocks(i):
        a, g, h = data[i]
        res = [s.diag(0, a)]
        for n in range(2):
            m = s.zeros(3)
            m[0, 1:], m[1:, 0] = g[n, :], h[:, n]
            m[1:, 1:] = s.Matrix(2, 2, j[i * 8 + n * 4 : i * 8 + n * 4 + 4])
            res.append(m)
        return res

    G, Q, F, P = map(blocks, range(4))
    S = []
    for a, b, c, d in product(range(3), repeat=4):
        if [a, b, c, d].count(0) == 1:
            S.append(
                (G[a] * F[c] - F[c] * G[a])[b, d] + (Q[b] * P[d] - P[d] * Q[b])[a, c]
            )
    return s.Matrix(S).jacobian(j)


def arr(M):
    return [[polynomial(v) for v in row] for row in M.tolist()]


def invert(U):
    n = len(U)
    m = [row + [ctx.constant(int(i == j)) for j in range(n)] for i, row in enumerate(U)]
    last = ctx.constant(1)
    cols = list(range(n))
    for i in range(n):
        _, l, h = min(
            (len(m[j][h]), j, h) for j in range(i, n) for h in range(i, n) if m[j][h]
        )
        if i != h:
            for row in m:
                row[i], row[h] = row[h], row[i]
            cols[i], cols[h] = cols[h], cols[i]
        if i != l:
            m[l], m[i] = m[i], m[l]
        for a in range(i + 1, n):
            for b in range(i + 1, 2 * n):
                m[a][b] = (m[a][b] * m[i][i] - m[a][i] * m[i][b]) / last
        last = m[i][i]

    P = [None] * n
    for i in reversed(range(n)):
        P[cols[i]] = [
            (last * m[i][j] - sum(m[i][k] * P[cols[k]][j - n] for k in range(i + 1, n)))
            / m[i][i]
            for j in range(n, 2 * n)
        ]
    return P, last


def mul(P, A):
    return [
        [sum(a * b for a, b in zip(row, col) if a and b) for col in zip(*A)]
        for row in P
    ]


def trace(P, A):
    return sum(P[i][j] * A[j][i] for i in range(32) for j in range(32))


def groups(M0):
    rows = set([0])
    cols = set()
    for _ in range(40):
        cols.update(j for i, j in M0.todok() if i in rows)
        rows.update(i for i, j in M0.todok() if j in cols)
    return [
        (sorted(rows), sorted(cols)),
        (sorted(set(range(32)) - rows), sorted(set(range(32)) - cols)),
    ]


def getinv(M0):
    a, b, c, h = e * k - 1, k * (1 - e), k * (1 - f), k * k * (f - k)
    S0 = (a + b * t + c * z + h * t * z) * (a + k * b * t + k * c * z + h * t * z)
    d = polynomial(S0**2 * t**6 * z**6 * k**10 * e**2 * f**2)
    P = [[ctx.constant(0) for _ in range(32)] for _ in range(32)]
    for r, l in groups(M0):
        U, v = invert(arr(M0.extract(r, l)))
        assert len(r) == len(l) == 16
        for i, j in np.ndindex(len(r), len(r)):
            P[l[i]][r[j]] = U[i][j] * d / v
    assert mul(P, arr(M0)) == [[d * int(i == j) for j in range(32)] for i in range(32)]
    return P, d, S0


def compute():
    M = build()
    sub = {g: 0 for g in [u, v, w, y]}

    def pol(V):
        return V.applyfunc(lambda x: s.cancel(k * t * z * x))

    P, d, S0 = getinv(pol(M.subs(sub)))

    def ar(V):
        return arr(pol((V * k * t * z).subs(sub)))

    d = d * polynomial(k * t * z)
    U = {g: mul(P, ar(M.diff(g))) for g in sub}
    assert all(sum(U[g][i][i] for i in range(32)) == 0 for g in sub)
    res = {}
    for l, r in [(u, w), (u, y), (v, w), (v, y), (w, y), (u, v)]:
        J = d * trace(P, ar(M.diff(l).diff(r))) - trace(U[l], U[r])
        if (l, r) == (u, v):
            J = J - polynomial(2 * (k - 1)) * d * d / polynomial(k * t)
        if l == w:
            J = J - polynomial(2 * (k - 1)) * d * d / polynomial(k * z)
        q = J * polynomial(S0) / (4 * d * d)
        res[str(l) + str(r)] = s.Poly.from_dict(q.to_dict(), (e, f, k, t, z)).as_expr()
    return res


def verify(data):
    a, b, c, h = e * k - 1, k * (1 - e), k * (1 - f), k * k * (f - k)
    S0 = s.expand(
        (a + b * t + c * z + h * t * z) * (a + k * b * t + k * c * z + h * t * z)
    )
    minor = s.Matrix(2, 2, lambda i, j: S0.coeff(t, i).coeff(z, j)).det()
    factor = 2 * a * h - (k**2 + 1) * b * c
    assert s.expand(minor - a**2 * factor) == 0
    assert s.expand(factor.subs({e: 0, f: 0}) + k**2 * (k - 1) ** 2) == 0
    p = s.cancel(data["wy"].subs(z, 0) / (k - 1))
    H = s.Matrix(
        [[p, -S0.coeff(z, 0) / k], [S0.coeff(z, 2) / k, p - S0.coeff(z, 1) / k]]
    )
    m = (e - 1) * (f - 1) * (f - k) * a
    assert s.cancel(H.det() - k**2 * t**2 * m * (k - 1) ** 2) == 0
    assert s.cancel(H.trace().subs(t, 0) - (k - 1) * (f - 1) * a) == 0
    assert s.cancel(H.trace() ** 2 - 4 * H.det()) != 0
    p1 = s.cancel(data["uv"].subs(t, 0) / (k - 1))
    H1 = s.Matrix(
        [[p1, -S0.coeff(t, 0) / k], [S0.coeff(t, 2) / k, p1 - S0.coeff(t, 1) / k]]
    )
    assert s.cancel(H1.det() - k**2 * z**2 * m * (k - 1) ** 2) == 0
    tr = (k - 1) * ((e - 1) * a + k**2 * z**2 * (f - 1) * (f - k))
    assert s.cancel(H1.trace() - tr) == 0
    for g in ["u", "v"]:
        U = data[g + "w"]
        V = data[g + "y"]
        assert all(s.degree(B, z) <= 1 and s.degree(B, t) <= 1 for B in [U, V])
        Y = s.Matrix([[U.coeff(z, 1) / k, -U.coeff(z, 0) / k]])
        X = s.Matrix([V.coeff(z, i) / (1 - k) for i in [0, 1]])
        j = int(g == "v")
        R = (f * k**j * t - f - k ** (j + 1) * t + 1) * (
            e * k ** (j + 1) * t - e * k - k ** (j + 1) * t + 1
        )
        factor = [(f - k) * a, (e - 1) * (f - 1)]
        assert (
            s.cancel(X.row_join(H * X).det() + k ** (3 + j) * t * m * factor[j] * R)
            == 0
        )
        assert (
            s.cancel(
                Y.col_join(Y * H).det()
                - k ** (1 - j) * t * m * factor[1 - j] * (k - 1) ** 2 * R
            )
            == 0
        )
        q = s.cancel((Y * (H - H.trace() * s.eye(2)))[1])
        assert (
            q.subs(t, 0) == 0
            and s.cancel(q.diff(t).subs(t, 0) - (-1) ** (j + 1) * m * (k - 1) * a) == 0
        )
    L = s.Matrix([[data[g + h].subs({t: 0, z: 0}) for h in "wy"] for g in "uv"])
    assert (
        L - a * s.Matrix([[-b * c / k, a * h / k**2], [a * h / k**2, -b * c / k]])
    ).applyfunc(s.cancel) == s.zeros(2)
    print(
        "PASS: inverse, six mixed coefficients, two flag lines and polar initial terms."
    )


if __name__ == "__main__":
    verify(compute())
