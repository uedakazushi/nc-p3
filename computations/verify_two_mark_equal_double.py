"""Exact determinant pencils for every nonzero common double root."""

import sympy as s
from itertools import product
from flint import fmpz_mat

e, t = s.symbols("e t")
I = s.eye(2)
N = s.Matrix([[0, 1], [0, 0]])


def flag(k, z):
    K = (I - N) * (I + k * N.T)
    C = s.Matrix([[2, 1], [k * (4 + z), 3 + z]])
    J = K.inv() * C
    D = J + C - C.trace() * I

    assert C * D == K * D * C and C.det() * D.det()
    return C, D


def inp(z, shared=False):
    A, B = flag(2, 0)
    C, D = flag(1, z)
    E = e * (I + N)
    W = e * (I + N.T)
    R = s.Matrix([[0, 2], [1, 0]])
    if shared:
        C, D = s.Matrix([[2, 1 + z], [0, 3]]), s.Matrix([[1, -3], [0, 1]])
        W = e * (I + 2 * N)
        R = I
    assert (
        E * C * D == W * D * C
        and E * A * B == e * (I + 2 * N.T) * B * A
        and W * R == R * e * (I + 2 * N)
    )
    u = I + t * N
    v = u.inv() * (I - E)
    up = R * (B * A).inv().T
    vp = up.inv() * (I - W)
    data = [
        (A, u * A, (up * A.T).T),
        (C, v * C, -D.inv() * up * A.T * B.T),
        (B, (-A.T.inv() * vp * D * C).T, -A.inv() * v * C * D),
        (D, vp * D, -C.inv() * u * A * B),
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
    M = s.Matrix(S).jacobian(j).applyfunc(s.expand)
    L = s.ilcm(*[x.q for a in M for x in s.Poly(a, t, e).coeffs()])
    S0 = [
        (M * L).applyfunc(lambda x: s.Poly(x, t, e).nth(i, j))
        for i, j in product(range(2), repeat=2)
    ]
    assert M * L == S0[0] + e * S0[1] + t * S0[2] + t * e * S0[3]
    a, b, c, d = [fmpz_mat(32, 32, list(map(int, h))) for h in S0]
    V = s.Matrix([[i**j for j in range(17)] for i in range(17)]).inv()
    H = (
        V
        * s.Matrix(
            17,
            17,
            lambda i, j: int((a + int(j) * b + int(i) * c + int(i * j) * d).det()),
        )
        * V.T
    )
    J = s.Poly(
        sum(t**i * e**j * H[i, j] for i, j in product(range(17), repeat=2)), t, e
    )
    factors = s.factor_list(J)[1]
    assert J and all(n % 4 == 0 for x, n in factors)
    Q = s.prod(x.as_expr() ** (n // 4) for x, n in factors)
    assert J.monic() == s.Poly(Q**4, t, e).monic()
    return s.expand(Q)


def verify():
    P, Q = inp(0), inp(1)
    assert P.coeff(t, 4) == s.expand(1600 * e * (e - 1) ** 2)
    assert Q.coeff(t, 4) == s.expand(800 * e * (e - 1) ** 2)
    assert s.Poly(
        s.gcd(s.discriminant(P, t), s.discriminant(Q, t)), e
    ).monic().as_expr() == s.expand(e * (e - 1) ** 4)
    assert s.expand(P.subs(e, 1) - 80 * (4 * t - 7) * (5 * t - 6)) == 0
    P = inp(0, True)
    assert (
        s.expand(
            P
            - (e - 1) ** 2
            * (
                57 * t * t * (e - 1) ** 2
                + (-313 * e**2 + 599 * e - 326) * t
                + 410 * e**2
                - 714 * e
                + 424
            )
        )
        == 0
    )
    assert s.discriminant(P, t) != 0
    print(
        "PASS: two quartic discriminants, specialization at one and the shared-line quadratic."
    )


if __name__ == "__main__":
    verify()
