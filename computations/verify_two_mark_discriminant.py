"""Exact F_1009 restriction of the two-mark squared quartic discriminant."""

import numpy as np
from flint import nmod_poly
import verify_two_mark_dominance as w
from verify_two_mark_dominance import mat, inv, odd

p = 1009
I = np.eye(2, dtype=int)
A, B, C, D, u, L, M = np.array(
    [
        [[704, 943], [625, 548]],
        [[834, 111], [470, 864]],
        [[744, 385], [985, 958]],
        [[640, 389], [949, 586]],
        [[115, 928], [51, 8]],
        [[178, 981], [792, 235]],
        [[956, 80], [875, 847]],
    ],
    dtype=int,
)


def setup(A, B, C, D, u):
    J = (C @ D @ inv(C) @ inv(D) - (u @ A @ B % p) @ inv(A) @ inv(B) @ inv(u)) % p
    return J


def sample(E, A=A, B=B, C=C, D=D, u=u):
    J = setup(A, B, C, D, u)
    F = inv(u) @ E @ u % p
    R = E @ C @ D % p
    S = F @ A @ B % p
    Ep = R @ inv(D @ C) % p
    Fp = S.T @ inv(A.T @ B.T) % p
    assert np.trace(E @ J) % p == 0
    assert np.trace(Ep - Fp) % p == 0
    V = np.zeros((4, 3, 3, 3), dtype=int)
    v = inv(u) @ (I - E) % p
    V[0, 0, 1:, 1:], V[1, 0, 1:, 1:], V[2, 0, 1:, 1:], V[3, 0, 1:, 1:] = A, C, B, D
    V[0, 1:, 0, 1:] = u @ A % p
    V[1, 1:, 0, 1:] = v @ C % p
    V[3, 1:, 1:, 0] = (-inv(C) @ u @ A @ B).T % p
    V[2, 1:, 1:, 0] = (-inv(A) @ v @ C @ D).T % p

    def dt(x):
        W = np.array([[1, x], [0, 0]])
        up = (Ep @ W + W @ Fp - np.trace(Ep) * W) % p
        d = int(mat(up).det())
        if not d:
            return None
        vp = inv(up) @ (I - Ep) % p
        V[0, 1:, 1:, 0] = (up @ A.T) % p
        V[1, 1:, 1:, 0] = (-inv(D) @ up @ A.T @ B.T).T % p
        V[2, 1:, 0, 1:] = (-inv(A.T) @ vp @ D @ C).T % p
        V[3, 1:, 0, 1:] = vp @ D % p
        assert not np.any((Ep @ up - up @ Fp) % p)
        return int(mat(odd(V)).det()) * pow(d, 8, p) % p

    aa = []
    xx = []
    for x in range(30):
        t = dt(x)
        if t is None:
            continue
        aa.append(t)
        xx.append(x)
        if len(aa) == 17:
            break
    assert len(aa) == 17
    z = interp(xx, aa)
    return z


def interp(x, y):
    t = nmod_poly([0, 1], p)
    a = nmod_poly([1], p)
    b = nmod_poly([], p)
    for j, k in zip(x, y):
        b += a * ((int(k) - int(b(j))) * pow(int(a(j)), -1, p) % p)
        a *= t - int(j)
    return b


def quart(z):
    assert z
    t = nmod_poly([0, 1], p)
    assert z[0]
    h = z * pow(int(z[0]), -1, p)
    q = t**0
    for j in range(1, 5):
        q += t**j * ((int(h[j]) - int((q**4)[j])) * pow(4, -1, p) % p)
    assert q**4 == h
    a, b, c, d, e = [int(q[j]) for j in range(5)]
    U = (12 * a * e - 3 * b * d + c * c) % p
    T = (
        72 * a * c * e + 9 * b * c * d - 27 * a * d * d - 27 * b * b * e - 2 * c**3
    ) % p
    return (4 * U**3 - T**2) % p, int(z[0])


def disc(z):
    assert z
    d, h = quart(z)
    return d * d * h**3 % p


def verify():
    J = setup(A, B, C, D, u)
    assert J[0, 0] and mat(J).det()
    assert all(mat(m).det() for m in (A, B, C, D, u))
    x = list(range(97))
    values = [(L + t * M) % p for t in x]

    def poly(f):
        return interp(x[:3], [f(E) for E in values[:3]])

    K = C @ D @ inv(D @ C) % p
    factors = [
        poly(lambda E: mat(E).det()),
        poly(lambda E: mat(I - E @ K).det()),
        poly(lambda E: (E @ K)[1, 0]),
    ]
    assert [a.degree() for a in factors] == [2, 2, 1]
    P = interp(x, [disc(sample(E)) for E in values])
    assert P.degree() == 96
    base = factors[0] ** 6 * factors[1] ** 4 * factors[2] ** 24
    R, rem = divmod(P, base)
    assert not rem and R.degree() == 52 and R.gcd(base).degree() == 0
    H = R.gcd(R.derivative())
    assert H.degree() == 26 and H.gcd(H.derivative()).degree() == 0
    assert R == H**2 * int(R[52])
    print(
        "PASS F1009: degree 96, factors",
        factors,
        "residual square-free root degree",
        H.degree(),
    )


if __name__ == "__main__":
    w.p = p
    verify()
