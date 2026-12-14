"""Planar exceptional flags and inverse integrating factors, in characteristic zero."""

import sympy as sp

x, y, A, B = sp.symbols("x y A B")


def check_flag():
    s, d, K, P, U, L, T, H, J = sp.symbols("s d K P U L T H J")
    v = -U / s
    b = (4 * P + 5 * d * v - H) / 10
    w = 3 * b - d * v - P
    R = d * d + s * K
    a = L - 3 * b * v + v * w
    c = s * T + d * P - 2 * b * d - 2 * R * v + 4 * d * w
    u = x + v
    z = d * x + s * y + w
    p = -d * x * x - s * x * y + P * x + U * y + L
    q = K * x * x - 3 * d * x * y - 2 * s * y * y + T * x + H * y + J
    assert sp.cancel(a + 3 * b * u - u * z - p) == 0
    g = c * u + 2 * b * z + R * u * u - 2 * z * z - d * p - s * q
    f = 2 * b * c - a * R
    E = 2 * H - 3 * P
    F = 2 * E**2 * d - 5 * E * K * U + 5 * s * ((4 * P - H) * T + 5 * (J * d - K * L))
    G = (
        25 * K * U**2
        - 10 * E * U * d
        + s * ((3 * H - 2 * P) * (H + P) + 25 * (J * s + L * d + T * U))
    )
    assert sp.cancel(F - 25 * (f - d * g)) == sp.cancel(G + 25 * s * g) == 0
    assert (
        sp.expand(
            E * G
            + 5 * U * F
            - s
            * (
                (H + P) * (6 * (H + P) ** 2 - 25 * (H * P - U * T))
                + 25 * E * (J * s + L * d)
                + 125 * U * (J * d - K * L)
            )
        )
        == 0
    )


def inverse_matrix(p, q):
    def monomials(n):
        return [x**i * y ** (j - i) for j in range(n, -1, -1) for i in range(j + 1)]

    def column(h):
        poly = sp.Poly(
            p * h.diff(x) + q * h.diff(y) - (p.diff(x) + q.diff(y)) * h, x, y
        )
        return [poly.coeff_monomial(m) for m in monomials(5)]

    return sp.Matrix([column(m) for m in monomials(4)]).T


def nonlog():
    m = inverse_matrix(
        A + 3 * B * x - x * y, A * x + 2 * B * y + 2 * B * x * x - 2 * y * y
    )
    for mat, rows, expected in [
        (m, [0, 1, 2, 4, 5, 6, 8, 9, 11, 12, 13, 14, 15, 16, 18], -86400 * B**3),
        (
            m.subs({A: 1, B: 0}),
            [0, 1, 2, 4, 6, 8, 9, 10, 11, 12, 13, 15, 16, 18, 19],
            -7200,
        ),
    ]:
        assert sp.expand(mat[rows, :].det(method="domain-ge") - expected) == 0
    assert inverse_matrix(1 - x * x, 1 - 3 * x * y).rank() == 15


def logarithmic(name, p, q, l, F, m, n):
    r = p * l.diff(x) + q * l.diff(y)
    h = p * F.diff(x) + q * F.diff(y)
    assert sp.expand(m * r * F + n * h * l) == 0
    assert sp.expand(r * F + h * l - (p.diff(x) + q.diff(y)) * l * F) == 0
    assert inverse_matrix(p, q).rank() == (13 if (p, q) == (-x * y, -2 * y * y) else 14)
    omega = sp.Matrix([m * F * l.diff(u) + n * l * F.diff(u) for u in (x, y)])
    assert (
        sp.Matrix.hstack(
            sp.Matrix(
                [
                    sp.Poly(g, x, y).coeff_monomial(w)
                    for w in (1, x, y, x * x, x * y, y * y)
                    for g in omega
                ]
            ),
            sp.Matrix(
                [
                    sp.Poly(g, x, y).coeff_monomial(w)
                    for w in (1, x, y, x * x, x * y, y * y)
                    for g in (-q, p)
                ]
            ),
        ).rank()
        == 1
    )
    # Homogenize the horizontal form and compute its derivative.
    t = sp.Symbol("t")

    def hom(g):
        return sp.cancel(t**3 * g.subs({x: x / t, y: y / t}))

    u, v = hom(-q), hom(p)
    a = sp.cancel(-(x * u + y * v) / t)
    coeffs = (v.diff(x) - u.diff(y), a.diff(y) - v.diff(t), u.diff(t) - a.diff(x))
    assert (
        sp.Matrix(
            [
                [
                    sp.Poly(g, t, x, y).coeff_monomial(w)
                    for w in (t * t, t * x, t * y, x * x, x * y, y * y)
                ]
                for g in coeffs
            ]
        ).rank()
        == 3
    )
    print(name, p, q, "inverse", sp.factor(l * F))


def verify():
    check_flag()
    nonlog()
    for a, b in [(1, 1), (1, 0), (0, 1), (0, 0)]:
        logarithmic(
            "13",
            a + 3 * b * x - x * y,
            2 * b * y - 2 * y * y,
            y,
            3 * x * y - 3 * b * x - a,
            -3,
            2,
        )
        logarithmic(
            "12", a + b * y - x * x, -3 * x * y, y, x * x + 2 * b * y - a, -2, 3
        )
        if a or b:
            logarithmic(
                "23",
                -x * y,
                a * x + b * x * x - 2 * y * y,
                x,
                2 * a * x + 3 * b * x * x - 3 * y * y,
                -4,
                1,
            )
    logarithmic("23", -x * x, 1 - 3 * x * y, x, 4 * x * y - 1, -4, 1)
    for a, b in [(2, 3), (3, 2)]:
        logarithmic(
            "13" if a == 2 else "12",
            a * x,
            b * y + x * x,
            x,
            x * x + (b - 2 * a) * y,
            -b,
            a,
        )
    logarithmic("affine", 2 * x, 3 * y, x, y, -3, 2)


if __name__ == "__main__":
    verify()
