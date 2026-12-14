"""Trisecants with S=cB. Exact rational node factors and odd matrix."""

from itertools import product
from sympy import Matrix, Rational, diag, eye, zeros


def node(P, Q):
    P, Q = eye(2) - P, eye(2) - Q
    assert P.rank() == Q.rank() == 1 and P.trace() == Q.trace() != 0
    a, b = next((i, j) for i, j in product(range(2), repeat=2) if P[i, j])
    c, d = next((i, j) for i, j in product(range(2), repeat=2) if Q[i, j])
    x = P[:, b] * Q[c, :]
    y = Q[:, d] * P[a, :] / (P[a, b] * Q[c, d] * P.trace())
    assert x * y == P and y * x == Q
    return x, y


def check_rank(C, D, R):
    A, B = diag(1, -3), Matrix([[2, 1], [1, 1]])
    S = B
    assert R.det() / (C * D).det() == S.det() / (A * B).det() == Rational(-1, 3)
    assert C * D != D * C
    u, v = node(R * (C * D).inv(), S * (A * B).inv())
    r, s = node(R * (D * C).inv(), (S * (B * A).inv()).T)
    g, j = u * A, v * C
    m, i = -C.inv() * g * B, -A.inv() * j * D
    h, l = B.inv() * r.T, (B * A).T * s * D
    f, k = -C.T * l.T * A.inv(), -D.inv() * r
    assert odd_rank(A, B, C, D, R, S, g, h, i, j, k, l, f, m) == 24


def odd_rank(A, B, C, D, R, S, g, h, i, j, k, l, f, m):
    assert all(M.rank() == 1 for M in (g, h, j, k, f, i, l, m))
    assert R == C * D + g * i == D * C + h.T * f.T
    assert S == A * B + j * m == B * A + k.T * l.T
    assert B * h + k.T * D.T == zeros(2)
    assert A * i + j * D == f * A + C.T * l.T == g * B + C * m == zeros(2)

    def column(n):
        X, Y, Z, T = [[zeros(2), zeros(2)] for _ in range(4)]
        (X, Y, Z, T)[n // 8][n // 4 % 2][n // 2 % 2, n % 2] = 1
        rows = []
        for a, b, c in product(range(2), repeat=3):
            rows.extend([
                (A * Z[b] - Z[b] * A)[a, c] + (j * T[c])[a, b] - (l * Y[a])[c, b],
                (C * T[c] - T[c] * C)[a, b] + (g * Z[b])[a, c] - (f * X[a])[b, c],
                (X[a] * B - B * X[a])[b, c] + (Y[b] * m)[a, c] - (T[c] * k)[a, b],
                (Y[b] * D - D * Y[b])[a, c] + (X[a] * i)[b, c] - (Z[c] * h)[b, a],
            ])
        return Matrix(rows)

    odd = Matrix.hstack(*(column(n) for n in range(32)))
    return odd.rank()


def verify():
    check_rank(diag(2, 3), Matrix([[1, 1], [1, 2]]), Matrix([[2, 2], [2, 1]]))
    D = Matrix([[2, 1], [1, 1]])
    check_rank(diag(1, 2), D, D + diag(0, Rational(-5, 6)))
    print("PASS: both rational inputs have rank-one products and odd rank 24")


if __name__ == "__main__":
    verify()
