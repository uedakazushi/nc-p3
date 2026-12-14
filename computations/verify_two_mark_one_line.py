"""Exact two-mark matrices for S=cB and for the common eigenline pencil."""

from itertools import product
from sympy import Matrix, Rational, cancel, diag, eye, symbols, zeros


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
    return odd_matrix(A, B, C, D, R, S, g, h, i, j, k, l, f, m).rank()


def odd_matrix(A, B, C, D, R, S, g, h, i, j, k, l, f, m):
    for residual in (R - C * D - g * i, R - D * C - h.T * f.T,
                     S - A * B - j * m, S - B * A - k.T * l.T,
                     B * h + k.T * D.T, A * i + j * D,
                     f * A + C.T * l.T, g * B + C * m):
        assert all(cancel(value) == 0 for value in residual)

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
    return odd


def pencil(A, product_ab, S, rho, support):
    B = A.inv() * product_ab
    C = D = Matrix([[0, 1], [1, 0]])
    F, Y = S * product_ab.inv(), S * (B * A).inv()
    assert A * B != B * A and S != S[0, 0] * eye(2)

    def frame(U):
        return Matrix.hstack(*[(U - e * eye(2)).nullspace()[0] for e in (rho, 1)])

    P, Q = frame(F), frame(Y.T)
    assert (P.inv() * C * P)[0, 1] != 0
    left, right = P.inv() * product_ab * P, Q.inv() * (B * A).T * Q
    assert left[1, 0] == right[1, 0] == 0 and left.diagonal() == right.diagonal()
    alpha, beta = left[0, 1], right[0, 1]
    assert (bool(alpha), bool(beta)) == support

    t = symbols("t")
    r = P * diag(1, t) * Q.inv()
    v = eye(2) - F
    s = Q * diag(1 - rho, 0) * P.inv()
    assert (r * s - v).expand() == (s * r - eye(2) + Y.T).expand() == zeros(2)
    g, j = A, v * C
    m, i = -C.inv() * A * B, -A.inv() * j * D
    h, l = B.inv() * r.T, (B * A).T * s * D
    f, k = -C.T * l.T * A.inv(), -D.inv() * r
    assert (k * l - m * j).expand() == zeros(2)
    M = odd_matrix(A, B, C, D, F * C * D, S, g, h, i, j, k, l, f, m)
    assert M.diff(t).rank() == 8
    coefficient = cancel(M.det(method="domain-ge") / (alpha * t - beta)**8)
    assert coefficient.is_Rational and coefficient != 0
    if alpha and beta:
        assert M.subs(t, beta / alpha).rank() == 24


def check_pencils():
    both = (True, True)
    swap = Matrix([[0, 1], [1, 0]])
    for A, support in [(Matrix([[1, 1], [1, 2]]), both),
                       (Matrix([[1, 0], [1, 1]]), (False, True)),
                       (Matrix([[1, 1], [0, 1]]), (True, False))]:
        pencil(A, diag(2, 3), Matrix([[10, 7*A[0, 1]], [0, 3]]), 5, support)
    pencil(swap, Matrix([[2, 1], [0, 2]]), diag(10, 2), 5, both)
    pencil(swap, diag(2, 3), Matrix([[3, 1], [0, 3]]), Rational(3, 2), both)
    print("PASS: five exact column pencils over Q[t], including zero coefficients and Jordan blocks")


def verify():
    check_rank(diag(2, 3), Matrix([[1, 1], [1, 2]]), Matrix([[2, 2], [2, 1]]))
    D = Matrix([[2, 1], [1, 1]])
    check_rank(diag(1, 2), D, D + diag(0, Rational(-5, 6)))
    check_pencils()
    print("PASS: both rational inputs have rank-one products and odd rank 24")


if __name__ == "__main__":
    verify()
