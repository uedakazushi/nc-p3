"""Fixed length two on a tacnode. Exact computations with assertions enabled."""

from quartic_plane_test import plane_check
from sympy import symbols, S, Matrix, expand, kronecker_product, factor, cancel
from itertools import product
import sympy as sy

assert __debug__


def equations(q, t, b, r, swap, g=0):
    # branches [1+q_i*t, t,t^2,±t^2] -> [1+(b+q_j*r)t+(b^2+...) t^2,...]
    x = symbols("x")
    rows = []
    for i in [1, -1]:
        B = (1 + b * x) if i == -1 else (1 + g * x)
        v = [1 + (q * x if i == -1 else 0), x, x * x, i * x * x]
        j = i * swap
        w = [
            B**2 + (t * r * x * B if j == -1 else 0),
            r * x * B,
            r * r * x * x,
            j * r * r * x * x,
        ]
        H = [expand(z * h) for z in v for h in w]
        rows.extend([[f.coeff(x, k) for f in H] for k in range(5)])
    return Matrix(rows)


def system(D, u, r, swap):
    M = [
        Matrix.hstack(*equations(j * D, (j + 1) * D, 0, 1, 1).nullspace())
        for j in range(3)
    ]
    T = kronecker_product(M[0], M[2])
    P = T[[64 * (i % 4) + i // 4 for i in range(256)], :]
    K = Matrix.hstack(
        *(kronecker_product(equations(D, 2 * D, 0, 1, 1), sy.eye(16)) * P).nullspace()
    )
    B = (
        kronecker_product(sy.eye(16), equations(3 * D, 0, 2 * D + u, r, swap, u))
        * P
        * K
    )
    return T * K, B, K, M[0]


for r, g in [(1, 1), (sy.I, 0)]:
    Q, B, K, F = system(0, g, r, -1)
    W = Matrix.hstack(*B.nullspace())
    assert W.cols == 2
    a, b = symbols("a b")
    L = Matrix(8, 8, K * W * Matrix([a, b]))
    H = F * L
    if r == 1:
        assert H[3, :].is_zero_matrix
    else:
        assert H[1, :].subs(a, 0).is_zero_matrix and H[3, :].subs(b, 0).is_zero_matrix
        assert any(
            expand(
                L.minor_submatrix(j, k).det(method="domain-ge")
                - (1 - sy.I) * a**3 * b**4
            )
            == 0
            for j, k in product(range(8), repeat=2)
        )
print("exchanged conics")
u = symbols("u")
Q, B, K, F = system(1, u, 1, 1)
assert B.shape == (160, 16)
R = B.subs(u, 1)
I = R.T.rref()[1]
J = R.rref()[1]
assert (
    len(I) == len(J) == 11
    and factor(B.extract(I, J).det(method="domain-ge")) == 32768 * u
)
W = Matrix.hstack(*B.nullspace())
ix = [22, 27, 42, 170, 171]
W = (W * (Q * W)[ix, :].inv()).applyfunc(cancel)
assert all(f.as_numer_denom()[1].is_number for f in W)
assert (B * W).applyfunc(expand).is_zero_matrix and Q[ix, :] * W == sy.eye(5)
T = Q * W
a, b, c, d, e = symbols("a:e")
A = Matrix(8, 8, K * W * Matrix([a, b, c, d, e]))
P = F * A
H = a * b + a * c - b * b
L = a * b - 7 * a * c - 8 * a * d - b * b + 8 * b * c - 16 * c * c
assert P.extract([1, 3], [0, 1, 2, 4, 5, 7]).is_zero_matrix
assert expand(P.extract([1, 3], [3, 6]).det() - H) == 0
assert expand(4 * A.det(method="domain-ge") - H**3 * L) == 0
Y = sy.hessian(L, (a, b, c, d))
p = Matrix([0, 4, 1, -sy.Rational(3, 8), e])
assert Y.rank() == 3 and (Y * p[:4, :]).is_zero_matrix
print("preserved conics: determinant and gradient PASS")
C = T * p
V = Matrix(16, 16, C)
Z = Matrix(16, 16, lambda i, j: C[64 * (j % 4) + 4 * i + j // 4])
I = [1, 2, 3, 6, 7, 11]


def frame(Y):
    N = Y[:, I]
    assert factor(N[I, :].det(method="domain-ge")) == -4096

    return (N * N[I, :].inv()).applyfunc(factor)


def U(j):
    G = sy.S.Half
    b = G * G + j * G
    return Matrix(
        [[1, 0, b / 2, -b / 2], [0, 1, G / 2, -G / 2], [0, 0, 1, 0], [0, 0, 0, 1]]
    )


plane_check(V, Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, -1]]))
L = [frame(M) for M in [V, Z, V.T]]
for j in range(2):
    R = kronecker_product(U(j), U(j + 1)).T * L[j]
    assert (R - L[j + 1] * R[I, :]).applyfunc(expand).is_zero_matrix
print("two transported edges PASS")

# Preserved, fixed length three, nontrivial semisimple multiplier.
r = symbols("r")
Q, B, K, F = system(0, 0, r, 1)
I, J = B.subs(r, 2).T.rref()[1], B.subs(r, 2).rref()[1]
assert len(I) == len(J) == 13
assert (
    factor(B.extract(I, J).det(method="domain-ge"))
    == 1024 * r**19 * (r - 1) ** 2 * (r + 1) ** 3
)
W = Matrix.hstack(*B.nullspace())
assert W.cols == 3 and (B * W).applyfunc(expand).is_zero_matrix
assert all(f.as_numer_denom()[1].is_number for f in W)
assert all(list(sy.eye(3).row(i)) in W.tolist() for i in range(3))
assert (
    (F * Matrix(8, 8, K * W * Matrix([a, b, c])))[3, :].applyfunc(expand).is_zero_matrix
)
print("fixed length three PASS")

# Equal parabolic parameters on the two preserved branches.
Q, B, K, F = system(0, 1, 1, 1)
W = Matrix.hstack(*B.nullspace())
assert W.cols == 5
A = Matrix(8, 8, K * W * Matrix([a, b, c, d, e]))
H = F * A
h = a * c + b * b
assert H.extract([1, 3], [0, 1, 2, 4, 5, 7]).is_zero_matrix
assert expand(H.extract([1, 3], [3, 6]).det() + h) == 0
assert expand(A.det(method="domain-ge") - 2 * h**3 * (a * e + 2 * c * c)) == 0
C = Q * W * Matrix([0, 1, 0, d, 0])
X = Matrix(16, 16, C)
Y = Matrix(16, 16, lambda i, j: C[64 * (j % 4) + 4 * i + j // 4])
assert X.row_join(Y).rank() == Y.row_join(X.T).rank() == 6
plane_check(X, 3)
print("equal parabolic parameters PASS")
