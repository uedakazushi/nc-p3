"""Additive Picard quartics. SymPy 1.14, char 0, exact polynomial identities."""

from quartic_plane_test import plane_check
from sympy import (
    Matrix,
    symbols,
    expand,
    cancel,
    factor,
    kronecker_product,
    eye,
    S,
    hessian,
)

assert __debug__


# m = 0 cusp, 1 ordinary triple, 2 ribbon. q_0=0 and q_j=jD.
def system(m, D, r=1, u=0, opposite=False):
    def edge(j):
        q = j * D
        p = (j + 1) * D if j < 3 else 0
        R = 1 if j < 3 else r
        x = symbols("x")
        rows = []

        def add(v, w, n):
            H = [expand(z * y) for z in v for y in w]
            rows.extend([[f.coeff(x, k) for f in H] for k in range(n + 1)])

        if m == 0:
            B = 1 + (D * x if j == 3 else 0)
            y = R * x
            add(
                [1 + q * x, x**2, x**3, x**4],
                [B**4 + p * y * B**3, y**2 * B**2, y**3 * B, y**4],
                8,
            )
        if m == 1:
            B = 1 + ((2 * D + (0 if opposite else u)) * x if j == 3 else 0)
            y = R * x
            add([1 + q * x, x, x, x * x], [B**2 + p * y * B, y * B, y * B, y * y], 4)
            for i in [0, 1]:
                k = 1 - i if j == 3 else i
                add(
                    [1, i * x, (1 - i) * x, 0],
                    [
                        1 + ((2 * i - 1 if opposite else 1) * u * x if j == 3 else 0),
                        k * y,
                        (1 - k) * y,
                        0,
                    ],
                    2,
                )
        if m == 2:
            # base map x->R*x/B, nil u * R * eps/B^2, shift 4D eps
            E = symbols("E")
            B = 1 + (x if j == 3 and r == 1 else 0)
            L = u if j == 3 else 1
            G = 4 * D if j == 3 else p
            y = R * x
            v = [1, x + q * E, x * x + 2 * q * x * E, E]
            w = [B * B, B * y + G * R * E, y * y + 2 * G * R * y * E / B, L * R * E]
            # clear denominators
            H = [expand(cancel(z * h * B)) for z in v for h in w]
            for l in [0, 1]:
                rows.extend([[f.coeff(E, l).coeff(x, k) for f in H] for k in range(6)])
        return Matrix(rows)

    M = [Matrix.hstack(*edge(j).nullspace()) for j in range(3)]
    assert all(mj.shape == (16, 8) for mj in M)
    T = kronecker_product(M[0], M[2])
    P = T[[64 * (i % 4) + i // 4 for i in range(256)], :]
    K = Matrix.hstack(*(kronecker_product(edge(1), eye(16)) * P).nullspace())
    B = kronecker_product(eye(16), edge(3)) * P * K
    assert K.shape == (64, 16)
    return T * K, B, K, M[0]


def cuts(C):
    V = Matrix(16, 16, C)
    Z = Matrix(16, 16, lambda i, j: C[64 * (j % 4) + 4 * i + j // 4])
    return [V, Z, V.T, Z.T]


def U(j, g=S(1) / 4):
    x = symbols("x")
    B = 1 + g * x
    return Matrix(
        [
            [expand(f).coeff(x, i) for i in [0, 2, 3, 4]]
            for f in [B**4 + j * x * B**3, x * x * B**2, x**3 * B, x**4]
        ]
    )


r, u, a, b, c, d, e = symbols("r u a b c d e")


def kernel(args, n, minors):
    Q, B, K, F = system(*args)
    for (x, y), value in minors:
        # specialization selects indices only. Determinant is checked symbolically.
        Z = B.subs({r: x, u: y})
        I, J = Z.T.rref()[1], Z.rref()[1]
        assert len(I) == len(J) == 16 - n
        assert expand(B.extract(I, J).det(method="domain-ge") - value) == 0
    W = Matrix.hstack(*B.nullspace())
    assert W.cols == n and (B * W).applyfunc(expand).is_zero_matrix
    assert all(f.as_numer_denom()[1].is_number for f in W)
    for i in range(n):
        assert list(eye(n).row(i)) in W.tolist()
    P = Matrix([a, b, c, d, e][:n])
    A = Matrix(8, 8, K * W * P)
    return Q * W * P, A, (F * A).applyfunc(expand)


def rank(M):
    return M.to_DM().to_field().rank()


# Reduced curves
for args, minor, row in [
    ((0, 0, r, 0), -(r**38) * (r - 1) ** 2 * (r + 1) ** 3 * (r**2 + r + 1), 2),
    ((1, 0, r, 0), r**18 * (r + 1) ** 2, 1),
    ((1, 1, 1, u), -1, 1),
    ((1, 0, 1, 1), None, 1),
]:
    C, A, H = kernel(args, 2, [((3, 5), minor)] if minor is not None else [])
    assert H[row, :].is_zero_matrix
for D, target, L in [
    (0, [0, 1, 0, 0], a * d - c * c),
    (
        1,
        [-1, 16, 11, 3],
        2 * a * b
        - 10 * a * c
        + 26 * a * d
        - 2 * b * c
        + 8 * b * d
        + c * c
        - 17 * d * d,
    ),
]:
    C, A, H = kernel((0, D, 1, 0), 4, [])
    assert H[1:3, :6].is_zero_matrix
    h = H[1:3, 6:].det()
    assert expand(A.det(method="domain-ge") - (-1 if D else -4) * h**3 * L) == 0
    Y = hessian(L, (a, b, c, d))
    assert Y.rank() == 3 and (Y * Matrix(target)).is_zero_matrix
    V = cuts(C.subs(dict(zip([a, b, c, d], target))))
    weights = [-4, 0, 1, 2]
    for cut in V[:3]:
        frame = cut.T.rref()[0][:6, :]
        for row, (i, j) in zip(frame.tolist(), [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]):
            assert row[4*i+j] == 1 and row[4*j+i] == -1
            for k, coeff in enumerate(row):
                if coeff and k not in (4*i+j, 4*j+i):
                    assert weights[k//4] + weights[k%4] > weights[i] + weights[j]
    for i in range(2):
        R = kronecker_product(U(i * D, D * S(1) / 4), U((i + 1) * D, D * S(1) / 4)).T
        assert rank(V[i]) == rank(V[i + 1]) == rank((R * V[i]).row_join(V[i + 1])) == 6
print("cusp and ordinary triple PASS")
# Ribbon, nontrivial normal scalar
for R, minors in [
    (
        r,
        [
            ((3, -3), -(r**16) * (r - u) * (u - 1) ** 3 * (u + 1) ** 4 * (r * u - 1)),
            (
                (3, -1),
                -(r**15)
                * u
                * (r - u)
                * (r + u) ** 2
                * (u - 1) ** 3
                * (r * u - 1)
                * (r * u + 1),
            ),
        ],
    ),
    (
        1,
        [
            ((3, 2), -((u - 1) ** 5) * (u + 1) ** 4),
            ((3, -1), u**2 * (u - 1) ** 5 * (u + 2)),
        ],
    ),
]:
    C, A, H = kernel((2, 0, R, u), 2, minors)
    assert H[3, :].is_zero_matrix
print("nontrivial scalar PASS")
for D in [0, 1]:
    C, A, H = kernel((2, D, r, 1), 5, [((-1, 1), 8 * r**12 * (r - 1) ** 2)])
    h = a * b - b * c - c * c if D else a * c + b * b
    l = a + D * (b + c)
    f = l * d - 2 * c * (b + c if D else b)
    I, J = [0, 3, 4, 6], [1, 2, 5, 7]
    assert A.extract(I, J).is_zero_matrix and A.extract(J, I).is_zero_matrix
    assert expand(A.extract(I, I).det() - r**2 * h**2) == 0
    assert H.extract([1, 3], [0, 1, 2, 4, 5, 7]).is_zero_matrix
    assert expand(H.extract([1, 3], [3, 6]).det() ** 2 - r**4 * h**2) == 0
    V = A.extract(J, J)
    assert expand(V[:3, :3].det() - (-1) ** D * r * (r + 1) * l * h) == 0
    M = V.subs(a, -D * (b + c))
    assert expand(M.minor_submatrix(0, 3).det() - 2 * r * c * (b + D * c) ** 2) == 0
    assert expand(M.subs(c, 0).minor_submatrix(0, 0).det() + b * b * e) == 0
    N = V.subs(r, -1)
    assert expand(N.det() - f * f) == 0
    for i, x in [(0, b + D * c), (2, a)]:
        z = N.minor_submatrix(i, i).det()
        assert (
            expand(z.subs(e, 0) - (d * f if i == 0 else (d - 2 * c) * f if D else 0))
            == 0
        )
        assert expand(z.diff(e) + x * x) == 0
    # Two cuts on a dense chart of the irreducible quadric
    V0, Z0 = cuts(C.subs({r: -1, e: 0, d: d - f / l}).applyfunc(cancel))[:2]
    assert rank(V0) == rank(Z0) == 6
    # Exceptional linear family, two consecutive transports
    X, Y, Z = cuts(C.subs({a: -D * b, c: 0, e: 0}))[:3]
    assert rank(X.row_join(Y)) == rank(Y.row_join(Z)) == 6
    plane_check(X, 3)
    # Actual AS anchor at the intersection
    R = Matrix.zeros(16, 6)
    for j, pairs in enumerate(
        [
            [(1, 1), (4, -1), (12, -D)],
            [(2, 1), (8, 1), (5, -2)],
            [(3, 1), (12, -1)],
            [(6, 1), (9, -1), (14, -D)],
            [(7, 1), (13, -1)],
            [(11, 1), (14, -1)],
        ]
    ):
        for i, t in pairs:
            R[i, j] = t
    for M in (X, Y, Z):
        P = M.subs({r: -1, b: 1, d: 0})
        assert P.rank() == P.row_join(R).rank() == 6
    print("ribbon D =", D, "PASS")

# Fixed length three
from sympy import sqrt, simplify

rho = (-1 + sqrt(-3)) / 2
C, A, H = kernel((0, 0, rho, 0), 3, [])
assert H[2, :].subs(b, 0).is_zero_matrix
assert simplify(A.det(method="domain-ge") - a * b**2 * c * (3 * a**3 * c - b**4)) == 0
V = cuts(C.subs({a: 0, b: 1, c: 0}).applyfunc(simplify))[0]
assert (
    Matrix(
        [list(V[4 * i + j, :] + V[4 * j + i, :]) for i in range(4) for j in range(4)]
    )
    .applyfunc(simplify)
    .rank()
    == 1
)
C, A, H = kernel((1, 0, -1, 1, True), 3, [])
assert H[1, :].is_zero_matrix
C, A, H = kernel((2, 0, r, r), 3, [((2, 1), 4 * r**17 * (r - 1) ** 4 * (r + 1) ** 3)])
assert H[3, :].is_zero_matrix
C, A, H = kernel((2, 1, 1, 1), 5, [])
s = c + d
h = a * b - s * s
assert H.extract([1, 3], [0, 1, 2, 4, 5, 7]).is_zero_matrix
assert expand(H.extract([1, 3], [3, 6]).det() - h) == 0
assert (
    expand(A.det(method="domain-ge") + 2 * h**3 * (e * (a + b + 2 * s) + 2 * s * s))
    == 0
)
X, Y, Z = cuts(C.subs({a: 1, b: -1, d: -c, e: 0}))[:3]
assert rank(X.row_join(Y)) == rank(Y.row_join(Z)) == 6
plane_check(X, 3)
print("fixed length three PASS")

# Scalar one above a unipotent base, D=0. Fixed tangent dimension two.
C, A, H = kernel((2, 0, 1, 1), 5, [])
h = a * c + b * b
assert H.extract([1, 3], [0, 1, 2, 4, 5, 7]).is_zero_matrix
assert expand(H.extract([1, 3], [3, 6]).det() + h) == 0
assert expand(A.det(method="domain-ge") - 2 * h**3 * (a * e + 2 * c * c)) == 0
X, Y, Z = cuts(C.subs({a: 0, b: 1, c: 0, e: 0}))[:3]
assert rank(X.row_join(Y)) == rank(Y.row_join(Z)) == 6
plane_check(X, 3)
print("unipotent ribbon, fixed tangent dimension two PASS")
