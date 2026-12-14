"""Boundary divisors, moving Klein marks and all weight-one infinitesimal symmetries."""

from itertools import product, combinations
import sympy as s
from sympy import Matrix, eye, symbols
from verify_klein_bisymmetric_closure import orbit
from verify_rectangle_component_smoothing import word, K


def build(A, B, X, Y=None):
    A0, A1, A2, A3 = A
    b0, b1, b2, b3 = B
    U = Matrix([[A2 * b0, A0 * b3], [A1 * b2, A3 * b1]])
    V = Matrix([[A0 * b2, A2 * b1], [A3 * b0, A1 * b3]])
    if Y is None:
        Y = V * X.inv() * U
    W = {}
    for i, k in product(K, repeat=2):
        for q in orbit(i, i ^ 2, k, k ^ 3):
            W[q] = A[i] * B[k]
        if i // 2 == k // 2:
            for q in orbit(i, i, k, k ^ 1):
                W[q] = (X, Y)[i // 2][i % 2, k % 2]

    def twist(w):
        return (-1) ** sum((w[i] >> 1) & w[j] & 1 for i, j in combinations(K, 2))

    return {(i, j, k, l ^ 1): v * twist((i, j, k, l)) for (i, j, k, l), v in W.items()}


def calc(W, t):
    ws = [(i, j, k, i ^ j ^ k ^ t) for i, j, k in product(K, repeat=3)]
    rows = []
    for p in (0, 1):
        M = [Matrix(4, 4, lambda i, j: W[word(p, i, j, h, h)]) for h in K]
        for h in K:
            g = h ^ t
            for a, b in product(M[h].T.nullspace(), M[g].nullspace()):
                row = {
                    word(p, i, j, h, g): a[i] * b[j] for i, j in product(K, repeat=2)
                }
                rows.append([row.get(q, 0) for q in ws])
    O = Matrix(
        [
            [W[q[:p] + (q[p] ^ t,) + q[p + 1 :]] if q[p] == i else 0 for q in ws]
            for p, i in product(K, repeat=2)
        ]
    )
    E = Matrix(rows)
    assert (E * O.T).is_zero_matrix
    return E.to_DM().rank(), O.to_DM().rank()


def test(A, B, X, Y=None):
    W = build(A, B, Matrix(X), Y and Matrix(Y))
    assert all(calc(W, t) == (48, 16) for t in (2, 3))


def o1(W):
    ws = [(i, j, k, i ^ j ^ k ^ 1) for i, j, k in product(K, repeat=3)]
    return [
        Matrix(
            [
                [
                    W[q[:p] + (q[p] ^ 1,) + q[p + 1 :]] if q[p] == i else 0
                    for p, i in product(K, repeat=2)
                ]
                for q in ws
                if sum(i >> 1 for i in q) == m
            ]
        )
        for m in (2, 0, 4)
    ]


def moving():
    a, b, c, d, x, y, r, h = symbols("a b c d x y r s")
    X = Matrix([[a, b], [c, d]])
    W = build([x, y, 1, 1], [1, 1, r, h], X)
    M, L, H = o1(W)
    P, Q, R, S = symbols("P Q R S")
    V = Matrix([R, S, -P, -Q, -Q, -P, -R, -S, -R, -S, P, Q, P, Q, S, R])
    A = V.jacobian([P, Q, R, S])
    Z = M - M * A[:, 0] * M[26, :] / (-2 * h) - M * A[:, 2] * M[8, :] / (-2 * y)
    Z = Z.applyfunc(s.cancel)
    assert all(s.denom(e).is_Integer for e in Z)
    assert (Z * A).applyfunc(s.expand).is_zero_matrix
    J = (0, 1, 2, 6, 10, 11, 12, 22, 24, 25, 28, 36)
    assert (
        s.expand(
            Z.extract(J, range(12)).det(method="domain-ge") - (1 - x * y * r * h) ** 2
        )
        == 0
    )
    assert (M * V)[26] == -2 * h * P + 2 * r * Q and (M * V)[
        8
    ] == -2 * y * R + 2 * x * S
    B = P * b - Q * c
    C = R * d - S * a
    assert set(L * V) == {0, B + C, B - C, -B + C, -B - C}
    I = s.groebner(
        [h * P - r * Q, y * R - x * S, B, C], P, Q, R, S, a, b, c, d, x, y, r, h
    )
    assert all(I.reduce(s.cancel(e * (a * d - b * c)))[1] == 0 for e in H * V)
    for G in [A[:, 0] + A[:, 1], A[:, 2] + A[:, 3]]:

        def lie(tensor):
            return {
                q: sum(
                    G[p * 4 + q[p]] * tensor.get(q[:p] + (q[p] ^ 1,) + q[p + 1 :], 0)
                    for p in K
                )
                for q in product(K, repeat=4)
            }

        U = lie(W)
        U3 = lie(lie(U))
        assert all(s.expand(v - 4 * U[q]) == 0 for q, v in U3.items())
    for j in [2, 3]:
        u = [0, 1, 1, 1]
        u[j] = 0
        M = o1(build(u, [1] * 4, eye(2), eye(2)))[0]
        assert all(v[0] == v[j] == 0 for v in M.nullspace())
    print("shift one, infinitesimal lifting equations, sparse supports and weights: OK")


def signs():
    from verify_klein_elliptic_completion import gram_twist

    a, b, c, d, z = symbols("a b c d z")
    X = Matrix([[a, b], [c, d]])
    W = build([1, 1, 1, z], [1] * 4, X)
    directions = Matrix([
        [0, 0, -1, -z, -1, -z, 0, 0, 0, 0, 1, z, z, 1, 0, 0],
        [1, 1, 0, 0, 0, 0, -1, -1, -1, -1, 0, 0, 0, 0, 1, 1],
    ]).T
    for block in o1(W):
        assert (block.subs({c: b*z, d: a}) * directions).applyfunc(s.cancel).is_zero_matrix
    w = symbols("w")
    m = Matrix([[a,c,1,z],[b,d,-1,-1],[-b,-a,1,1],[-d,-c,-1,-z]])
    n = Matrix([[-a*w,c,w,-z],[-b*w,d,-w,1],[-a,b*w,1,-w],[-c,d*w,-z,w]])
    for mat, factor in [(m, a-d), (n, b*z-c)]:
        assert s.cancel((mat.det()/((z-1)*factor**2)).subs(z,w**2)) in [1,-1]
    A = Matrix([[a, -b], [-c, d]])
    G = gram_twist(A, -A, z, -s.S.One)[0]
    for i, j, k, n in product(K, repeat=4):
        sign = (-1) ** ((j == 1) + (k % 2) + (n == 2))
        assert s.cancel(sign * W.get((i, j, k, n), 0) - G[4 * i + j, 4 * k + n]) == 0
    print("normalization: OK")


if __name__ == "__main__":
    moving()
    signs()
    for i in range(8):
        v = list(range(1, 9))
        v[i] = 0
        test(v[:4], v[4:], [[5, 7], [11, 17]])
    test([1] * 4, [1] * 4, [[2, 2], [3, 3]], [[7, 7], [11, 11]])
    test([1] * 4, [1] * 4, [[2, 3], [2, 3]], [[7, 11], [7, 11]])
    print("boundary divisor tests: OK")
