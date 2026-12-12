"""Exact checks for the pure twisted cubic with isolated length two.
Run with Python 3 and SymPy 1.14, without -O. All fields have characteristic zero.
"""

from itertools import combinations
import sympy as s
from itertools import product

V = list(product(range(2), repeat=4))
x, y, z, t = X = s.symbols("x y z t")
A, B, C, D, E = s.symbols("A B C D E")
a, b, c, d, e, f, g, h, i = s.symbols("a b c d e f g h i")
F = [A, B, C, D, E]
U = [[a, b, c], [d, e, f], [g, h, i]]
sg = [[1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]


def comp(j):
    k = sum(j)
    return (
        F[k]
        + sum(sum(m * n for m, n in zip(j, sig)) * u[k - 1] for sig, u in zip(sg, U))
        if k in [1, 2, 3]
        else F[k]
    )


v = {j: comp(j) for j in V}


def shifts(v):
    for l in range(4):
        yield {j: v[j[-l:] + j[:-l]] for j in V}


def det(v):
    M = s.Matrix(
        2,
        2,
        lambda r, k: sum(
            x**p * y**q * v[p, q, r, k] for p, q in product(range(2), repeat=2)
        ),
    )
    return M.det().expand()


def mat(w):
    return s.Matrix(
        2,
        2,
        lambda r, k: sum(
            x ** (p + q) * w[p, r, q, k] for p, q in product(range(2), repeat=2)
        ),
    ).det()


def cut(w):
    T = s.zeros(9)
    for (p, q, r, k), coef in w.items():
        for u in range(2):
            for l in range(2):
                T[3 * (p + u) + q + l, 3 * (r + 1 - l) + k + 1 - u] += (-1) ** (
                    u + l
                ) * coef
    return T


def sub(repl):
    return {j: q.subs(repl, simultaneous=True) for j, q in v.items()}


col = {a: 0, c: 0, d: 0, f: 0, g: 0, i: 0, B: 0, C: 0, D: 0}
sm = {
    B: 0,
    C: 0,
    D: 0,
    E: -4 / A,
    d: 0,
    e: 1,
    f: 0,
    g: a,
    h: b,
    i: -2 * a / A,
    c: -2 * a / A,
}
iso = {B: 1, C: 0, D: 0, E: 0, d: 1, e: 0, f: 0, g: a, h: b, i: c, A: 4 * b / c}
iso2 = {B: -1, C: 0, D: 0, E: 0, d: 1, e: 0, f: 0, g: a, h: b, i: 0, c: 0}


def tensor(w):
    W = {}
    for j, num in w.items():
        if num == 0:
            continue
        for k in V:
            p = tuple(j[q] + 1 + k[q] - k[q - 1] for q in range(4))
            W[p] = W.get(p, 0) + (-1) ** sum(k) * num
    return {p: s.expand(q) for p, q in W.items() if s.expand(q) != 0}


def syms(v):
    eq = []
    for w in shifts(v):
        P = det(w)
        eq.append(
            [
                s.expand((P.coeff(x, m).coeff(y, n) - P.coeff(x, n).coeff(y, m)) / 2)
                for m, n in [(1, 0), (2, 0), (2, 1)]
            ]
        )
    return s.Matrix(eq)


P, Q, R, S, T, U = s.symbols("P Q R S T U")


def tor():
    return {j: m for j, m in zip([j for j in V if sum(j) == 2], [P, Q, R, S, T, U])} | {
        j: s.S.Zero for j in V if sum(j) != 2
    }


def schur(T, L, M):
    I = [j for j in range(T.rows) if j not in L]
    J = [j for j in range(T.cols) if j not in M]
    N = T.extract(L, M)
    return s.factor(N.det()), (
        T.extract(I, J) - T.extract(I, M) * N.inv() * T.extract(L, J)
    ).applyfunc(s.factor)


def zero(q):
    return s.cancel(q) == 0


def opposite():
    N = s.Matrix(3, 3, [a, b, c, d, e, f, g, h, i])
    W = {
        (p, q, r, k): (
            s.S.Zero if (p == 0 and r == 1) or (q == 1 and k == 0) else N[p + r, k + q]
        )
        for p, q, r, k in V
    }
    D0, Y = schur(cut(W), [2, 1, 0, 4, 6, 3], [2, 1, 4, 8, 6, 3])
    D1, Z = schur(cut(list(shifts(W))[1]), [2, 5, 6, 7, 8, 4], [2, 1, 6, 3, 4, 0])
    assert D0 == a**3 * c * g * i and D1 == a * c**2 * g**2 * i
    assert list(Z[0, :]) + [Z[1, 2], Z[2, 2]] == [d, b, e, h, f]
    assert zero(a * Y[0, 1] + a * i - c * c) and zero(a * Y[1, 2] + a * i - g * g)
    assert zero(det(W).subs({b: 0, d: 0, e: 0, h: 0, f: 0}) - (a * i - c * g) * x * y)
    print("opposite zero, both Schur pivots PASS")


def blocks(w):
    M = cut(w)
    return [M.extract(q, q) for q in [[0, 2, 4, 6, 8], [1, 3, 5, 7]]]


def mixed():
    for model in [{P: 0, U: 0}, {Q: 0, T: 0}]:
        W = {
            j: q.subs(model)
            for j, q in (tor() | {(0, 0, 0, 0): A, (1, 1, 1, 1): E}).items()
        }
        for j, w in enumerate(list(shifts(W))[:2]):
            M, N = blocks(w)
            assert any(
                k != 0 and len(s.Poly(k, A, E, P, Q, R, S, T, U).terms()) == 1
                for k in (
                    s.expand(M.minor_submatrix(r, l).det())
                    for r, l in product(range(5), repeat=2)
                )
            )
            D0, Y = schur(N, [0, 1], [0, 1])
            assert D0 == A * A
            if Q in model:
                assert (
                    zero(A * Y[0, 1] + (P + U) * R)
                    if not j
                    else zero(A * Y[0, 1] + (R + S) * P)
                )
            elif not j:
                assert zero(A * Y[0, 1] - (Q + T) * R)
            else:
                assert zero((A * (Y[0, 0] - Y[1, 1])).subs(T, -Q) - 2 * Q * (R + S))
    print("two mixed pole patterns PASS")


def torus():
    W = tor()
    J = Q + T
    K = Q * T
    for j, w in enumerate(list(shifts(W))[:2]):
        M = cut(w)
        l, m, n, o = (P, U, R, S) if not j else (S, R, P, U)
        for u, pol in enumerate(
            [
                l,
                l * l - l * J + K - n * o,
                (l + m - J) * K + J * n * o,
                m * m - m * J + K - n * o,
                m,
            ]
        ):
            G = M.extract(
                [q for q in range(9) if sum(divmod(q, 3)) == u],
                [q for q in range(9) if sum(divmod(q, 3)) == 4 - u],
            )
            assert zero(G.det() - pol)
    assert zero(
        s.discriminant(det(W), x)
        - y * y * ((P * U - Q * T - R * S) ** 2 - 4 * Q * T * R * S)
    )
    J, K, L = s.symbols("J K L")
    for repl in ({U: P, S: R}, {U: P, S: J - R}):
        polys = [
            p.subs(repl)
            for p in [
                P**2 - P * J + K - R * S,
                R**2 - R * J + K - P * U,
                (P + U - J) * K + J * R * S,
                (S + R - J) * K + J * P * U,
                L * P * R * K - 1,
            ]
        ]
        G = s.groebner(polys, L, K, J, P, R, order="lex", domain=s.QQ)
        if repl[S] == R:
            assert all(G.contains(q) for q in [K - 3 * R**2, J - 3 * R, P - R])
        else:
            assert G.contains(s.S.One)
    W = tensor(W)
    for p in [1, 2]:
        for q in range(4):
            coeffs = [u for j, u in W.items() if j[:2] == (p, q)]
            if p != q:
                assert any(
                    len(s.Poly(u, P, Q, R, S, T, U).terms()) == 1 for u in coeffs
                )
            else:
                assert s.groebner(coeffs, P, Q, R, S, T, U).contains(
                    2 * (P if p == 1 else U) + R + S - Q - T
                )
    print("torus weights, discriminant and fixed coordinate pairs PASS")


def symmetry():
    def L(z):
        return s.Matrix([[A, -2 * B, C], [B, -2 * C, D], [C, -2 * D, E]]) * s.Matrix(
            z[::-1]
        )

    def bracket(v0, w):
        p, q, r = v0
        u, v1, w1 = w
        return s.Matrix([2 * (p * v1 - q * u), p * w1 - r * u, 2 * (q * w1 - r * v1)])

    u, v1, w = [a, b, c], [d, e, f], [g, h, i]
    M = (
        s.Matrix([[1, 0, 1, 0], [0, -1, 0, -1], [1, 0, -1, 0], [0, 1, 0, -1]])
        * syms(v)
        / 2
    )
    assert (
        (
            M
            - s.Matrix.hstack(
                L(v1) + bracket(u, w),
                L(v1) - bracket(u, w),
                L(w) + bracket(u, v1),
                L(u) - bracket(v1, w),
            ).T
        )
        .applyfunc(s.expand)
        .is_zero_matrix
    )
    for rep in [sm, iso, iso2]:
        w = sub(rep)
        p, q = [mat(Y) for Y in list(shifts(w))[:2]]
        if rep == sm:
            assert zero(p + 2 * (A + 2 * x * x) ** 2 / A)
            assert zero(
                s.rem(q, A + 2 * x * x, x)
                - 8 * (-A * b * b + A + 2 * a * a + 4 * a * b * x)
            )
            assert zero(det(w).subs(b, 0))
        if rep == iso:
            assert zero(p)
        if rep == iso2:
            assert zero(p + 4) and zero(q - 4 * (a + 2 * b * x) ** 2)
    M, N = blocks(sub(col))
    minors = {
        s.factor(M.minor_submatrix(r, l).det()) for r, l in product(range(5), repeat=2)
    }
    assert all(
        q in minors or -q in minors
        for q in [
            4 * A * A * e * e,
            4 * E * E * e * e,
            16 * b * b * e * e,
            16 * b * b * h * h,
        ]
    )
    assert zero(M.det()) and zero(
        N.det() - (A * E + 4 * b * b - 4 * e * e + 4 * h * h) ** 2
    )
    assert zero(
        mat(sub(col)).subs(E, 4 * (e * e - b * b - h * h) / A)
        - (-2 * A * e - 8 * b * h * x * x + 8 * e * (e * e - b * b - h * h) * x**4 / A)
    )
    assert list(shifts(sub(col)))[1] == sub(col | {b: -h, h: b, e: -e})
    print("symmetric determinants, exceptional forms and rank quadric PASS")


opposite()
mixed()
torus()
symmetry()


def anchor():
    W = tensor(sub(col | {b: 0, e: 1, h: 0, A: 2, E: 2}))
    assert all(
        W.get((j, k, l, r), 0) == s.I ** (r + j + k + l) * W.get((r, j, k, l), 0)
        for j, k, l, r in product(range(4), repeat=4)
    )

    def basis(V):
        return s.Matrix.hstack(*V.columnspace())

    def inter(M, N):
        return s.Matrix.hstack(*(M * v[: M.cols, :] for v in M.row_join(N).nullspace()))

    R = []
    for _ in range(4):
        assert (
            s.Matrix(
                4, 64, lambda p, q: W.get((p, q // 16, (q // 4) % 4, q % 4), 0)
            ).rank()
            == 4
        )
        M = s.Matrix(16, 16, lambda p, q: W.get(divmod(p, 4) + divmod(q, 4), 0))
        R.append(basis(M))
        assert R[-1].cols == 6
        W = {j[1:] + j[:1]: u for j, u in W.items()}
    K = s.kronecker_product
    J = s.eye(4)
    T = inter(K(R[0], J), K(J, R[1]))
    G = inter(K(T, J), K(R[0], R[2]))
    assert T.cols == 4 and G.cols == 1 and K(G, J).row_join(K(T, R[3])).rank() == 28
    print("period one, 4,6,4,1 and degree five zero PASS")
    for side in [0, 1]:
        M = s.Matrix.hstack(
            *(
                (v.reshape(4, 4).T if side == 0 else v.reshape(4, 4)) * s.Matrix(X)
                for v in R[0].columnspace()
            )
        )
        minors = [
            s.Poly(M[L, H].det(), *X)
            for L in combinations(range(4), 3)
            for H in combinations(range(6), 3)
        ]
        assert (
            s.Matrix(
                [
                    [
                        v.coeff_monomial(p)
                        for p in s.polys.monomials.itermonomials(X, 3, 3)
                    ]
                    for v in minors
                ]
            ).rank()
            == 20
        )
        if side:
            continue
        L = [M[:, H].det() for H in combinations(range(6), 4)]
        r = s.Symbol("r")
        for q in [x * z - y * y, x * t - y * z, y * t - z * z]:
            I = s.groebner(L + [r * q - 1], r, *X, domain=s.QQ, order="grevlex")
            if q == x * t - y * z:
                assert I.contains(s.S.One)
            else:
                target = [x - z, t + y, z * t, r * q - 1]
                assert all(I.contains(p) for p in target)
                D0 = s.groebner(target, r, *X, domain=s.QQ, order="grevlex")
                assert all(D0.contains(p) for p in L)
    assert zero(mat(sub(col | {b: 0, e: 1, h: 0, A: 2, E: 2})) - 4 * (x**4 - 1))
    print("both families of cubic minors span, three opens off the curve PASS")


anchor()


def tangent_three():
    N = s.Matrix(3, 3, [a, b, c, d, e, f, g, h, i])
    W = {
        (p, q, r, k): (
            s.S.Zero
            if (p == 0 and r == 0) or (q == 0 and k == 0)
            else N[p + 1 - r, k + 1 - q]
        )
        for p, q, r, k in V
    }
    assert (
        W[0, 0, 1, 1] == c
        and W[0, 1, 1, 0] == a
        and W[1, 0, 0, 1] == i
        and W[1, 1, 0, 0] == g
    )
    p, q = [
        schur(cut(w), [0, 1, 2, 4, 5, 8], [8, 5, 4, 2, 1, 0])
        for w in list(shifts(W))[:2]
    ]
    assert p[0] == a * c**2 * g**2 * i and q[0] == a**2 * c * g * i**2
    M = p[1]
    N = q[1]
    for Z, V0 in [
        (M, [a * i - c * c, b * i - c * f, a * i - g * g, a * h - d * g]),
        (N, [c * g - i * i, f * g - h * i, c * g - a * a, c * d - a * b]),
    ]:
        for k, (r, l) in enumerate([(0, 2), (1, 2), (2, 0), (2, 1)]):
            assert zero(Z[r, l] * ([c, c, g, g] if Z is M else [i, i, a, a])[k] - V0[k])
    for r in [s.S.One, -s.S.One, s.I, -s.I]:
        par = {a: 1, c: r, g: r**3, i: r**2, d: b / r, f: b * r, h: b * r**2}
        J = [s.expand(Z[2, 2].subs(par)) for Z in [M, N]]
        assert J == {
            1: [2 * b * b - 2 * e] * 2,
            -1: [-10 * b * b - 2 * e, 10 * b * b - 2 * e],
        }.get(r, [0, 0])
        Y = {k: p.subs(par) for k, p in W.items()}
        if r == -1:
            assert zero(mat(Y).subs(b, 0))
            continue
        for j in V:
            if sum(j) == 3:
                assert zero(
                    Y[j]
                    - b
                    / (1 + r)
                    * sum(
                        Y[k]
                        for k in V
                        if sum(k) == 2 and all(u <= v for u, v in zip(k, j))
                    )
                )
            if sum(j) == 2:
                assert zero(Y[j[-1:] + j[:-1]] - r * Y[j])
    print("tangent dimension three, all fourth roots and simultaneous change PASS")


tangent_three()
