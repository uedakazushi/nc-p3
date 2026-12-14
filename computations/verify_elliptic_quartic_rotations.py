"""Exact certificates for the two remaining rotations of an elliptic quartic.

Run without -O. Uses only SymPy (tested on 1.14). The two flattenings
have opposite signs because we solve the sum of the two expansions = 0.
All positions and free indices in this file are zero-based.
"""

from math import prod
from quartic_plane_test import plane_check
from sympy import QQ, symbols, sqrt, Matrix, Poly
from sympy.polys.matrices import DomainMatrix as DM
from itertools import product

Q = QQ.algebraic_field((-1 + sqrt(-3)) / 2, alias="z")
z = Q.unit


def basis(A):
    # Normalize the nullspace on the free rows.
    R, p = A.rref()
    H = R.to_list()
    K = A.domain
    J = [j for j in range(A.shape[1]) if j not in p]
    return (
        DM(
            [
                [(-H[p.index(i)][j] if i in p else K(int(i == j))) for j in J]
                for i in range(A.shape[1])
            ],
            (A.shape[1], len(J)),
            K,
        ),
        J,
    )


def K3(d, u):
    # E y^2=1-4x^3. graph (P,u*(P+d))
    # generic x^r with r=0..8, both signs; y^2 quadratic algebra
    def pair(a, b=0):
        return Q.convert(a), Q.convert(b)

    def times(A, B):
        a, b = A
        c, d = B
        return a * c + b * d * yy, a * d + b * c

    def sub(A, B):
        return A[0] - B[0], A[1] - B[1]

    M = []
    for i in range(2, 11):
        x = Q(i)
        yy = 1 - 4 * x**3
        if d:
            a, b = d
            slope = -b / (x - a), Q.one / (x - a)
            X = times(slope, slope)
            X = sub((-X[0] / 4, -X[1] / 4), pair(x + a))
            Y = sub(times(slope, sub(pair(x), X)), pair(0, 1))
        else:
            X, Y = pair(x), pair(0, 1)
        X = times(X, pair(u))
        L = [
            times(a, b)
            for a in [pair(1), pair(x), pair(0, 1), pair(x * x)]
            for b in [pair(1), X, Y, times(X, X)]
        ]
        M.extend(map(list, zip(*L)))
    T = DM(M, (len(M), 16), Q)
    return basis(T)


def solve(Ks):
    K = Ks[0][0].domain
    (A, I), (B, J), (C, L), (D, H) = [(x.to_list(), y) for x, y in Ks]
    for ls in I, J, L, H:
        assert len(ls) == 8

    def outer(a, b):
        return [i * j for i in a for j in b]

    def cut(ab, cd):
        a, b = divmod(ab, 4)
        c, d = divmod(cd, 4)
        return b * 4 + c, d * 4 + a

    # Expand K01 tensor K23 and K12 tensor K30 in the same 256 words.
    M = []
    for i, j in product(range(16), repeat=2):
        m, n = cut(i, j)
        M.append(outer(A[i], C[j]) + outer(B[m], D[n]))
    T = DM(M, (256, 128), K)
    X, idx = basis(T)
    return X.to_list(), idx


from itertools import combinations_with_replacement


def check3():
    F = Q.poly_ring("a", "b", "c")
    a, b, c = F.gens
    zf = F.ring.ground_new(z)
    for i, d in enumerate([None, (Q.zero, Q.one), (Q.one, 2 * z + 1)]):
        Ks = [
            K3((z ** (-j) * d[0], d[1]) if d else None, z if j == 3 else Q.one)
            for j in range(4)
        ]
        X, idx = solve(Ks)
        fs = [
            [a * c, a * b, b * b * c + (zf + 1) * c**3],
            [a * c, 2 * b * b + zf * b * c, a * b],
            [b * c, 4 * a * c - zf * c * c, a * b - b * b],
        ][i]
        M = []
        for n in [0, 64]:
            T = [
                [sum(t * r for t, r in zip(F.gens, row)) for row in X[j : j + 8]]
                for j in range(n, n + 64, 8)
            ]
            D = DM(T, (8, 8), F)
            C = D.adjugate()
            M.extend([x for l in C.to_list() for x in l if x])

        def dim(polys):
            ms = sorted({k for x in polys for k in x})
            return DM(
                [[x.get(k, Q.zero) for k in ms] for x in polys],
                (len(polys), len(ms)),
                Q,
            ).rank()

        assert idx == [[112, 120, 123], [114, 122, 127], [118, 123, 127]][i]
        for k in ([8, 9] if not i else [8]):
            multiples = [
                g * prod(w)
                for g in M
                for w in combinations_with_replacement(F.gens, k - 7)
            ]
            extra = [
                g ** (k // sum(next(iter(g))))
                for g in fs
                if k % sum(next(iter(g))) == 0
            ]
            n = dim(multiples)
            assert (
                n == dim(multiples + extra) == (35 if k == 9 else 25 if not i else 27)
            )
            print("order 3", i, "degree", k, "span", n)
        points = [
            [(1, 0, 0), (0, z, 1), (0, -z, 1), (0, 1, 0)],
            [(1, 0, 0), (0, 0, 1), (0, -z, 2)],
            [(1, 0, 0), (z, 0, 4), (1, 1, 0)],
        ][i]
        for j, p in enumerate(points):
            A, B = [
                DM(
                    [
                        [sum(x * y for x, y in zip(row, p)) for row in X[m : m + 8]]
                        for m in range(k, k + 64, 8)
                    ],
                    (8, 8),
                    Q,
                )
                for k in (0, 64)
            ]
            assert A.rank() == B.rank() == (6 if j == 3 else 4)
            if j == 3:
                R = (Ks[0][0] * A).to_list()
                S = [
                    [x + y for x, y in zip(R[4 * r + s], R[4 * s + r])]
                    for r, s in product(range(4), repeat=2)
                ]
                assert DM(S, (16, 8), Q).rank() == 1


def K2(i, j, sign, F, t):
    # y^2=x(x-1)(x-t)
    x = F.poly_ring("x").gens[0]
    g = x * (x - 1) * (x - t)

    def frame(r, h):
        d = x - [0, 0, 1, t][r] if r else x**0
        return [(d, 0), (x * d, 0), (h * d, 1), (h * x**0, 1) if r else (x**2, 0)]

    a = [
        (u * v * (g if m * n else 1), m ^ n)
        for u, m in frame(i, 1)
        for v, n in frame(j, sign)
    ]
    W = [
        [p.get((k,), F.zero) if r == s else F.zero for p, r in a]
        for s in [0, 1]
        for k in range(7)
    ]
    return basis(DM(W, (14, 16), F))


def check2():
    F = QQ.frac_field("t")
    a, b, c, d, t = symbols("a b c d t")
    vs = (a, b, c, d)
    for l in (0, 1):
        Ks = [K2(l, l, 1 if i < 3 else -1, F, F.gens[0]) for i in range(4)]
        X, idx = solve(Ks)
        assert idx == ([96, 118, 120, 127] if l else [96, 112, 122, 123])
        assert Ks[0][1] == (
            [4, 7, 8, 9, 11, 12, 13, 14] if l else [4, 5, 8, 9, 10, 12, 13, 14]
        )
        # All frames are polynomial and contain identity submatrices.
        assert all(
            x.denom == 1
            for U in [X] + [K.to_list() for K, _ in Ks]
            for row in U
            for x in row
        )
        A, B = [
            Matrix(
                8,
                8,
                [
                    sum(F.to_sympy(x) * y for x, y in zip(row, vs))
                    for row in X[k : k + 64]
                ],
            )
            for k in [0, 64]
        ]
        small = [0, 4, 7] if l else [2, 3, 7]
        big = [j for j in range(8) if j not in small]
        L = -a + c + (1 + t) * d if l else a + 2 * b + t * d
        for k, T in enumerate([A, B]):
            assert (
                T.extract(small, big).is_zero_matrix
                and T.extract(big, small).is_zero_matrix
            )
            C = T.extract(small, small)
            assert C.det().expand() == 0
            if l:
                assert C[1:, 1:].det() == -(d**2)
                at_zero = C.subs(d, 0)
                top = Matrix([-c, -a] if k else [a + b, c - b])
                bot = Matrix([a, c] if k else [c - b, a + b])
                assert at_zero[0, 1:].T == top and at_zero[1:, 0] == bot
                bad = {d: 0, a: 0, c: 0} if k else {d: 0, a: -b, c: b}
            else:
                assert [
                    C.extract(I, I).det().expand() for I in ([0, 1], [0, 2], [1, 2])
                ] == [a * a, (-1) ** k * c * c, (-1) ** k * d * d]
                bad = {a: 0, c: 0, d: 0}
            det = Poly(T.extract(big, big).det(method="domain-ge"), *vs, t, domain=QQ)
            quartic = det.exquo(Poly(L - 2 * k * b * l, *vs, t, domain=QQ))
            assert quartic.coeff_monomial(a * a * b * c if l else a * a * b * d) in (
                -1,
                1,
            )
            assert quartic.as_expr().subs(bad).expand() == 0
            print("inversion", l, "cut", k, "determinant and exceptional point OK")
        if l:
            R = (Ks[0][0].to_Matrix() * A).subs({b: 0, a: c + (1 + t) * d})
            S = Matrix(
                [
                    list(R[4 * i + j, :] + R[4 * j + i, :])
                    for i, j in product(range(4), repeat=2)
                ]
            )
            assert S.applyfunc(lambda v: v.expand()).rank() <= 1
        else:
            # Rotate the tensor, applying inversion to the moved letter.
            U = Matrix.diag(1, 1, -1, 1)
            from sympy import kronecker_product

            K = Ks[0][0].to_Matrix()
            H = Ks[3][0].to_Matrix()
            plane_check((K * A * K.T).subs(a, -2 * b - t * d).applyfunc(lambda z: z.expand()))
            delta = K * B * H.T - K * A * K.T * kronecker_product(Matrix.eye(4), U)
            assert (
                delta.subs(a, -2 * b - t * d)
                .applyfunc(lambda v: v.expand())
                .is_zero_matrix
            )


if __name__ == "__main__":
    assert __debug__
    check3()
    check2()
    print("PASS")
