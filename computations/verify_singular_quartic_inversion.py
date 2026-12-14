"""Singular genus one quartics. Exact polynomial and rank certificates, char 0."""

from quartic_plane_test import plane_check
from sympy import (
    Matrix,
    symbols,
    expand,
    eye,
    kronecker_product,
    sympify,
    Poly,
    factor_list,
    reduced,
    gcd,
    cancel,
    factor,
)
from itertools import product, combinations

assert __debug__


# 0 nodal, 1 cusp, 2 triple, 3 interchanged tangent conics, 4 digon, 5 ribbon,
# 6 preserved tangent conics. At 5 compare constant and nilpotent coefficients.
# 7 triangle, 8 two preserved conics with exchanged nodes
def invsystem(m, L, full=False):
    x = symbols("x")

    def v(j):
        q = L[j % 4]
        if m == 0:
            return [[1 + q * x**4, x, x * x, x**3]]
        if m == 1:
            return [[1, x * x, x**3, x**4]]
        if m == 2:
            return [[1, x, 0, 0], [1, 0, x, 0], [1, x, x, x * x]]
        if m in [3, 6]:
            return [[1, x, x * x, x * x], [1, x, x * x, -x * x]]
        if m == 7:
            return [[1, x, q * x * x, 0], [1, 0, 0, x], [0, 0, 1, x]]
        if m in (4, 8):
            return [[1, x, q * x * x, 0], [x * x, 0, 1, x]]
        if m == 5:
            return [[1, x, x * x, 0], [0, 0, 0, 1]]

    def edge(j):
        rows = []
        for i, y in enumerate(v(j)):
            if m == 5:
                y = v(j)[0]
                w = [1, -x, x * x, 0] if j == 3 else y
                e = [0, 0, 0, 1]
                h = (
                    [expand(a * b) for a in y for b in w]
                    if i == 0
                    else [
                        expand(y[l] * e[k] + e[l] * w[k])
                        for l in range(4)
                        for k in range(4)
                    ]
                )
            else:
                w = v(j + 1)[i]
                if j == 3:
                    if m == 0:
                        w = [x**4 + L[0], x**3, x**2, x]
                    if m == 1:
                        w = [1, x * x, -(x**3), x**4]
                    if m == 2:
                        w = [sympify(f).subs(x, -x) for f in v(0)[[1, 0, 2][i]]]
                    if m == 6:
                        w = [sympify(f).subs(x, -x) for f in v(0)[i]]
                    if m == 3:
                        w = v(0)[1 - i]
                    if m == 7:
                        w = [
                            [x * x, x, L[0], 0],
                            [0, 0, 1, x],
                            [1, 0, 0, L[0] ** 2 * x],
                        ][i]
                    if m == 8:
                        w = [[x * x, x, L[0], 0], [1, 0, x * x, x]][i]
                    if m == 4 and i == 0:
                        w = [1, 0, x * x, x]
                    if m == 4 and i == 1:
                        w = [x * x, x, L[0], 0]
                h = [expand(a * b) for a in y for b in w]
            rows.extend([[f.coeff(x, l) for f in h] for l in range(9)])
        return Matrix(rows)

    if full:
        return Matrix.vstack(
            *(
                kronecker_product(edge(j), eye(16))[
                    :,
                    [(i % 4 ** (4 - j)) * 4**j + i // 4 ** (4 - j) for i in range(256)],
                ]
                for j in range(4)
            )
        )
    M = [Matrix.hstack(*edge(j).nullspace()) for j in range(4)]
    assert all(a.cols == 8 for a in M)
    T = kronecker_product(M[0], M[2])
    P = T[[64 * (i % 4) + i // 4 for i in range(256)], :]
    K = Matrix.hstack(*(kronecker_product(edge(1), eye(16)) * P).nullspace())
    B = kronecker_product(eye(16), edge(3)) * P * K
    W = Matrix.hstack(*B.nullspace())
    assert W.cols == 4
    return T * K * W, K * W, M[0], M[2]


a, b, c, d, x = symbols("a b c d x")
P = Matrix([a, b, c, d])


def cases():
    for m in [0, 1, 3, 4]:
        for l, D, K in (product([1, -1], repeat=3) if m in [0, 4] else [(1, 1, 1)]):
            if D == 1 and K == -1:
                continue
            L = [l, l * D, l * K, l * D * K]
            T, W, F, G = invsystem(m, L)
            A = Matrix(8, 8, W * P)
            if D == -1:
                g = A.det(method="domain-ge")
            else:
                R = A.subs({a: 2, b: 3, c: 5, d: 7})
                g = A.extract(R.T.rref()[1], R.rref()[1]).det(method="domain-ge")
            h = next(
                t
                for t, z in factor_list(g)[1]
                if Poly(t, a, b, c, d).total_degree() == 4
            )
            yield m, l, D, K, T, W, F, G, A, h


def bad(m, l, D, K, T, W, F, G, A, h):
    var = next(v for v in P if h.diff(v, 2) == 0 and h.has(v))
    g = h.diff(var)
    assert gcd(g, h.subs(var, 0)) == 1
    A = (A.subs(var, 0) * g - A.diff(var) * h.subs(var, 0)).applyfunc(expand)
    f = {
        0: [1 + l * x**4, x, x * x, x**3],
        1: [1, x * x, x**3, x**4],
        3: [1, x, x * x, x * x],
        4: [1, x, l * x * x, 0],
    }[m]
    E = kronecker_product(Matrix([f]), eye(4)) * F * A
    Y = E.subs({a: 2, b: 3, c: 5, d: 7, x: 2})
    I = Y.T.rref()[1]
    J = Y.rref()[1]
    assert len(I) == 3
    z = E.extract(I, J).det()
    for q, e in factor_list(z)[1]:
        if not q.has(x) or q == x:
            continue

        def div(v):
            return reduced(v, [q], x, a, b, c, d)[1] == 0

        for R in combinations(range(4), 2):
            found = False
            for S in combinations(range(8), 2):
                if div(E.extract(R, S).det()):
                    continue
                found = True
                if all(
                    div(E.extract((*R, i), (*S, j)).det())
                    for i in range(4)
                    if i not in R
                    for j in range(8)
                    if j not in S
                ):
                    return q
                break
            if found:
                break
    return False


def cuts(C):
    X = Matrix(16, 16, C)
    Y = Matrix(16, 16, lambda i, j: C[64 * (j % 4) + 4 * i + j // 4])
    return X, Y, X.T


def rank(M):
    return M.to_DM().to_field().rank()


def period(C):
    X, Y, Z = cuts(C)
    plane_check(X)
    assert rank(X.row_join(Y)) == rank(Y.row_join(Z)) == 6


def cofactors(A):
    # All 7-minors are needed for the rank-six restriction
    return A.adjugate(method="domain-ge")


for row in cases():
    m, l, D, K, T, W, F, G, A, h = row
    q = bad(*row)
    assert q and Poly(q, x).degree() == (2 if m in [0, 1] else 1)
    print(m, l, D, K, q)
    if D == -1:
        assert (
            cancel(A.det(method="domain-ge") / h**2).is_number
            and A.det(method="domain-ge") != 0
        )
        continue
    L = [d, a + 2 * b, None, a, d][m]
    J = cofactors(A)
    R = J.applyfunc(lambda f: cancel(f / (h * L)))
    assert all(z.is_polynomial(*P) for z in R)
    # Exceptional locus after removing the product h*L lies in h=0
    van = (
        {a: -2 * c, c: 0, d: -2 * b}
        if m == 0 and l == 1
        else (
            {a: 0, b: 0, c: 0}
            if l == -1
            else (
                {a: 0, c: 0, d: 0}
                if m == 1
                else {b: 0, c: 0, d: 0} if m == 3 else {a: 0, b: 0, d: -2 * c}
            )
        )
    )
    assert h.subs(van).subs(van).expand() == 0
    for u, z in van.items():
        assert any(cancel(v / (u - z) ** 2).is_number and v != 0 for v in R)
    C = T * P
    if l == 1:
        period(C.subs({d: 0} if m in [0, 4] else {a: -2 * b} if m == 1 else {a: 0}))
    else:
        M = (
            Matrix([[l, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0]])
            if m == 0
            else Matrix([[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, l, 0], [0, 1, 0, 0]])
        )
        rotated = Matrix(256, 1, list(Matrix(64, 4, lambda i, j: C[64 * j + i]) * M))
        assert (
            (rotated - T * Matrix([a, -b, d, -c] if m == 0 else [-a, b, d, -c]))
            .applyfunc(expand)
            .is_zero_matrix
        )
        V = cuts(C.subs({c: 0, d: 0}))[0]
        S = Matrix(
            [
                list(V[4 * i + j, :] + V[4 * j + i, :])
                for i, j in product(range(4), repeat=2)
            ]
        )
        assert rank(S) == 1
print("quartic obstruction and transport PASS")
for m in [2, 5, 6]:
    T, W, F, G = invsystem(m, [1] * 4)
    A = Matrix(8, 8, W * P)
    H = F * A
    if m == 5:
        assert (
            H[3, :] == -b * eye(8)[7, :]
            and H[7, :].is_zero_matrix
            and H[11, :] == -c * eye(8)[7, :]
        )
    elif m == 2:
        assert H[1, :].subs(b, 0).is_zero_matrix
        assert any(
            z in (b**6 * (a + d), -(b**6) * (a + d)) for z in map(factor, cofactors(A))
        )
        period((T * P).subs(a, -d))
    else:
        assert H[1, :].subs(a, 0).is_zero_matrix and H[3, :].subs(b, 0).is_zero_matrix
        assert a**4 * b**2 * d in set(map(factor, cofactors(A)))
        period((T * P).subs(d, 0))
print("other involutions PASS")


# Triangle with unrestricted multiplier. Compute the selected minor in QQ(l)
# by row elimination, choosing a sparse pivot row, ignoring the overall sign.
def sparse_det(Z):
    rows = [{i: z for i, z in enumerate(row) if z} for row in Z.tolist()]
    det = 1
    while rows:
        h = min(rows, key=len)
        rows.remove(h)
        k = next(iter(h))
        det = cancel(det * h[k])
        for row in rows:
            if k in row:
                f = cancel(row[k] / h[k])
                for i, z in h.items():
                    y = cancel(row.get(i, 0) - f * z)
                    if y:
                        row[i] = y
                    else:
                        row.pop(i, None)
    return det


l = symbols("l")
for D, K in [(1, 1), (-1, 1), (-1, -1)]:
    H = invsystem(7, [l, l * D, l * K, l * D * K], full=True)
    Y = H.subs(l, 2)
    u, v = Y.T.rref()[1], Y.rref()[1]
    assert len(u) == 253
    assert cancel(sparse_det(H.extract(u, v)) / (l**97 * (l * l - 1))) in [1, -1]
    N = H.extract(u, range(256)).to_DM().to_field().nullspace().to_Matrix()
    assert N.shape == (3, 256)
    assert rank(cuts(N.T * Matrix([a, b, c]))[0][12:, :]) == 1
print("PASS: all non-involutive triangle multipliers")

# Involutions of both polygons.
for m, l, D, K in product([7, 8], [1, -1], [1, -1], [1, -1]):
    if D == 1 and K == -1:
        continue
    T, W, F, G = invsystem(m, [l, l * D, l * K, l * D * K])
    C = T * P
    A = Matrix(8, 8, W * P)
    X, Y, Z = cuts(C)
    h = c**2 - d**2 if m == 8 else d**2
    z = b if m == 8 else c
    for sub in ([{c: d}, {c: -d}] if m == 8 else [{d: 0}]):
        assert rank(X[:4, :].subs(sub)) <= 2
    if D == -1:
        assert cancel(A.det(method="domain-ge") / (4 * h**4)) in [-1, 1]
        continue
    J = cofactors(A)
    for u in ([c, d] if m == 8 else [d]):
        assert any(cancel(x / ((a + z) * u**2 * h**2)) in [1, -1] for x in J if x)
    if l == 1:
        period(C.subs(a, -z))
        continue
    for u in ([c, d] if m == 8 else [d]):
        R = Y.subs(
            {a: 2, b: 3, c: 0, d: 5} if u == d and m == 8 else {a: 2, b: 0, c: 3, d: 5}
        )
        I, J = R.T.rref()[1], R.rref()[1]
        assert len(I) == 7
        assert cancel(
            Y.extract(I, J).det(method="domain-ge") / ((a - z) * u**2 * h**2)
        ) in [1, -1]
    V = X.subs({a: 0, z: 0})
    assert (
        rank(
            Matrix(
                [
                    list(V[4 * i + j, :] + V[4 * j + i, :])
                    for i, j in product(range(4), repeat=2)
                ]
            )
        )
        == 1
    )
print("PASS: both node permutations, all signs, evaluation, minors and period")
