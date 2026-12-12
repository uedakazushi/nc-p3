"""Conic plus twisted cubic. All arithmetic over QQ, QQ(zeta_16), QQ(zeta_9), and polynomial rings."""

from sympy import (
    QQ,
    Matrix,
    Poly,
    eye,
    expand,
    factor,
    kronecker_product,
    symbols,
    zeros,
)
from itertools import product, combinations
from functools import lru_cache

assert __debug__
a, r = symbols("a r")


def setup(m, r=-1):
    x, y, z, t = symbols("x y z t")
    last = {3: 1 - x * t, 0: x * (1 + 4 * t) - t}.get(m, x - r * t)
    w = Poly((x - y) * (y - z) * (z - t) * last, x, y, z, t)
    T = zeros(256, 16)
    for j, l in enumerate(product(range(2), repeat=4)):
        for f, c in w.terms():
            T[sum((h + i) * 4 ** (3 - z) for z, (h, i) in enumerate(zip(f, l))), j] = c
    return T


# m=3 distinct, 2 double and simple, 1 triple with dilation, 0 triple unipotent
def edge_block(T, j, left, right):
    x = symbols("x")
    h = [expand(z * y) for z in left for y in right]
    R = Matrix([[f.coeff(x, l) for f in h] for l in range(5)])
    P = T[[(i // (4**j)) + (i % (4**j)) * 4 ** (4 - j) for i in range(256)], :]
    return kronecker_product(R, eye(16)) * P


def diagonal(V):
    return Matrix(
        [
            list(V[4 * j + k, :] + V[4 * k + j, :])
            for j, k in product(range(4), repeat=2)
        ]
    )


def triple(m, A, R):
    x = symbols("x")

    def q(j):
        if m == 0:
            return [1 - j * x + (j * j + A) * x * x, x - j * x * x, x * x, 0]
        return [1 + A * x * x, x, x * x, 0]

    last = (
        [(1 + 4 * x) ** 2 + A * x * x, (1 + 4 * x) * x, x * x, 0]
        if m == 0
        else [1 + A * R**2 * x * x, R * x, R**2 * x * x, 0]
    )
    T = setup(m, R)
    B = Matrix.vstack(
        *(edge_block(T, j, q(j), q(j + 1) if j < 3 else last) for j in range(4))
    )
    if m == 0:
        Z = B.subs(a, 1)
        assert factor(B[list(Z.T.rref()[1]), :].det(method="domain-ge")) == a**2
        B = B.subs(a, 0)
    if R == r:
        Z = B.subs(r, 3)
        assert factor(
            B.extract(Z.T.rref()[1], Z.rref()[1]).det(method="domain-ge")
        ) == r**8 * (r - 1) * (r + 1)
        assert B[:, 0].applyfunc(expand).is_zero_matrix
    else:
        W = Matrix.hstack(*B.nullspace())
        if m == 0:
            assert W.shape == (16, 1) and W[8:, :].is_zero_matrix
        else:
            assert W.cols == 2
            C = T * W * Matrix(symbols("b c"))
            assert diagonal(Matrix(16, 16, C)).to_DM().to_field().rank() == 1


triple(0, a, 1)
triple(1, 0, r)
for A in [0, 1]:
    triple(1, A, -1)
print("triple intersection PASS")


# Coefficient blocks in the two gluing constants at each of two consecutive sites.
@lru_cache(None)
def parts(m):
    T = setup(m)
    x = symbols("x")
    X, Y, Z, T0 = symbols("X Y Z T")

    def q(A, B, last):
        if m == 3:
            v = [A * (1 - x) + x, x, x, B * (x * x - x) + x]
            return [expand(f.subs(x, 1 / x) * x**2) for f in v] if last else v
        return [1, -x if last else x, 0, A * x * x]

    mon = [1, X, Y, Z, T0, X * Z, X * T0, Y * Z, Y * T0]
    blocks = []
    for j in range(4):
        H = edge_block(T, j, q(X, Y, False), q(Z, T0, j == 3))
        B = [zeros(*H.shape) for _ in mon]
        for ij, f in H.todok().items():
            for term, coeff in Poly(f, X, Y, Z, T0).terms():
                z = X ** term[0] * Y ** term[1] * Z ** term[2] * T0 ** term[3]
                B[mon.index(z)][ij] = coeff
        blocks.append(B)
    return blocks


def reduce_pair(X, Y):
    # Repeated intersection of both projections of the nullspace.
    M = X.eye(16, X.domain)
    dims = []
    while True:
        L = X * M
        R = Y * M
        N = L.hstack(R).nullspace()
        m = M.shape[1]
        A = N[:, :m]
        B = N[:, m:]
        H = A.nullspace().vstack(B.nullspace()).nullspace().transpose()
        if H.shape[1] == m or not H.shape[1]:
            return dims + [H.shape[1]], M
        M = M * H
        dims.append(M.shape[1])


K = QQ.cyclotomic_field(16)
w = K.unit
assert w**8 == -K.one


def reps(n):
    seen = set()
    for i, j in product(range(16), repeat=2):
        if n == 3 and (8 * i % 16 or (8 * j - 4 * i) % 16):
            continue
        if n == 2 and (4 * i % 16 or (4 * j + 6 * i - 8) % 16):
            continue
        if (i, j) in seen:
            continue
        seen.update((i * h % 16, j * h % 16) for h in range(1, 16, 2))
        yield i, j
    assert len(seen) == (64 if n == 3 else 16)


for m in [3, 2]:
    U = [[h.to_DM().convert_to(K) for h in X] for X in parts(m)]
    for i, j in reps(m):
        l = [
            (
                w ** ((j * z + i * z * (z - 1) // 2) % 16),
                w ** ((j * (4 + z) + i * (z * (z - 1) // 2 + 6 + 4 * z)) % 16),
            )
            for z in range(4)
        ]
        V = []
        for f, X in enumerate(U):
            x, y = l[f]
            z, t = l[(f + 1) % 4]
            V.append(
                X[0].hstack(
                    X[1] * x + X[2] * y + X[3] * z + X[4] * t,
                    X[5] * (x * z) + X[6] * (x * t) + X[7] * (y * z) + X[8] * (y * t),
                )
            )
        H = V[0].vstack(*V[1:])
        if m == 3:
            assert H[:, :16].is_zero_matrix

            dims = reduce_pair(H[:, 16:32], H[:, 32:])[0]
            if (i, j) == (0, 0):
                assert dims == [4, 4]
            elif i == 8 and j in [0, 8]:
                assert dims == [3, 3]
            else:
                assert dims in [[0], [1, 0]]
        else:
            assert (H[:, :16] + H[:, 16:32] + H[:, 32:]).rank() == 16
    print("root pairs", m, "PASS")

# Three distinct nodes, remaining rational pairs. Uniform in a != 0.
for p, k in [(1, 1), (-1, -1), (1, -1)]:
    blocks = []
    for j, L in enumerate(parts(3)):
        x = p**j * k ** (j * (j - 1) // 2)
        z = p ** (j + 1) * k ** (j * (j + 1) // 2)
        blocks.append(
            (x * L[1] + x * L[2] + z * L[3] + z * L[4]).row_join(
                x * z * sum(L[5:], zeros(80, 16))
            )
        )
    H = Matrix.vstack(*blocks).to_DM().to_field()
    dims, S = reduce_pair(H[:, :16], H[:, 16:])
    S = S.to_Matrix()
    B = (H[:, :16].to_Matrix() + a * H[:, 16:].to_Matrix()) * S
    N = B[list(B.subs(a, 3).T.rref()[1]), :]
    assert N.rows == 2
    g = Poly(0, a, domain=QQ)
    for pair in combinations(range(N.cols), 2):
        g = g.gcd(Poly(N[:, list(pair)].det(), a, domain=QQ))
    assert g.degree() == 0
    W = Matrix.hstack(*N.nullspace())
    C = setup(3) * S * W * Matrix(symbols("c:" + str(W.cols)))
    V = Matrix(16, 16, C)
    if k == 1:
        assert diagonal(V).to_DM().to_field().rank() == 1
    else:
        assert V.to_DM().to_field().rank() == 4
print("uniform diagonal and cut bounds PASS")


# The three nodes rotate. Use exponents modulo 9, normalized at 1.
from sympy.polys.matrices import DomainMatrix as DM


def cases():
    def delta(v):
        _, s, t = v
        return (0, (t - 2 * s) % 9, (-t - s) % 9)

    def mult(v, e):
        return tuple(i * e % 9 for i in v)

    for b, c in product(range(9), repeat=2):
        q = (0, b, c)
        P = mult(delta(q), 7)
        K = mult(delta(P), 7)
        if delta(K) != (0, 0, 0):
            continue
        assert mult(K, 3) == (0, 0, 0)
        yield [
            tuple((a + j * p + j * (j - 1) // 2 * k) % 9 for a, p, k in zip(q, P, K))
            for j in range(4)
        ]


K = QQ.cyclotomic_field(9)
w = K.unit


def conv(M):
    Y = M.subs(r, 0)
    return Y.to_DM().convert_to(K) + (M.subs(r, 1) - Y).to_DM().convert_to(K) * (w**3)


T = conv(setup(1, r))


def q(v):
    return [
        [
            sum((w ** ((v[h] + 3 * h * (i - m)) % 9) for h in range(3)), K.zero)
            for m in range(3)
        ]
        for i in range(4)
    ]


def edge(j, l, h):
    A = [
        [
            sum((u[a] * v[d - a] for a in range(3) if 0 <= d - a <= 2), K.zero)
            for u in l
            for v in h
        ]
        for d in range(5)
    ]
    return DM.from_dok(
        {
            (16 * z + i, 16 * k + i): a
            for z, h in enumerate(A)
            for k, a in enumerate(h)
            if a
            for i in range(16)
        },
        (80, 256),
        K,
    ) * T.extract(
        [(i // (4**j)) + (i % (4**j)) * 4 ** (4 - j) for i in range(256)], range(16)
    )


cases9 = list(cases())
assert len(cases9) == 27
for v in cases9:
    l = list(map(q, v))
    l.append([[x * w ** (3 * i) for i, x in enumerate(f)] for f in l[0]])
    A = [edge(j, l[j], l[j + 1]) for j in range(4)]
    B = A[0].vstack(*A[1:])
    N = B.nullspace().transpose()
    assert N.shape[1] == {(0, 0, 0): 1, (0, 3, 6): 2, (0, 6, 3): 1}.get(v[0], 0)
    if N.shape[1]:
        W = T * N
        L = []
        for j in range(W.shape[1]):
            V = W[:, j : j + 1].to_dense()
            H = DM.from_list_flat(V.to_list_flat(), (16, 16), K)
            L.append(
                H + H.extract([4 * (i % 4) + i // 4 for i in range(16)], range(16))
            )
        assert L[0].hstack(*L[1:]).rank() == 1
print("27 rotating triples PASS")
