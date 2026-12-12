"""Tangent conics and the planar double pair, with exact rank certificates."""

from sympy import symbols, S, Matrix, expand, kronecker_product, factor, cancel, prod
from itertools import product
import sympy as sy

assert __debug__


def Kmat(q, t, b, r, swap):
    # branches [1+q_i*t, t,t^2,±t^2] -> [1+(b+q_j*r)t+(b^2+...) t^2,...]
    x = symbols("x")
    rows = []
    for i in [1, -1]:
        B = (1 + b * x) if i == -1 else S.One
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
    return Matrix.hstack(*Matrix(rows).nullspace())


def solve(D, r):
    M = [Kmat(i * D, (i + 1) * D, 0, 1, 1) for i in range(3)] + [
        Kmat(3 * D, 0, 2 * D, r, -1)
    ]
    G = kronecker_product(M[0], M[2]).row_join(
        kronecker_product(M[1], M[3])[[4 * (i % 64) + i // 64 for i in range(256)], :]
    )
    return G, M


r = symbols("r", nonzero=True)
G, M = solve(0, r)
assert G.shape == (256, 128)
# The two frames of the twisted last relation space have Laurent entries.
for B in M:
    assert all(len(sy.Poly(v.as_numer_denom()[1], r).terms()) == 1 for v in B)
    for i in range(8):
        assert list(sy.eye(8)[i, :]) in B.tolist()
I = G.subs(r, 3).T.rref()[1]
J = G[list(I), :]
L = J.subs(r, 3).rref()[1]
assert len(I) == len(L) == 127
assert (
    cancel(
        J[:, L].det(method="domain-ge")
        - 4 * (r - 1) ** 4 * (r + 1) ** 4 * (r**2 + 1) / r**10
    )
    == 0
)
v = G.nullspace()
assert len(v) == 1
assert Matrix(8, 8, v[0][:64, :]).rank() == 4
print("twisted last cut: rank 127 minor and unique generic line")

ix = [22, 27, 42, 107]
a, b, c, d = symbols("a b c d")
p = Matrix([a, b, c, d])


def frame(D):
    G, M = solve(D, -1)
    W = Matrix.hstack(*G.nullspace())
    assert W.shape == (128, 4)
    Q = kronecker_product(M[0], M[2]) * W[:64, :]
    Z = Q[ix, :].inv() * sy.diag(-1, 1, 1, 1)
    return Q * Z, W * Z, M


Q0, W0, M0 = frame(0)
Q1, W1, M1 = frame(1)
weight = lambda k: sum([0, 1, 2, 2][k // 4**j % 4] for j in range(4))
assert [weight(i) for i in ix] == [4, 5, 6, 7]
for i, j in product(range(256), range(4)):
    n = weight(i) - weight(ix[j])
    assert not Q1[i, j] or n >= 0
    assert Q0[i, j] == (Q1[i, j] if n == 0 else 0)
for D, W, M in [(0, W0, M0), (1, W1, M1)]:
    A, B = [Matrix(8, 8, (W * p)[j : j + 64, :]) for j in (0, 64)]
    R = M[0] * A
    H = R[1, 3] * R[3, 6] - R[1, 6] * R[3, 3]
    assert all(R[i, j] == 0 for i in [1, 3] for j in range(8) if j not in [3, 6])
    F = D**2 * a * b - 3 * D * a * c - 2 * a * d + D * b * b - 4 * b * c
    print(D, factor(H))
    for U in [A, B]:
        u = cancel(U.det(method="domain-ge") / (F * H) ** 2)
        assert u != 0 and not u.free_symbols
        print("det factor", u)
        RR = U.subs(d, (D**2 * a * b - 3 * D * a * c + D * b * b - 4 * b * c) / (2 * a))
        assert RR.rank(iszerofunc=lambda x: cancel(x) == 0) == 6
print("both quadrics and their flat limit OK")
P = Q0 * Matrix([1, 1, -4, 8])
W = Matrix(16, 16, P)
E = Matrix(16, 16, lambda i, j: P[64 * (j % 4) + 4 * i + j // 4])
assert W.rank() == E.rank() == 6


def perp(M, shift):
    for u, v in product(M.T.nullspace(), M.nullspace()):
        K = sy.kronecker_product(u, v)
        yield K if not shift else K[[4 * (i % 64) + i // 64 for i in range(256)], :]


Q = sy.Matrix.hstack(*perp(W, False), *perp(E, True))

assert Q.shape == (256, 200)
assert sy.polys.matrices.DomainMatrix.from_Matrix(Q).rank() == 191

U = Matrix([[1, 0, 0, 4], [0, 1, 1, 0], [0, 0, 0, 1], [0, S.Half, -S.Half, 0]])
A = kronecker_product(U, U)
Z = A.T * W * A
label = [0, 1, 3, 2]
X = {
    tuple(label[j] for j in (i // 4, i % 4, k // 4, k % 4)): v
    for (i, k), v in Z.todok().items()
}
T = {}
for w, v in X.items():
    for eps in product([0, 1], repeat=4):
        u = tuple((i % 2) * 2 + j for i, j in zip(w, eps))
        T[u] = T.get(u, 0) + v * prod((-1) ** eps[j] for j, t in enumerate(w) if t >= 2)
V = {(i ^ 2, j, k ^ 2, l): v for (i, j, k, l), v in T.items() if v}
assert all(i ^ j ^ k ^ l == 1 for i, j, k, l in V)
for w in V:
    V[w] *= (-1) ** sum((q // 2) * (r % 2) for j, q in enumerate(w) for r in w[j + 1 :])
    V[w] *= (-1) ** (w[0] + w[1])
for (i, j, k, l), v in V.items():
    assert v == V[k, j, i, l] == V[i, l, k, j]
assert [
    Matrix(4, 4, lambda i, k: V.get((i, i ^ g, k, k ^ g ^ 1), 0)).rank()
    for g in range(4)
] == [2, 2, 1, 1]
print("negative component: inverse Klein twist and both swaps PASS")


# Double pair. A local jet of degree up to four must vanish on
# the four Segre graphs. The wrap exchanges axes with a unit R.
def test(n):
    R = symbols("R")
    W = [w for w in product(range(4), repeat=4) if sum(i.bit_count() for i in w) == n]
    rows = []
    for j in range(4):
        eq = {}
        for k, w in enumerate(W):
            i = w[j]
            t = w[(j + 1) % 4]
            if j == 3:
                t = ((t % 2) << 1) + (t // 2)
            key = (w[(j + 2) % 4], w[(j + 3) % 4], i % 2 + t % 2, i // 2 + t // 2)
            eq.setdefault(key, [0] * len(W))[k] = R if j == 3 and t % 2 else 1
        rows += eq.values()
    M = Matrix(rows)
    _, I = M.T.subs(R, 7).rref()

    assert len(I) == len(W)
    m = factor(M[list(I), :].det(method="domain-ge"))
    assert m == [1, 1, -1, R, R**2][n]
    print(n, len(I), m)


for n in range(5):
    test(n)
print("double pair jets PASS")
