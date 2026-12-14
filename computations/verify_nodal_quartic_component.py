"""Branch-preserving node. Laurent identities and rational tangent certificate.
Run without -O under SymPy 1.14.
"""

import sympy as sy
from sympy import symbols, Matrix, factor, prod, expand, Poly, cancel

assert __debug__
from itertools import product


def comps():
    W = set(product(range(3), repeat=4))
    while W:
        start = min(W)
        H = {start: (0,) * 4}
        L = [start]
        bad = False
        cs = set()
        while L:
            w = L.pop()
            for i, k in enumerate(w):
                if k == 1:
                    continue
                c = 1 - k
                u = tuple(w[j] + c * (2 if j == i else (i + j) % 2) for j in range(4))
                if max(u) > 2 or min(u) < 0:
                    bad = True
                    continue
                v = tuple(H[w][j] + (c if i == j else 0) for j in range(4))
                if u in H:
                    cs.add(tuple(a - b for a, b in zip(H[u], v)))
                else:
                    H[u] = v
                    L.append(u)
        W -= H.keys()
        if not bad:
            yield H, cs


orbits = list(comps())
assert [(min(H), len(H)) for H, C in orbits] == [
    ((0, 0, 0, 0), 6),
    ((0, 0, 1, 1), 4),
    ((0, 1, 1, 0), 4),
    ((1, 1, 1, 1), 1),
]
for H, C in orbits[:3]:
    assert C == {(0,) * 4, (1, -1, 1, -1), (-1, 1, -1, 1)}
print("81 exponents: orbits 6,4,4,1")
D = symbols("D", nonzero=True)
a, b, c, d = symbols("a b c d")
x = symbols("x:4")


def calc(K, e):
    L = e * D
    f = (x[0] - L * x[3]) * prod(x[i] - x[i + 1] for i in range(3))
    q = [1, D, D**2 * K, D**3 * K]
    pars = [L, D, D**2 * K, D**3 * K / L]
    Q = sum(
        t * prod(r**n for r, n in zip(x, w)) * prod(r**n for r, n in zip(pars, v))
        for t, (H, _) in zip([a, b, c, d], comps())
        for w, v in H.items()
    )
    P = Poly(f * Q, *x).as_dict()
    for w, v in P.items():
        assert (
            expand(
                v - P[tuple(i % 4 for i in w)] * prod(r for r, i in zip(q, w) if i == 4)
            )
            == 0
        )
    return {w: v for w, v in P.items() if max(w) < 4}


def blocks(X):
    for j in range(2):
        pair = []
        for p in [0, 1]:
            I = [(i, k) for i in range(4) for k in range(4) if (i + k) % 2 == p]
            L = ([1, 2, 3, 5], [0, 1, 3, 5])[p]
            M = Matrix([[X.get(I[u] + I[v], 0) for v in L] for u in L])
            pair.append(M)
        yield pair
        X = {w[1:] + (w[0],): v for w, v in X.items()}


def unit(x):
    n, m = cancel(x).as_numer_denom()
    return all(
        p != 0 and not (p.free_symbols - {D}) and len(Poly(p, D).terms()) == 1
        for p in (n, m)
    )


for K, e in product([1, -1], repeat=2):
    X = calc(K, e)
    assert all(sum(w) % 2 == 0 for w in X)
    Z = K * D**2 * a * a - b * c
    schur = []
    for j, (M, N) in enumerate(blocks(X)):
        assert N[:2, :2].is_zero_matrix
        for B in (N[:2, 2:], N[2:, :2]):
            assert unit(B.det() / Z)
        assert unit(M[:2, :2].det() / a**2)
        P = M[2:, 2:] - M[2:, :2] * M[:2, :2].inv() * M[:2, 2:]
        schur.extend([cancel(a * x) for x in P])
        # At a=0 the two off-diagonal even blocks are both singular.
        for B in (M[:2, 2:], M[2:, :2]):
            assert unit(B.det() / (b * b - D * K**j * c * c))
    F = D * a * d - e * D * c * c - K * b * b
    assert unit(schur[0] / F)
    if (K, e) == (1, -1):
        assert all(cancel(p.subs(d, (b * b - D * c * c) / (D * a))) == 0 for p in schur)
    else:
        assert any(
            unit(p.subs(d, (e * D * c * c + K * b * b) / (D * a)) / Z) for p in schur
        )
    print("K, sign", K, e, "odd evaluation and Schur complement OK")

h = symbols("h", nonzero=True)
M = next(blocks(calc(1, 1)))[0].subs({a: 0, b: h * c, D: h**2})
assert expand(M.extract([0, 2, 3], [0, 2, 3]).det() - 2 * h**4 * c**2 * d) == 0
X = {w: v.subs({a: 0, b: h, c: 1, d: 0, D: h**2}) for w, v in calc(1, 1).items()}
for j in range(3):
    # First three edges, including the four odd relations.
    edge = Matrix(16, 16, lambda i, k: X.get(divmod(i, 4) + divmod(k, 4), 0))
    odd = Matrix.zeros(16, 4)
    t = h**(2*j)
    for col, coeff in enumerate([
        {1: 1, 4: -1, 14: t*(h*h-1)},
        {3: 1, 9: 1/(h*h)-1, 12: -1/(h*h)},
        {6: 1, 9: -1},
        {11: 1, 14: -1},
    ]):
        for row, value in coeff.items():
            odd[row, col] = value
    assert edge.row_join(odd).to_DM().to_field().rank() == 6
    for r, s in [(1, 3), (0, 2)]:
        R = Matrix(4, 4, lambda i, k: X.get((i, k, r, s), 0))
        assert R[0, 2] != 0 if r else R[3, 1] != 0
        R = R.applyfunc(cancel)
        for i, k in product(range(4), repeat=2):
            f = R[i, k] / (R[0, 2] if r else R[3, 1])
            g = (
                {
                    (0, 2): 1,
                    (1, 1): -(h + 1) / h,
                    (2, 0): 1 / h,
                    (3, 3): -(h + 1) * h ** (2 * j),
                }
                if r
                else {(1, 3): h, (2, 2): -h - 1, (3, 1): 1}
            )
            assert cancel(f - g.get((i, k), 0)) == 0
    X = {w[1:] + (w[0],): v for w, v in X.items()}
print("a=0, positive sign: three edges and the cubic minor OK")

# Affine rank locus, anchor reached by weights (-1,0,1,0).
X = {
    w: v.subs({a: 1, b: 0, c: 0, d: 0, D: sy.Rational(1, 4)})
    for w, v in calc(1, -1).items()
}
assert all(w.count(0) <= w.count(2) for w in X if X[w])
X = {w: v for w, v in X.items() if w.count(0) == w.count(2) and v}
assert len(X) == 28
W = sy.Matrix(16, 16, lambda i, j: X.get(divmod(i, 4) + divmod(j, 4), sy.S.Zero))
E = sy.Matrix(
    16, 16, lambda i, j: X.get((j % 4,) + divmod(i, 4) + (j // 4,), sy.S.Zero)
)
assert W.rank() == E.rank() == 6


def perp(M, shift):
    for u, v in product(M.T.nullspace(), M.nullspace()):
        K = sy.kronecker_product(u, v)
        yield K if not shift else K[[4 * (i % 64) + i // 64 for i in range(256)], :]


Q = sy.Matrix.hstack(*perp(W, False), *perp(E, True))

assert Q.shape == (256, 200)
assert sy.polys.matrices.DomainMatrix.from_Matrix(Q).rank() == 191
print("anchor: 28 words, affine tangent dimension 65")
# Change bases, rotate twice and translate labels on positions 0 and 2.
T = {}
for w, v in X.items():
    for eps in product([0, 1], repeat=4):
        u = tuple((i % 2) * 2 + j for i, j in zip(w, eps))
        T[u] = T.get(u, 0) + v * prod(
            (-1) ** eps[j] * 2**j for j, t in enumerate(w) if t >= 2
        )
V = {(k ^ 2, l, i ^ 2, j): v for (i, j, k, l), v in T.items() if v}
assert all(i ^ j ^ k ^ l == 1 for i, j, k, l in V)
for w in V:
    V[w] *= (-1) ** sum((q // 2) * (r % 2) for j, q in enumerate(w) for r in w[j + 1 :])
    V[w] *= [-2, 2, 1, -1][w[0]] * [sy.Rational(-1, 2), sy.Rational(1, 2), 1, -1][w[1]]
for (i, j, k, l), v in V.items():
    assert v == V[k, j, i, l] == V[i, l, k, j]
assert [
    Matrix(4, 4, lambda i, k: V.get((i, i ^ g, k, k ^ g ^ 1), 0)).rank()
    for g in range(4)
] == [2, 2, 1, 1]
print("negative component: inverse Klein twist and both swaps PASS")
