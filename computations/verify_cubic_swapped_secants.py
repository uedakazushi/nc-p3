"""Exact linear restrictions and diagonal rank. Python 3, SymPy 1.14, no -O."""

import sympy as s
from itertools import product
from math import prod

l = s.Symbol("l")
W = list(product(range(2), repeat=4))


def test(L, M):
    def point(a):
        return s.Matrix([1, a] if a is not None else [0, 1])

    def rows():
        for p, q in L:
            a = point(p)
            b = point(q)
            for i in range(4):
                X = [a, b, a, b]
                if i == 0:
                    X[3] = M.adjugate() * b
                if i == 3:
                    X[1] = M * b
                if i >= 2:
                    X[2] = M * a
                for h in [2, 3]:
                    for j in range(2):
                        Y = X.copy()
                        Y[h] = s.eye(2)[:, j]
                        yield [prod(Y[r][w[(r + i) % 4]] for r in range(4)) for w in W]

    return s.Matrix(list(rows()))


L = [(0, None), (None, 0), (1, l), (l, 1)]
M = s.Matrix([[l, -1], [l, -l]])
A, B = s.symbols("A B")
sets = [
    (L, M),
    ([(0, None), (None, 0), (1, -1), (-1, 1)], s.Matrix([[1, -1], [1, 1]])),
    ([(0, None), (None, 0), (1, None), (None, 1)], s.Matrix([[1, 0], [1, -1]])),
]


def form(v, M):
    x, y, z, t = X = s.symbols("x y z t")
    P = sum(c * prod(a**b for a, b in zip(X, w)) for w, c in zip(W, v))
    return s.Poly(
        P
        * (x - y)
        * (y - z)
        * (z - t)
        * (x * (M[0, 0] + M[0, 1] * t) - M[1, 0] - M[1, 1] * t),
        *X
    ).as_dict()


def diagonal(C):
    N = s.Matrix(16, 16, lambda p, q: C.get(divmod(p, 4) + divmod(q, 4), 0))
    H = N + N[[4 * (j % 4) + j // 4 for j in range(16)], :]
    assert H.rank() == 1
    # A nonzero entry gives polynomial identities also at its zeros.
    k = next(j for j, v in enumerate(H) if v != 0)
    p, q = divmod(k, 16)
    assert (H[p, q] * H - H[:, q] * H[p, :]).applyfunc(s.expand).is_zero_matrix


for j, (L, M) in enumerate(sets):
    Z = test(L, M)
    I = [0, 1, 2, 4, 5, 6, 9, 10, 13, 14, 16, 31, 34, 38]
    J = list(range(14)) if j != 2 else [k for k in range(16) if k not in (0, 12)]
    assert s.factor(Z.extract(I, J).det()) == [-(l**7) * (l - 1), -2, -1][j]
    u, v = Z.nullspace()
    K = sorted(set(range(16)) - set(J))
    assert s.Matrix.hstack(u, v)[K, :] == s.eye(2)
    assert (Z * s.Matrix.hstack(u, v)).applyfunc(s.expand).is_zero_matrix
    assert all(s.denom(s.cancel(q)) == 1 for q in list(u) + list(v))
    diagonal(form(A * u + B * v, M))
    print("chord pattern", j, "linear rank 14, diagonal rank <=1")

M = s.Matrix([[0, 1], [1, 0]])
H = test([(0, 0), (None, None)], M)
I = [0, 1, 2, 7, 11, 15, 19, 22]
J = [0, 1, 3, 7, 8, 12, 14, 15]
assert H.extract(I, J).det() == 1
par = s.symbols("p:8")
V = [j for j in range(16) if j not in J]
v = s.Matrix([0 if j in J else par[V.index(j)] for j in range(16)])
assert (H * v).is_zero_matrix
C = form(v, M)
polys = []
for j in [0, 1]:
    for p, q in [(0, 1), (3, 2)]:
        for r, l0 in product(range(4), repeat=2):
            if C.get((p, q, r, l0), 0) == 0:
                polys.append(C.get((q, q, r, l0), 0))
    C = {w[1:] + w[:1]: q for w, q in C.items()}
sol = list(s.linsolve(polys, *par))
assert sol == [(par[7], par[7], par[5], par[5], par[5], par[5], par[7], par[7])]
diagonal(form(v.subs(dict(zip(par, sol[0]))), M))
print("two tangents, derivative equations and diagonal rank <=1")
