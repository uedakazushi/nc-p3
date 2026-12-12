"""Digon calculation over Laurent monomials and QQ(h,a,b,d). Run without -O."""

from sympy import symbols, S, Matrix, factor, cancel, prod
from itertools import product

assert __debug__


def equations():
    for j in range(4):
        for others in product(range(4), repeat=2):
            for s in range(0, 4, 2):
                for t in range(5):
                    terms = []
                    for a in range(3):
                        b = t - a
                        if 0 <= b <= 2:
                            w = [None] * 4
                            w[j] = (s + a) % 4
                            w[(j + 1) % 4] = (s + b + 2 * (j == 3)) % 4
                            w[(j + 2) % 4], w[(j + 3) % 4] = others
                            terms.append(tuple(w))
                    yield terms


def support():
    W = set(product(range(4), repeat=4))
    while True:
        n = len(W)
        for eq in equations():
            L = W.intersection(eq)
            if len(L) == 1:
                W -= L
        if len(W) == n:
            return W


def classes():
    S = support()
    L = [S.intersection(t) for t in equations()]
    assert all(len(t) in (0, 2) for t in L)
    while S:
        C = {min(S)}
        for i in range(len(S)):
            for t in L:
                if C & t:
                    C |= t
        yield C
        S -= C


D, K, r, s = symbols("D K r s", nonzero=True)
q = [S.One, D, D**2 * K, D**3 * K]


def eqs():
    for j in range(4):
        for others in product(range(4), repeat=2):
            for i in range(0, 4, 2):
                for t in range(5):
                    terms = {}
                    for a in range(3):
                        b = t - a
                        if 0 <= b <= 2:
                            w = [None] * 4
                            w[j] = (i + a) % 4
                            w[(j + 1) % 4] = (i + b + 2 * (j == 3)) % 4
                            w[(j + 2) % 4], w[(j + 3) % 4] = others
                            c = (
                                (q[j] if not i and a == 2 else S.One)
                                * (q[(j + 1) % 4] if not i and b == 2 else S.One)
                                * (((s if i else r) ** b) if j == 3 else S.One)
                            )
                            terms[tuple(w)] = c
                    yield terms


C = list(classes())


def build():
    assert len(support()) == 80
    assert [len(c) for c in C] == [32, 32, 8, 8]
    assert [min(c) for c in C] == [
        (0, 1, 1, 1),
        (0, 1, 1, 3),
        (0, 1, 3, 1),
        (0, 3, 1, 3),
    ]
    assert all(sum(i % 2 for i in w) in (1, 3) for w in support())
    ans = {}
    for c, x in zip(C, symbols("a b c d")):
        X = {min(c): x}
        cond = set()
        es = [[(w, t) for w, t in e.items() if w in c] for e in eqs() if set(e) & c]
        for _ in range(10):
            for (u, a), (v, b) in es:
                if v in X:
                    u, v, a, b = v, u, b, a
                if u in X:
                    if v in X:
                        cond.add(-a * X[u] / b / X[v])
                    else:
                        X[v] = -a * X[u] / b
        assert len(X) == len(c)
        assert r * s / D**2 in cond and cond <= {S.One, r * s / D**2, D**2 / (r * s)}
        ans.update(X)
    return ans


a, b, c, d = symbols("a b c d")
h = symbols("h", nonzero=True)
H = build()
print("640 coefficient equations, four classes, rs=D^2")


def rotate(w):
    return w[1:] + ((w[0] + 2) % 4,)


def cut(X):
    return Matrix(
        [
            [X.get((i, (i + 2) % 4, j, (j + 1) % 4), 0) for j in range(4)]
            for i in range(4)
        ]
    )


for e in (-1, 1):
    X = {w: v.subs({s: D, r: D, K: e}) for w, v in H.items()}
    for eq in eqs():
        assert (
            sum(
                X.get(w, 0) * v.subs({s: D, r: D, K: e}) for w, v in eq.items()
            ).expand()
            == 0
        )
    U = a * a - e * D**2 * b * c
    V = D * b * b - e * a * d
    for j in range(4):
        M = cut(X)
        assert M.subs({a: 0, b: 0}).rank() <= 2
        assert cancel((D**8 * M.det()) ** 2 - (U**2 - (e**j) * D**3 * V**2) ** 2) == 0
        if e == -1:
            assert M.subs({c: -a * a / (D**2 * b), d: -D * b * b / a}).rank() <= 2
        X = {rotate(w): v for w, v in X.items()}
    print("K", e, "both cuts and reversed blocks OK")

X = {w: v.subs({s: D, r: D, K: 1}) for w, v in H.items()}
# Half-period. Ratios of corresponding words are Laurent monomials in D only.
W = sorted(X)
G = Matrix([[int(i == j) for i in w for j in range(4)] for w in W])
ratios = [cancel(X[rotate(rotate(w))] / X[w]) for w in W]
powers = Matrix([v.as_powers_dict()[D] for v in ratios])
assert all(v == D**k for v, k in zip(ratios, powers))
assert G.rank() == G.row_join(powers).rank()
print("two-step diagonal equivalence, letter rank", G.rank())


def trans(X):
    XX = {}
    for w, v in X.items():
        for eps in product([0, 1], repeat=4):
            u = tuple((i % 2) * 2 + j for i, j in zip(w, eps))
            XX[u] = XX.get(u, 0) + v * prod(
                (-1) ** eps[j] * h**j for j, t in enumerate(w) if t >= 2
            )
    return {w: factor(v) for w, v in XX.items() if factor(v) != 0}


# Irreducible cover on the dense chart b != 0.
X = {
    w: factor(
        v.subs(D, h**2).subs(c, (a**2 - h**3 * (h**2 * b**2 - a * d)) / (h**4 * b))
    )
    for w, v in X.items()
}
XX = trans(X)
assert all((i ^ j ^ k ^ l) == 2 for i, j, k, l in XX)
assert len(XX) == 64
for j in range(2):
    ranks = []
    for g in range(4):
        M = Matrix([[XX[i, i ^ g, k, k ^ g ^ 2] for k in range(4)] for i in range(4)])
        ranks.append(M.rank(iszerofunc=lambda x: cancel(x) == 0))
    assert ranks == [1, 2, 1, 2]
    print("Klein cut", j, ranks)
    XX = {w[1:] + (w[0],): v for w, v in XX.items()}
print("PASS")
