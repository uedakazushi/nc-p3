"""Fixed nodes of the quartic digon. SymPy 1.14, assertions enabled."""

from pathlib import Path
import runpy
from itertools import product
import sympy as sy
from quartic_plane_test import plane_check

D, K, r, s = sy.symbols("D K r s", nonzero=True)


def eqs(swap=False):
    q = [sy.S.One, D, K * D**2, K * D**3]
    for j in range(4):
        for i in (0, 2):
            for p in product(range(4), repeat=2):
                for n in range(5):
                    h = {}
                    for a in range(3):
                        b = n - a
                        if b < 0 or b > 2:
                            continue
                        w = [(i + a) % 4, (i + b) % 4, *p]
                        z = sy.S.One
                        if i == 0 and a == 2:
                            z *= q[j]
                        if i == 0 and b == 2:
                            z *= q[(j + 1) % 4]
                        if j == 3:
                            if swap:
                                w[1] = (-w[1]) % 4
                            z *= (s if i else r) ** (2 - b if swap else b)
                        h[tuple(w[-j:] + w[:-j])] = z
                    yield h


def elim(swap):
    L = list(eqs(swap))
    W = set(product(range(4), repeat=4))
    while True:
        n = len(W)
        for h in L:
            if len(h.keys() & W) == 1:
                W -= h.keys()
        if n == len(W):
            break
    L = [{w: v for w, v in h.items() if w in W} for h in L]
    G = {}
    for h in L:
        if len(h) != 2:
            continue
        (a, u), (b, v) = h.items()
        G.setdefault(a, []).append((b, -u / v))
        G.setdefault(b, []).append((a, -v / u))
    C = {}
    H = {}
    while W:
        a = min(W)
        c = {a: sy.S.One}
        Q = [a]
        cond = set()
        for j in Q:
            for k, m in G.get(j, []):
                if k not in c:
                    c[k] = c[j] * m
                    Q.append(k)
                else:
                    cond.add(m * c[j] / c[k])
        C[a] = c
        H[a] = cond - {sy.S.One}
        W -= c.keys()
    return C, H, [z for z in L if len(z) > 2]


a, b, c, d, e = sy.symbols("a b c d e")


def prep():
    C, H, T = elim(False)
    V = {}
    for j, (u, q) in enumerate(C.items()):
        x = [a, b, c][j] if j < 3 else sy.Symbol("x" + "".join(map(str, u)))
        for w, h in q.items():
            V[w] = x * h
    assign = {}
    L = []
    for t in T:
        p = sum(z * V[w] for w, z in t.items())
        (x,) = [k for k in p.free_symbols if str(k)[0] == "x"]
        assert unit(p.coeff(x))
        g = (x - p / p.coeff(x)).expand()
        if x in assign:
            L.append((g - assign[x]).subs(s, D**2 / r))
        else:
            assign[x] = g
    assert len(assign) == 14 and all(sy.factor(u) == 0 for u in L)
    return V, assign


def final():
    V, R = prep()
    return {
        w: x.subs(R).subs({s: D**2 / r, sy.Symbol("x1313"): d, sy.Symbol("x3131"): e})
        for w, x in V.items()
    }


def blocks(V):
    for j in range(2):
        for p in [2, 1]:
            yield sy.Matrix(
                4, 4, lambda u, v: V.get((u, (u + p) % 4, v, (v + p) % 4), 0)
            )
        V = {w[1:] + w[:1]: x for w, x in V.items()}


def make(D0, K0, S0):
    C, H, T = elim(True)
    V = {}
    for j, (u, q) in enumerate(C.items()):
        x = (
            [a, b][j]
            if j < 2
            else 0 if len(q) == 8 else sy.Symbol("x" + "".join(map(str, u)))
        )
        for w, h0 in q.items():
            V[w] = x * h0.subs({s: S0 / r, K: K0, D: D0})
    assign = {}
    L = []
    for t in T:
        p = sum(z.subs({s: S0 / r, K: K0, D: D0}) * V[w] for w, z in t.items())
        (x,) = [k for k in p.free_symbols if str(k)[0] == "x"]
        assert unit(p.coeff(x))
        g = (x - p / p.coeff(x)).expand()
        if x in assign:
            L.append((g - assign[x]))
        else:
            assign[x] = g
    assert len(assign) == 16 and all(sy.factor(u) == 0 for u in L)
    return {w: x.subs(assign) for w, x in V.items()}


def unit(x):
    p, q = sy.cancel(x).as_numer_denom()
    return all(
        z
        and not z.free_symbols - {D, r, s, K}
        and len(sy.Poly(z, D, r, s, K).terms()) == 1
        for z in (p, q)
    )


def zero(x):
    return sy.cancel(x) == 0


def check(V, swap, rep):
    assert len(list(eqs(swap))) == 640
    for h0 in eqs(swap):
        assert zero(sum(z.subs(rep) * V.get(w, 0) for w, z in h0.items()))
    assert all(sum(w) % 2 == 0 for w, z in V.items() if z != 0)


for swap in [False, True]:
    C, H, T = elim(swap)
    assert len(T) == 32
    assert {w for w, k in C.items() if len(k) == 1} == set(product([1, 3], repeat=4))
    assert all(unit(z) for k in C.values() for z in k.values())
    if not swap:
        assert [(w, len(k)) for w, k in C.items() if len(k) > 1] == [
            ((0, 1, 1, 2), 26),
            ((0, 1, 2, 3), 12),
            ((0, 2, 3, 1), 12),
        ]
        for w, k in C.items():
            assert H[w] == ({D**2 / (r * s), r * s / D**2} if len(k) > 1 else set())
    else:
        assert [(w, len(k)) for w, k in C.items() if len(k) > 1] == [
            ((0, 1, 1, 2), 25),
            ((0, 1, 2, 3), 25),
            ((0, 1, 3, 1), 8),
            ((1, 2, 3, 1), 8),
        ]
        for w, k in C.items():
            assert H[w] == ({s / r, r / s} if len(k) == 8 else set())
print("singleton elimination, Laurent ratios, cycle conditions PASS")


def node(V, Z):
    N = sy.Matrix(2, 16, lambda i, j: V.get((0, 2 * i + 1) + divmod(j, 4), 0))
    assert any(
        unit(q / Z) for q in (N[:, [i, j]].det() for i in range(16) for j in range(i))
    )
    assert all(
        zero(q) or unit(q / Z)
        for q in (N[:, [i, j]].det() for i in range(16) for j in range(i))
    )


V = final()
h = sy.Symbol("h", nonzero=True)
for k in [1, -1]:
    Q = {w: z.subs(K, k) for w, z in V.items()}
    check(Q, False, {K: k, s: D**2 / r})
    Z = a * a + b * c
    node(Q, Z)
    for j, M in enumerate(blocks(Q)):
        if j % 2:
            assert unit(M.det() / Z**2)
            continue
        I = [0, 2]
        J = [1, 3]
        assert unit(M[I, I].det() / a**2)
        S = M[J, J] - M[J, I] * M[I, I].inv() * M[I, J]
        assert unit(S[0, 1] * a / Z / (D * (k if j == 0 else 1) + r))
        for m in [M[I, J], M[J, I]]:
            assert unit(m.det() / (D**3 * (k if j else 1) * b * b - c * c))
        if k == 1:
            R = S.subs(r, -D)
            assert zero(R[0, 1]) and zero(R[1, 0])
            P = [a * D * d - c * c + D**3 * b * b, a * e + c * c - D**3 * b * b]
            if j:
                P.reverse()
            assert all(unit(a * R[u, u] / P[u]) for u in [0, 1])
            B = M.subs({a: 0, D: h * h, c: h**3 * b})
            if not j:
                assert any(
                    zero(
                        B.minor_submatrix(i, l).det() + b * b * h * h * (d * h * h + e)
                    )
                    for i, l in product(range(4), repeat=2)
                )
print("preserved branches, node evaluation and both Schur complements PASS")


def matrix(V):
    return sy.Matrix(16, 16, lambda i, j: V.get(divmod(i, 4) + divmod(j, 4), 0))


def rot(V):
    return {w[1:] + w[:1]: x for w, x in V.items()}


Y = {
    w: z.subs({K: 1, D: h * h, c: h**3 * b, a: 0, e: -h * h * d}, simultaneous=True)
    for w, z in V.items()
}
plane_check(matrix(Y), 1)
L = sy.diag(1, h, 1, 1)
for _ in range(2):
    M = matrix(Y)
    Y = rot(Y)
    N = matrix(Y)
    assert (sy.kronecker_product(L, L) * M).row_join(N).rank() == 6
print("exceptional branch: simultaneous one-step transport PASS")
X = {w: z.subs({D: 4, K: 1, r: -4, a: 1, b: 0, c: 0, d: 0, e: 0}) for w, z in V.items()}
P = runpy.run_path(str(Path(__file__).with_name("verify_nodal_quartic_component.py")))[
    "X"
]
for w in product(range(4), repeat=4):
    assert -X.get(w, 0) * sy.Integer(4) ** (
        -sum(j for j, x in enumerate(w) if x == 1)
    ) == P.get(tuple(-i % 4 for i in w), 0)
print("negative anchor, all 256 coefficients PASS")
for d0, k, l in product([1, -1], repeat=3):
    V = make(d0, k, l)
    check(V, True, {D: d0, K: k, s: l / r})
    Z = a * a - l * b * b
    node(V, Z)
    M, N = list(blocks(V))[:2]
    R, T = [
        sy.Matrix(4, 4, lambda u, v: V.get(((-v - p) % 4, u, (u + p) % 4, v), 0))
        for p in [2, 1]
    ]
    assert unit(N.det() / Z**2) and unit(T.det() / Z**2)
    if d0 == -1:
        assert unit(M.det() / Z**2)
    elif k == -1:
        assert unit(R.det() / Z**2)
    else:
        for Q, B in [(M, a * r + b), (R, a + b * r)]:
            assert any(
                unit(Q.minor_submatrix(i, j).det() / (Z * B))
                for i, j in product(range(4), repeat=2)
            )
        if l == -1:
            for m in [1, -1]:
                Y = matrix(V).subs({a: 1, b: -m, r: m})
                assert (Y + Y[[4 * (j % 4) + j // 4 for j in range(16)], :]).rank() == 1
print("exchanged branches, both cuts, signs and diagonal rank PASS")
