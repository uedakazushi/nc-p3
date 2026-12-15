# 二移動の二乗の位数と五十検査

[主原稿](../../sections/formal_half_bound.tex)。周期が2を割るかどうかの検査であり、最小周期1の判定には別に一移動を使う。剰余体が基礎体である完備Noether局所環も扱う。

* 有限二冪化の後、法8と必要な法16の持ち上げで検査する。元の位数が16より大きくても、小さい法で核の偶奇条件が通れば元の指数を同時に偶数にできる。法16で係数比の矛盾を使うときには元の比を対応する冪に上げる。
* 整数核には行Hermite標準形へのユニモジュラー変換を使う。零行に対応する行は整数核の基底であり、その法2線型包を全列挙する。法2だけで方程式を解くこととは異なる。
* 二文字の対角指標は偶奇の和を法 n で取る。関係の重複度、閉点での評価とKoszul指標の非負性は必要条件である。二切断の階数1のブロックには各々支持の直積条件を課す。最後の指数行列の列は32語と倍率の指数一つ。逆指標の二文字との交換と階数1の二次小行列式を使う。
* 最後のループの G が原始根を固定し始点を保持した順序付き指数対を与える。各 n の原始 n 乗根をこの指数に上げて対角へ並べ、別に恒等対を足す。五十組は十分な候補であり、実現される型の個数ではない。

Python と python-flint を使い、全て整数で検査する。

```sh
python3 -P - <<'PY'
from itertools import combinations_with_replacement as comb, product
from collections import Counter
from flint import fmpz_mat
from itertools import combinations

assert __debug__


def canonical(X, Y, n):
    for u in range(1, n, 2):
        for A, B in ((X, Y), (Y, X)):
            for c in set(A):
                yield (
                    tuple(sorted((a - c) * u % n for a in A)),
                    tuple(sorted((b + c) * u % n for b in B)),
                )


# Return the common multiplicity caps only when no parity lift was found.
def test(X, Y, n):
    p = Counter(X)
    q = Counter(Y)
    cap = {}
    for t in range(n):
        rect = [(p[a], q[(t - a) % n]) for a in p if (t - a) % n in q]
        if rect:
            cap[t] = sum(a * b for a, b in rect) - max(a + b - 1 for a, b in rect)
        else:
            cap[t] = 0
    m = [min(cap[t], cap[-t % n]) for t in range(n)]
    if sum(m) < 6:
        return
    for a, v in p.items():
        if sum(min(q[b], m[(a + b) % n]) for b in q) < 3:
            return
    for b, v in q.items():
        if sum(min(p[a], m[(a + b) % n]) for a in p) < 3:
            return
    rows = set()
    xp = list(p)
    yp = list(q)
    for a, b, c, d in product(p, q, p, q):
        if (a + b + c + d) % n != 0 or not m[(a + b) % n] or not m[(b + c) % n]:
            continue
        rows.add(
            tuple(
                [int(a == i) + int(c == i) for i in xp]
                + [int(b == i) + int(d == i) for i in yp]
            )
        )
    if not rows:
        return
    if parity(rows, xp + yp):
        return
    return tuple(m)


# The zero rows of H select a Z-basis of the kernel from the unimodular T.
def parity(rows, exp):
    A = fmpz_mat(list(rows))
    H, T = A.transpose().hnf(transform=True)
    null = [T.tolist()[j] for j, v in enumerate(H.tolist()) if not any(v)]
    target = tuple(i % 2 for i in exp)
    for w in product(range(2), repeat=len(null)):
        if all(
            sum(v * t[i] for v, t in zip(w, null)) % 2 == z
            for i, z in enumerate(target)
        ):
            return True
    return False


def reps(n):
    for X in comb(range(n), 4):
        if X[0] != 0:
            continue
        for Y in comb(range(n), 4):
            if not any((y | x) % 2 for x in X for y in Y):
                continue
            r = test(X, Y, n)
            if r and (X, Y) == min(canonical(X, Y, n)):
                yield X, Y, r


def add(v, a, b, e, n):
    for j in a:
        for i, c in enumerate(b):
            v[(i + j) % n] += e * c


def positive(X, Y, U, V, n, N):
    H = [[[1] + [0] * (n - 1)] for i in range(2)]
    for d in range(1, N + 1):
        for a in range(2):
            z = [0] * n
            for i, b in enumerate(
                [(X, Y)[a], (U, V)[a], [-t for t in (Y, X)[a]], [0]][:d]
            ):
                add(z, b, H[(a + i + 1) % 2][d - i - 1], (-1) ** i, n)
            if min(z) < 0:
                return False
            H[a].append(z)
    return True


def examine(data, n, N=24):
    p = []
    for X, Y, m in data:
        L = []
        for u in comb(range(1 + n // 2), 3):
            r = tuple(sorted(t for j in u for t in [j, -j % n]))
            if any(c > m[a] for a, c in Counter(r).items()):
                continue
            if not all(
                sum(min(c, r.count((a + b) % n)) for b, c in Counter(Z).items()) >= 3
                for A, Z in [(X, Y), (Y, X)]
                for a in set(A)
            ):
                continue
            L.append(r)
        for u, v in product(L, repeat=2):
            if positive(X, Y, u, v, n, N):
                p.append((X, Y, u, v))
    return p


# Start at modulus 8, even when the actual exponent is much larger.
pool8 = list(reps(8))
R8 = examine(pool8, 8)
lifts = set()
for X, Y in set(r[:2] for r in R8):
    for z in product((0, 8), repeat=7):
        x = (0,) + tuple(a + b for a, b in zip(X[1:], z[:3]))
        y = tuple(a + b for a, b in zip(Y, z[3:]))
        lifts.add(min(canonical(x, y, 16)))
pool16 = [(x, y, test(x, y, 16)) for x, y in sorted(lifts) if test(x, y, 16)]
R16 = examine(pool16, 16)
print("mod 8", len(pool8), len(R8), len(set(q[:2] for q in R8)))
print("lifts", len(lifts), "mod 16", len(pool16), len(R16))
R = [q for q in R8 if any(a % 2 for a in q[0]) or len(set(b % 2 for b in q[1])) > 1]
assert len(R) == 1 and len(R16) == 2
for n, rows in [(8, R), (16, R16)]:
    for X, Y, U, V in rows:
        print(n, X, Y, U)
        assert U == V and len(set(U)) == 6
        A = {(i, j): (x + y) % n for i, x in enumerate(X) for j, y in enumerate(Y)}
        P = {t: [a for a in A if A[a] == t] for t in U}

        def valid(S):
            return all(sum(a[p] == i for a in S) >= 3 for p in (0, 1) for i in range(4))

        def words(S):
            return {a + b for a, b in product(S, repeat=2) if (A[a] + A[b]) % n == 0}

        def swap(w):
            i, j, k, l = w
            return i, l, k, j

        full = words(set(a for a in A if A[a] in U))
        assert {swap(w) for w in full} == full and len(full) == 32
        survived = []
        sets = [
            [q for r in range(2, len(L) + 1) for q in combinations(L, r)]
            for L in P.values()
        ]
        for blocks in product(*sets):
            S = {a for B in blocks for a in B}
            if not valid(S):
                continue
            W = words(S)
            T = {swap(w)[:2] for w in W}
            if not valid(T) or {A[a] for a in T} != set(V):
                continue
            if min(Counter(A[a] for a in T).values()) < 2:
                continue
            if {swap(w) for w in W} != words(T):
                continue
            survived.append(len(W))
            if W != full:
                assert S == T and set(a for a in A if A[a] in U) - S == {(1, 1)}
                assert len(W) == 28
                assert all(
                    int((i, j) == (1, 1)) + int((k, l) == (1, 1))
                    == int((i, l) == (1, 1)) + int((k, j) == (1, 1))
                    == 1
                    for i, j, k, l in full - W
                )
                assert {(k, l) for i, j, k, l in full - W if (i, j) == (1, 1)} == {
                    (1, 2),
                    (2, 1),
                }
                H = [
                    [int(h == i) + int(h == k) for h in range(4)]
                    + [int(h == j) + int(h == l) for h in range(4)]
                    for i, j, k, l in W
                ]
                assert parity(H, X + Y)
        F = sorted(full)
        eq = []

        def relation(plus, minus, e):
            assert all(w in full for w in plus + minus)
            eq.append([plus.count(w) - minus.count(w) for w in F] + [e % n])

        for i, j, k, l in F:
            relation([(k, l, i, j)], [(i, j, k, l)], X[k] + Y[l])
            for a, b, c, d in F:
                lhs = [(i, j, k, l), (a, b, c, d)]
                if A[i, j] == A[a, b]:
                    relation(lhs, [(i, j, c, d), (a, b, k, l)], 0)
                if A[k, j] == A[c, b]:
                    relation(lhs, [(i, b, c, l), (a, j, k, d)], 0)
        h = fmpz_mat(eq).hnf()
        assert any(not any(r[:-1]) and r[-1] % n == n // 2 for r in h.tolist())
        print("support sizes", sorted(survived), "phase", n // 2)


# Keep the specified starting position and a fixed primitive root.
def ordered(X, Y, n):
    return min(
        (tuple(sorted((a - c) % n for a in X)), tuple(sorted((b + c) % n for b in Y)))
        for c in set(X)
    )


for n in (2, 4, 8):
    cand = examine(list(reps(n)), n) if n != 8 else [q for q in R8 if q not in R]
    L = set(q[:2] for q in cand)
    G = sorted({ordered(x, y, n) for X, Y in L for x, y in canonical(X, Y, n)})
    assert (len(cand), len(L), len(G)) == {
        2: (7, 4, 4),
        4: (20, 12, 20),
        8: (10, 6, 25),
    }[n]
    assert all(x[0] == 0 for x, y in G)
    if n == 8:
        assert all(all(a % 2 == 0 for a in x) and all(b % 2 for b in y) for x, y in G)
    print(n, len(cand), len(L), len(G))
    # G lists the ordered pairs. Add the identity pair separately.
PY
```

期待する出力

```text
mod 8 38 11 7
lifts 190 mod 16 5 2
8 (0, 1, 2, 4) (1, 2, 5, 7) (1, 2, 3, 5, 6, 7)
support sizes [32] phase 4
16 (0, 2, 4, 8) (3, 5, 7, 11) (3, 5, 7, 9, 11, 13)
support sizes [28, 32] phase 8
16 (0, 2, 4, 10) (1, 3, 7, 9) (3, 5, 7, 9, 11, 13)
support sizes [32] phase 8
2 7 4 4
4 20 12 20
8 10 6 25
```
