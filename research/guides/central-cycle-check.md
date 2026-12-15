# 中心交換式から得る六組のサイクル

[深さと成長](../../sections/depth_growth_recognition.tex)の定理 thm:central-six-cycles を二例で検算する。リポジトリ直下で通常の計算用仮想環境から次のブロックを実行する。演算は全て有理数上で行う。最初は異なる二文字が反交換する多項式環で各文字の四乗を用いる。次は既存の walsh_sample の中心基底を使い、三十五方向を先頭から調べる。最初の (0,0,0,0) で商の次元表とソクル検査に合格する。

同じ商で別に左標準複体の微分を作る。行に始域を置き、三次重なりは V と R の積から二次関係を課した核として作る。未切断の長さ5で交換式を解き、商で積を取る。各頂点で第一ホモロジーの次元は内部次数4で4、それ以外は零、第二は内部次数8で6、それ以外は零になる。六類を一つ削ると境界に加えた階数の増分は5になる。二例の回帰検査であり、任意の係数での証明には本文の二重複体を用いる。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import combinations, product
from math import comb
from finite_rank_recognition import I, ONE, Paths, add, fmpq_mat, sparse, sp, directions
from verify_finite_rank_recognition import walsh_sample


def matrix(rows, width):
    M = fmpq_mat(len(rows), width)
    for i, row in enumerate(rows):
        for j, x in row.items():
            M[i, j] = x
    return M


def solve(rows, targets):
    # Row reduction with source indices. Return a nullspace basis and preimages.
    piv, ker, out = {}, [], []
    for i, src in enumerate(rows + targets):
        w = src.copy()
        z = {i: ONE} if i < len(rows) else {}
        while w and min(w) in piv:
            a, b = piv[min(w)]
            scale = -w[min(w)]
            add(w, a, scale)
            add(z, b, scale)
        if i >= len(rows):
            assert not w
            out.append({k: -x for k, x in z.items()})
        elif w:
            j = min(w)
            piv[j] = tuple({k: x / w[j] for k, x in row.items()} for row in (w, z))
        else:
            ker.append(z)
    return ker, out


def diff(A, p, n, tails, width):
    result = []
    for j in range(len(A.bases[p][n])):
        for tail in tails:
            row = {}
            for k, c in tail.items():
                a, b = divmod(k, width)
                add(
                    row,
                    {width * h + b: x for h, x in A.steps[p][n + 1][4 * j + a].items()},
                    c,
                )
            result.append(row)
    return result


def split(A, p, poly, pref=()):
    row = {}
    for w, c in poly.items():
        add(row, {4 * h + w[-1]: x for h, x in A.image(p, pref + w[:-1]).items()}, c)
    return row


def check(edges, sample):
    A = Paths(edges)
    for n in range(1, 6):
        assert A.check(n, comb(n + 3, 3))
    profile = [sum(sum(w) == n for w in product(I, repeat=4)) for n in range(14)]
    if sample:
        centers = A.center()
        for a in directions():
            h = [[] for _ in I]
            for p, j in product(I, repeat=2):
                row = centers[j + 1][p].copy()
                add(row, centers[0][p], -a[j])
                h[p].append(row)
            Q = Paths(edges, h)
            if all(Q.check(n, profile[n]) for n in range(1, 14)):
                break
        else:
            raise AssertionError("no cut")
        print("Walsh direction", a, flush=True)
    else:
        h = [[{(j,) * 4: ONE} for j in I] for p in I]
        Q = Paths(edges, h)
        assert all(Q.check(n, profile[n]) for n in range(1, 14))
    assert Q.top_socle(12)
    overlap, T = [], []
    for p in I:
        ker, _ = solve(diff(A, p, 1, edges[(p + 1) % 4], 4), [])
        assert len(ker) == 4
        overlap.append(ker)
        targets = []
        for i, a in product(I, repeat=2):
            # split uses B_3 tensor V. Multiply to get B_4 before appending a.
            row = {}
            for w, c in h[p][i].items():
                add(row, {4 * j + a: x for j, x in A.image(p, w).items()}, c)
            add(row, split(A, p, h[(p + 1) % 4][i], (a,)), -ONE)
            targets.append(row)
        rel = diff(A, p, 3, edges[(p + 3) % 4], 4)
        _, lifts = solve(rel, targets)
        assert matrix(lifts, len(rel)) * matrix(rel, 140) == matrix(targets, 140)
        T.append(lifts)
    for p in I:
        for n in range(1, 15):
            b = Q.bases[p]
            d1 = len(b[n - 1]) * 4
            d2 = len(b[n - 2]) * 6 if n >= 2 else 0
            D = matrix(
                diff(Q, p, n - 2, edges[(p + n - 2) % 4], 4) if n >= 2 else [], d1
            )
            F = matrix(
                diff(Q, p, n - 3, overlap[(p + n - 3) % 4], 6) if n >= 3 else [], d2
            )
            r2, r3 = D.rank(), F.rank()
            if 3 <= n <= 13:
                assert (F * D).rank() == 0
            if 2 <= n <= 13:
                assert (
                    D * matrix([Q.steps[p][n][k] for k in range(d1)], len(b[n]))
                ).rank() == 0
            assert d1 - (len(b[n]) if n <= 13 else 0) - r2 == 4 * (n == 4)
            assert d2 - r2 - r3 == 6 * (n == 8)
            if n == 4:
                v = matrix([split(Q, p, g) for g in h[p]], d1)
                assert (
                    v * matrix([Q.steps[p][4][k] for k in range(d1)], len(b[4]))
                ).rank() == 0
                assert fmpq_mat(D.tolist() + v.tolist()).rank() == r2 + 4
            if n == 8:
                cycles = []
                t = (p + 3) % 4
                for i, j in combinations(I, 2):
                    z = {}
                    for w, c in h[p][j].items():
                        for k, s in T[t][4 * i + w[-1]].items():
                            u, rel = divmod(k, 6)
                            word = w[:-1] + A.bases[t][3][u]
                            add(
                                z,
                                {6 * l + rel: x for l, x in Q.image(p, word).items()},
                                c * s,
                            )
                    cycles.append(z)
                C = matrix(cycles, d2)
                assert (C * D).rank() == 0
                assert fmpq_mat(F.tolist() + C.tolist()).rank() == r3 + 6
                assert fmpq_mat(F.tolist() + C.tolist()[:-1]).rank() == r3 + 5
        print("six independent classes at", p, flush=True)


check(
    [[{4 * j + i: ONE, 4 * i + j: ONE} for i, j in combinations(I, 2)] for _ in I],
    False,
)
W = walsh_sample()
edges = []
for p in I:
    edges.append([sparse(c) for c in W.columnspace()])
    W = sp.Matrix(16, 16, [W[64 * (i % 4) + i // 4] for i in range(256)])
check(edges, True)
PY
```
