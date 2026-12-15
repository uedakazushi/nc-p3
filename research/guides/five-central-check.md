# 五中心商の二つの等号例

[主原稿の該当節](../../sections/five_central_presentation.tex)の有理数上の検算。
[再現環境](reproduction.md)でリポジトリ直下から実行する。
標数零の体拡大でこの計算の階数は変わらない。

## 可換四変数の例

次のブロックを `python3 -` に渡す。各指数が 0 から 3 の単項式を使い、
一次式の四乗倍の全成分を多項係数で作る。各始点の商次元の和は155で全体は620。
最後に対角作用で割った共役数、各剰余の次数差の総和、上界の証明中の整数最小値も調べる。

```python
from itertools import product
from math import factorial, prod
from flint import fmpq_mat

I = range(4)
W = [[w for w in product(I, repeat=4) if sum(w) == n] for n in range(13)]
q = []
for n in range(13):
    rank = 0
    if n >= 4:
        M = fmpq_mat(len(W[n - 4]), len(W[n]))
        for i, a in enumerate(W[n - 4]):
            for j, b in enumerate(W[n]):
                d = [y - x for x, y in zip(a, b)]
                if min(d) >= 0:
                    M[i, j] = 24 // prod(map(factorial, d))
        rank = M.rank()
    q.append(len(W[n]) - rank)
assert q == [1, 4, 10, 20, 30, 36, 34, 20, 0, 0, 0, 0, 0]
assert 4 * sum(q) == 620
print("Commutative", q)
assert len({tuple((x - a[0]) % 4 for x in a) for a in product(I, repeat=4)}) == 64
b = list(map(len, W)) + [0] * 4
for j in I:
    deg = sum(n * (b[n - 4] - b[n]) for n in range(j, 17, 4))
    assert deg == 256
assert min(64 + 2 * (s + max(0, 4 - 2 * s)) for s in range(5)) == 68
print("PASS")
```

## Walsh の二次像

標本と成分判定は `python3 computations/verify_finite_rank_recognition.py` を用いる。
以下は共通部分に検査 A または B をそのまま連結し、
それぞれ `PYTHONPATH=computations python3 -P -` に渡す。
検査 A のみで命題 `prop:five-central-quadric` の等号例を再現できる。
中心基底の順序は同じ実装の `Paths.center` による。

### 共通部分

窓を回転して四つの関係空間を取り出す。D の長さ13での消滅はそれ以降の消滅も与える。
Q の各始点の最初の九項は 1, 4, 10, 20, 30, 36, 34, 20, 1 で残りは零になる。

```python
from itertools import product
from math import comb, prod
from unittest.mock import patch
import finite_rank_recognition as fr
from finite_rank_recognition import I, ONE, Paths, add, fmpq_mat, sparse, sp
from verify_finite_rank_recognition import walsh_sample

W = walsh_sample()
edges = []
for p in I:
    edges.append([sparse(c) for c in W.columnspace()])
    W = sp.Matrix(16, 16, [W[64 * (i % 4) + i // 4] for i in range(256)])
A = Paths(edges)
for n in range(1, 6):
    assert A.check(n, comb(n + 3, 3))
z, *rest = A.center()
cut = [[h[p] for h in rest] for p in I]
D = Paths(edges, cut)
b = [sum(sum(w) == n for w in product(I, repeat=4)) for n in range(17)]
for n in range(1, 14):
    assert D.check(n, b[n])
assert D.top_socle(12)
Q = Paths(edges, [cut[p] + [z[p]] for p in I])
q = [[1] for _ in I]
for n in range(1, 13):
    assert Q.check(n, b[n], upper_bound=True)
    for p in I:
        q[p].append(len(Q.bases[p][n]))
for p in I:
    q[p] += [0] * 4
    print(p, q[p], flush=True)
g = sum(map(sum, q))
assert 620 <= g <= 956
assert (g == 620) == all(not v[8] for v in q)
for p, n in product(I, range(17)):
    assert q[p][n] - q[(p + n) % 4][16 - n] == b[n] - (b[n - 4] if n >= 4 else 0)
```

### 検査 A　四元商での平方

二語の連結を四元商の語基底へ写す。四つの始点で `square` 行の末尾が全て 0 になることを確認する。

```python
for p in I:
    row={}
    for u,a in z[p].items():
        for v,c in z[p].items():
            add(row, D.image(p,u+v),a*c)
    print("square",p,len(row),flush=True)
```

### 検査 B　十六個の乗法行列

`free_lift` の解を保存するため、実行中だけ元のソルバーの呼出しを包む。
返り値には手を加えない。始点ごとに一度だけ持ち上げ、各終点への階数64の自由加群で
第五元の作用を作る。原点では余核次元が順に32、40、44、40となる。
四変数に (1,2,3,5) を代入した特性多項式は十六個とも一致し、
有理数上で既約二次式の32乗となる。最後の行は `PASS 624` である。
この代入は記号計算の代用にはならない。全点での行列式の一致は
`thm:five-central-transpose` の高さ一での長さ比較に基づく。

```python
def lift(p):
    solver = fr.solve_block_system
    table = {}

    def save(system, unknowns, step):
        ok = solver(system, unknowns, step)
        table.update(step)
        return ok

    with patch.object(fr, "solve_block_system", save):
        assert fr.free_lift(p, edges, cut, D.bases)
    return table


def evaluated(table, t):
    result = {}
    for k, terms in table.items():
        row = {}
        for (m, w), x in terms.items():
            add(row, {w: x}, prod(t[a] for a in m))
        result[k] = row
    return result


def fifth(p, words, action):
    M = fmpq_mat(64, 64)
    for j, w in enumerate(words):
        row = {}
        for path, c in z[(p + len(w)) % 4].items():
            image = {w: ONE}
            for a in path:
                nxt = {}
                for v, x in image.items():
                    add(nxt, action[v, a], x)
                image = nxt
            add(row, image, c)
        for v, x in row.items():
            M[j, words.index(v)] = x
    return M


reference = None
for p in I:
    print("start", p, flush=True)
    table = lift(p)
    zero = evaluated(table, (0, 0, 0, 0))
    test = evaluated(table, (1, 2, 3, 5))
    for j in I:
        r = range(j, 17, 4)
        n = sum(q[p][a] for a in r)
        assert (31, 40, 44, 40)[j] <= n <= 60
        rel = [q[(p + a) % 4][16 - a] for a in r]
        assert sum(rel) == n and sum(a * (u - q[p][a]) for a, u in zip(r, rel)) == 256
        words = [w for wlist in D.bases[p] for w in wlist if len(w) % 4 == j]
        assert len(words) == 64 and fifth(p, words, zero).rank() == 64 - n
        H = fifth(p, words, test)
        f = H.charpoly()
        if reference is None:
            reference = f
        assert f == reference
        assert all(e % 16 == 0 for _, e in f.factor()[1])
        print(
            "block",
            j,
            n,
            "factor degrees",
            [(a.degree(), e) for a, e in f.factor()[1]],
            flush=True,
        )
print("PASS", g)
```
