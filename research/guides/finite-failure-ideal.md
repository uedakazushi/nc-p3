# 特殊点の自己双対イデアルと一つの積による判定

[原稿](../../sections/finite_failure_ideal.tex)は[三検査の開集合](finite-failure-purity.md)上で、
第三検査が通る四元方向を任意に取る。前提を確認してから次の順に使う。

1. 任意の始点と長さ5、6、7の一つを選び、その長さの商から、相補長の商を長さ12の商へ送る線型写像全体への射を作る。
2. 単射ならASかつ有限商である。非単射ならこの組は不合格である。
   ASだけを判定するには一般方向で行う。固定した方向だけの不合格はASを排除しない。
3. 不合格時には同じ核の中に、左右作用で閉じた自己双対イデアルの該当成分が入る。
   イデアルの構成には[最大指数](finite-failure-smith.md)を使う。
   最低次数は1から5までで、最高次数は12から最低次数を引いた値である。
   次は最低次数別に、これを生じさせる矢とソクルの条件を比較する。

## 有理数での検算

以下を /tmp/product.py に保存し、リポジトリ直下で
PYTHONPATH=computations python3 -P /tmp/product.py を実行する。
[標本](../../computations/verify_finite_rank_recognition.py)と
[経路演算](../../computations/finite_rank_recognition.py)は
[巡回対合の検査](finite-failure-cyclic.md)と同じである。
この標本で選んだ四元の商は各始点で長さ12が一次元なので、
相補長との積の全出力をその基底で読む。一般の判定では出力が多次元なら全成分を使う。

```python
from math import comb
from itertools import product
from finite_rank_recognition import I, Paths, fmpq_mat, sparse, sp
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
for p in I:
 for n in (5,6,7):
  X=D.bases[p][n]
  Y=D.bases[(p+n)%4][12-n]
  mat=fmpq_mat(len(X),len(Y),[D.image(p,w,n,i).get(0,0)
    for i in range(len(X)) for w in Y])
  assert mat.rank()==len(X)==len(Y)==b[n]
  print(p,n,mat.rank())
```

```text
0 5 40
0 6 44
0 7 40
1 5 40
1 6 44
1 7 40
2 5 40
2 6 44
2 7 40
3 5 40
3 6 44
3 7 40
```
