# 一始点の巡回対合で切り出す非AS因子

[三検査](finite-failure-purity.md)を通る30節点四次三様体型の有限辺部分に制限する。
[原稿](../../sections/finite_failure_cyclic.tex)の係数イデアルは非AS集合の台を与える。
一般四元を使うことが必要。固定した一方向での不合格には四元の選び方も影響する。

一点では四変数の有理関数体で一つの始点の長さ12を使う。
四文字と八文字の交換子を先に消し、四元と八文字の積でさらに割る。
次元1なら汎関数を一つ取り、長さ6同士の積に当てた行列の階数44を検査する。
次元1でない場合や階数44に達しない場合は非ASである。
全小行列式の展開は要らない。因子の同定には
[中心像の冪](../../sections/walsh_center_six.tex)と係数の共通因子を区別する。

## 有理数での検算

下を /tmp/cyclic.py とし、リポジトリ直下で
PYTHONPATH=computations python3 -P /tmp/cyclic.py を実行する。
[既存標本](../../computations/verify_finite_rank_recognition.py)と
[経路演算](../../computations/finite_rank_recognition.py)を使用する。
[五中心の二次像](five-central-check.md)と同じ方向で、先に四元のイデアルで割る。
長さ12で一次元となるこの商で四文字と八文字の全基底対の交換子を検査し、
追加の階数が零なので元の455次元での全関係の階数は454となる。
ついで六文字同士と七文字・五文字の積を商の基底で計算する。
全点の証明は標本の階数に依存しない。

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
assert 455==comb(15,3) and (35+4)*165==6435
assert 454*44==19976
def top(p,n,i,w):
 return D.image(p,w,n,i).get(0,0)
for p in I:
 x,y=D.bases[p][4],D.bases[p][8]
 assert len(x)==len(y)==31
 for i,u in enumerate(x):
  for j,v in enumerate(y):
   assert top(p,4,i,v)==top(p,8,j,u)
 for n in (6,7):
  r=len(D.bases[p][n])
  z=D.bases[(p+n)%4][12-n]
  M=fmpq_mat(r,len(z),[top(p,n,i,w) for i in range(r) for w in z])
  assert M.rank()==len(z)==r
  print('vertex',p,'length',n,'rank',r)
print('cyclic quotient dimension 1, total relation rank',455-1)
```

```text
vertex 0 length 6 rank 44
vertex 0 length 7 rank 40
vertex 1 length 6 rank 44
vertex 1 length 7 rank 40
vertex 2 length 6 rank 44
vertex 2 length 7 rank 40
vertex 3 length 6 rank 44
vertex 3 length 7 rank 40
cyclic quotient dimension 1, total relation rank 454
```
