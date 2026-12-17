# 被約二十点の一辺復元

[証明](../../sections/reduced_edge_rigidity.tex)では一辺の六式から各中心の三次元核を計算する。
異なる印でこれを評価した階数が2なら、核直線が次の位置での射影方向を与える。
例外が高々三つなら二中心の射影を平面束で合わせる。四つなら核側の反対対称性を使う。
いずれも四辺有限で被約な標準有限Frobenius窓に対する結論である。
[二印法](two-mark-completion.md)の上界がこの場合には35に下がる。

次の検算は一辺だけを入力にする。最初は有理数上の対称配置、次は Q(i) 上の二十点である。
双一次評価の階数10と各点でのヤコビ行列の階数6を検査し、異なる印の全順序対で
評価階数と例外次数の分布を出す。最初の配置では階数零が現れ、全中央支持4の議論は使えない。
後者は各点で例外がちょうど三つある。この検算で補完の存在や全次数の正則性を仮定も判定もしない。

下を /tmp/rays.py に保存し、リポジトリ直下で PYTHONPATH=computations python3 -P /tmp/rays.py を実行する。

```python
from collections import Counter
from itertools import product
from sympy import I,Matrix,eye
from verify_finite_square_chart import frame,products
def check(x,y):
    E=products(x,y)
    assert E.rank()==10
    R=[r.reshape(4,4) for r in E.nullspace()]
    L=[Matrix.hstack(*[(x[p,:]*r).T for r in R]) for p in range(20)]
    D=[Matrix.hstack(*[r*y[p,:].T for r in R]) for p in range(20)]
    assert all(a.col_join(b).rank()==6 for a,b in zip(L,D))
    K=[Matrix.hstack(*a.nullspace()) for a in L]
    H=[[D[r]*K[p] for r in range(20)] for p in range(20)]
    print(sorted(Counter(M.rank() for p,row in enumerate(H) for r,M in enumerate(row) if p!=r).items()))
    B=[{r for r,M in enumerate(row) if r!=p and M.rank()<2} for p,row in enumerate(H)]
    assert all((p in B[r])==(r in B[p]) for p,r in product(range(20),repeat=2))
    print('degrees',sorted(Counter(map(len,B)).items()))
    return H,B
X,Y=frame()
H,B=check(X,Y)
def extreme():
    rows=[(eye(4)[:,i+1],eye(4)[:,(i+1)%3+1]) for i in range(3)]
    rows.append((eye(4)[:,0],eye(4)[:,0]))
    for i,j in product(range(4),repeat=2):
        a,b,c=I**i,I**j,I**(-i-j)
        rows.append((Matrix([1,a,b,c]),Matrix([1,b/a,c/b,a/c])))
    return [Matrix.hstack(*s).T for s in zip(*rows)]
H,B=check(*extreme())
```

```text
[(0, 20), (2, 360)]
degrees [(1, 20)]
[(1, 60), (2, 320)]
degrees [(3, 20)]
```
