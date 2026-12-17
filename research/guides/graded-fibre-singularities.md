# 通常商の全被約ファイバーの特異点

[主原稿](../../sections/graded_fibre_singularities.tex)。全ての通常同型類は一移動の共役で分類し、通常商の点には閉軌道を使う。以下の Python 3 で四文字の全置換から、元の追加と積で閉じる操作が止まるまで全部分群を生成する。交代群と二重互換の四元群は係数条件から除かれる。三つの実現例は有理数で全順序対を比較する。最後の二行は三角形と中心、平行四辺形での重み和の重複度である。

```python
from fractions import Fraction as F
from itertools import permutations, combinations, combinations_with_replacement
from collections import Counter
V=tuple(range(4))
P=list(permutations(V))
def mul(p,q):return tuple(p[i] for i in q)
def close(G):
    G=frozenset({V,*G})
    while True:
        H=G|{mul(i,j) for i in G for j in G}
        if H==G:return H
        G=H
sub={close([])}
while True:
    ext=sub|{close([*G,p]) for G in sub for p in P if p not in G}
    if ext==sub:break
    sub=ext
def kind(G):
    swaps=[p for p in G if sum(i!=j for i,j in enumerate(p))==2]
    if G==close(swaps):return 'smooth'
    if len(G)==2:return 'two'
    if len(G)==3:return 'three'
    if len(G)==4 and any(len(close([p]))==4 for p in G):return 'four'
    if len(G)==8 and len(swaps)==2 and len(close(swaps))==4:return 'D8'
    if len(G)==4 and not swaps:return 'V4'
    if len(G)==12:return 'A4'
    raise AssertionError(G)
print(len(sub),sorted(Counter(map(kind,sub)).items()))
for row in [(1,2,3,3,2,1),(2,F(1,2),3,2,3,3),(2,1,F(1,2),2,1,2)]:
    q=dict(zip(combinations(V,2),map(F,row)))
    q.update({(j,i):1/t for (i,j),t in q.items()})
    G=frozenset(p for p in P if all(q[p[i],p[j]]==t for (i,j),t in q.items()))
    print(kind(G),sorted(G))
for weights in [[(1,0),(0,1),(-1,-1),(0,0)],[(1,0),(0,1),(-1,0),(0,-1)]]:
    print(sorted(Counter((a+c,b+d) for (a,b),(c,d) in
                         combinations_with_replacement(weights,2)).values()))
```

```text
30 [('A4', 1), ('D8', 3), ('V4', 1), ('four', 3), ('smooth', 15), ('three', 4), ('two', 3)]
two [(0, 1, 2, 3), (1, 0, 3, 2)]
three [(0, 1, 2, 3), (1, 2, 0, 3), (2, 0, 1, 3)]
four [(0, 1, 2, 3), (1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2)]
[1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
[1, 1, 1, 1, 1, 1, 1, 1, 2]
```
