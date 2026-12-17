# 直線ファイバーの中心と短い経路

[主張と証明](../../sections/rectangle_paths.tex)の最後の定理は全始点で長さ9、16、41、49の次元上界だけを仮定する。
これで中心が有限個であることを得る。孤立した中心がないことまでは従わない。

- [対辺グラフの場合](../../sections/raw_graph_covers.tex)では長さ6のより強い判定がある。今回の直線二本の積の議論で使うのは隣接切断と一因子の階数である。
- [三次重なり](../../sections/endpoint_plane_growth.tex)から三本の純関係を排除する箇所では、同じ始文字を付けて二直線の積に帰着する。[連続した純関係](../../sections/cubic_slice_growth.tex)は長さ16で排除する。
- [中心曲線](../../sections/branching_curve_bound.tex)・[曲面の次数](../../sections/branching_lines_only.tex)・[平面束](../../sections/plane_branch_pencils.tex)の議論では、正則性を使っていた箇所を本文で個別に置き換えた。六関係が二空間と三空間との積なら、三次交叉の分解により反対側の階数が不足する。
- [二重対応の評価](../../sections/exclude_moving_plane_pencils.tex)には前後で階数4の商を付ける。支持点で同時に選んだ基底は有限長スキーム全体でも基底である。

以下を Python 3 で実行する。初めの表は極大な積の二つの次元ごとに、候補数と、四文字・両端・長さ9の下界の最小値を並べたものである。
二番目の表は二関係の場合を除く前の数値候補を示す。各組が実現するとは仮定しない。
境界値を含む整数検算であり、挿入の交叉に対する上界や二関係の排除は本文で全係数について証明する。

```python
from collections import defaultdict
from itertools import product
from math import comb
bounds=defaultdict(list)
for u,v in product((2,3), repeat=2):
    x,y=4-u,4-v
    for a,b in product(range(1,6),repeat=2):
        if a+b>6 or a>4*y or b>4*x:
            continue
        l,r=4*u-a,4*v-b
        cap=min(x*u,y*v)
        if u==v==2:
            if min(a,b)==1 and a+b==6:cap=0
            elif a!=b:cap=3
        g=l*r-6*u*v+x*u+y*v-cap
        left,right=10*u-4*a+y,10*v-4*b+x
        e=max(left*r,l*right)
        bounds[u,v].append((g,e,g*e))
        assert g>=5 and e>=50 and g*e>comb(12,3)
for uv,rows in bounds.items():
    print(uv,len(rows),[min(row) for row in zip(*rows)])
counts={}
for v in (2,3):
    for a in range(1,5):
        for b in range(1,7-a):
            l,r,L,R=4-a,4*v-b,14-v-4*a,10*v-4*b+3
            if a<=3:assert max(L*r,l*R)>=11
            if v==3 and a<=2:
                cap=2 if b==4 else 3
                assert l*r-18+6-cap>=2 and l*R>=34
            if v==2 and a>=2 and b>=2 and l*r-12+7-3<=1:
                counts[a,b]=6-a-b
assert counts=={(2,4):0,(3,2):1,(3,3):0,(4,2):0}
print(counts)
for m,e,g in [(1,50,5),(9,34,2),(11,11,2)]:
    print(4*m+5,e*g**m,comb(4*m+8,3))
    assert e*g**m>comb(4*m+8,3)
assert {k for k in counts if k[1]>=3}=={(2,4),(3,3)}
for n in (1,2,3):
    assert (3-n)*2<3 if n>=2 else 6-n>=5
print("rank at least three leaves",sorted(k for k in counts if k[1]>=3))
for n,h in [(16,6**4),(49,16*2**11)]:
    assert h>comb(n+3,3)
    print(n,h,comb(n+3,3))
```

```text
(2, 2) 15 [5, 50, 250]
(2, 3) 14 [8, 96, 768]
(3, 2) 14 [8, 96, 768]
(3, 3) 13 [29, 171, 5130]
{(2, 4): 0, (3, 2): 1, (3, 3): 0, (4, 2): 0}
9 250 220
41 17408 13244
49 22528 22100
rank at least three leaves [(2, 4), (3, 3)]
16 1296 969
49 32768 22100
```
