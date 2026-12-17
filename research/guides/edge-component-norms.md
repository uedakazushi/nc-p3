# 一辺の九段階の一般切断

[主原稿](../../sections/edge_component_norms.tex)。[元の成分表](../../sections/global_as_orbits.tex)と[一辺の認識](../../sections/graph_open_edge_quotient.tex)を使う。各辺の六平面を上三角の対角線を除く六座標で規格化する。この選び方はPBW順序の仮定を含まない。成分の識別では軌道次元を測るのは切断の一般点だけである。

Python 3 と SymPy で、行ごとの次数、補間、次元表を検算する。最後は一般切断の次数と特殊ファイバーの長さを区別するための独立な例である。四次の単項式 $s=x^4,b=x^3y,c=xy^3,t=y^4$ で生成される環を $s,t$ へ射影する。一般の基底は $1,b,b^2,c$ で、乗法行列に分母があってもノルムは多項式になる。原点での商は次数ごとに残る $x$ の指数を数えると長さ5で、三次で零なので後も零。ノルムは両軸上で四乗になり、台を復元する。これは計算方法の検算で、十七成分の全係数の計算ではない。

```python
from itertools import combinations, product

import sympy as sp
I=range(4)
pairs=list(combinations(I,2))
assert all(sum(k==i for k,l in pairs)+sum(l==i for k,l in pairs)+1==4 for i in I)
grid=[a for a in product(range(5),repeat=3) if sum(a)<=4]
assert len(grid)==35
assert sp.Matrix([[sp.prod(x**i for x,i in zip(a,b)) for a in grid] for b in grid]).rank()==35
D=[(75,15),(74,14),(67,7),(65,5),(64,4),(63,6),
   (62,3),(62,2),(60,3),(60,1),(60,0),(60,0),
   (59,0),(59,1),(59,0),(59,0),(59,0)]
rows={}
for d,m in D:rows.setdefault(d-30,[]).append(d-30-m)
print('edge dimensions and orbit ranks',rows)
assert len(rows)==9 and 60-min(rows)==31
# The cone k[x^4,x^3 y,x y^3,y^4] over s=x^4, t=y^4.
s,t,z,w,Y,x,y=sp.symbols('s t z w Y x y')
B=sp.Matrix([[0,0,0,s*t],[1,0,0,0],[0,1,0,0],[0,0,s*s,0]])
C=sp.Matrix([[0,s*t,0,0],[0,0,s*t,0],[0,0,0,t/s],[1,0,0,0]])
assert B*C==s*t*sp.eye(4) and B**4==s**3*t*sp.eye(4)
N=(Y*sp.eye(4)-z*B-w*C).det().cancel()
assert sp.Poly(N,s,t,Y,z,w)
assert N.subs(s,0)==Y**4 and N.subs(t,0)==Y**4
assert sp.expand(N.subs({s:x**4,t:y**4,Y:z*x**3*y+w*x*y**3}))==0
def weights(k):
    return {sum(a) for a in product([0,1,3,4],repeat=k)}
L=[]
for k in range(4):
    old=weights(k-1) if k else set()
    L.append(len(weights(k)-old-{a+4 for a in old}))
assert L==[1,2,2,0]
print('rank 4, special length',sum(L),N)
```

```text
edge dimensions and orbit ranks {45: [30], 44: [30], 37: [30], 35: [30], 34: [30], 33: [27], 32: [29, 30], 30: [27, 29, 30, 30], 29: [29, 28, 29, 29, 29]}
rank 4, special length 5 Y**4 - 4*Y**2*s*t*w*z - s**3*t*z**4 + 2*s**2*t**2*w**2*z**2 - s*t**3*w**4
```
