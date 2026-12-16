# 最小階数の接次元の独立検算

[証明](../../sections/minimal_rank_normal.tex)は任意の点に適用する。
ここでは多項式と直交分解の五つの型でそれぞれ有理数の一例を検査する。
五次で全単項式が四二次式のイデアルに入ることから基点なしを確認し、
自己随伴条件と、隣接二切断および三切断全部の接条件の行列を独立に作る。
各行は左右の核の基底の外積で、射影化のため自由度から1を引く。
階数は整数行列について標数零で求める。標本から一般の主張を導く箇所はない。

```bash
python3 - <<'PY'
from itertools import combinations, combinations_with_replacement as tuples, product
from random import Random
from flint import fmpz_mat
from sympy import Matrix, eye
v=range(4)
def e(i,j):
    return eye(4)[:,i]*eye(4)[j,:]
pairs=list(combinations(v,2))
skew=[e(i,j)-e(j,i) for i,j in pairs]
sym=[e(i,j)+e(j,i) for i,j in tuples(v,2)]
def rank(a):
    return fmpz_mat(a).rank()
def tangent(N):
    rows=[]
    dims=[]
    for i,j,k,l in [(0,1,2,3),(0,3,1,2),(0,2,1,3)]:
        for A,B in product(N,repeat=2):
            a,b=list(map(int,A)),list(map(int,B))
            rows.append([a[4*t[i]+t[j]]*b[4*t[k]+t[l]] for t in product(v,repeat=4)])
        if len(rows)>=200:dims.append(255-rank(rows))
    return dims
def quintic(L):
    cols=list(tuples(v,5))
    a=[]
    for q,m in product(L,tuples(v,3)):
        row=[0]*56
        for i,j in product(v,repeat=2):
            row[cols.index(tuple(sorted((*m,i,j))))]+=int(q[i,j])
        a.append(row)
    return rank(a)
assert tangent(sym)==[90,45]
print("volume",90,45)
for dims in [(4,),(1,3),(2,2),(1,1,2),(1,1,1,1)]:
    block=[j for j,n in enumerate(dims) for i in range(n)]
    rng=Random(174)
    L=[sum((rng.randrange(-4,5)*(e(i,j)+e(j,i)) for i,j in pairs
            if block[i]==block[j]), e(k,k)) for k in v]
    assert quintic(L)==56
    A=[[int((q*e(k,l))[i,j]-(q*e(k,l))[j,i]) for k,l in product(v,repeat=2)]
       for q in L for i,j in pairs]
    d=16-rank(A)
    assert d==len(dims)
    t=tangent(skew+L)
    print(dims,d,t)
    assert t==[74+d,69]
PY
```

```text
volume 90 45
(4,) 1 [75, 69]
(1, 3) 2 [76, 69]
(2, 2) 2 [76, 69]
(1, 1, 2) 3 [77, 69]
(1, 1, 1, 1) 4 [78, 69]
```
