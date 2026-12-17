# 対称完全交叉の二ブロックでの全局所環

[主原稿](../../sections/clifford_two_block_ring.tex)。[全交叉](clifford-block-incidence.md)で二成分だけが通る二行を使う。アフィンの全接次元は77。交換で負の座標を y とすると、負の方程式を y で割った一次部分が9本または14本独立である。既知の別成分の次元を使ってこれで十分であることを証明する。

Python 3 と SymPy で[五層の例](clifford-common-blocks.md)の二ブロック二例に対し、両交代対での縮約と行列式の偏極差を独立に計算する。後者は偏極の24倍、前者は一方の積を用いる。四式とその対和で評価すれば二次式を決定できる。出力は二ブロックの大きさ、偏極差の階数、混合障害の全階数である。全域の階数は原稿の議論による。

```python
from itertools import permutations,combinations,combinations_with_replacement
from sympy import Matrix,diag,zeros
I=range(4)
pairs=list(combinations(I,2))
perms=list(permutations(I))
def sign(p):
    return (-1)**sum(p[i]>p[j] for i,j in pairs)
def det(A,B,C,D):
    return sum(sign(p)*Matrix.hstack(A[:,p[0]],B[:,p[1]],
                         C[:,p[2]],D[:,p[3]]).det() for p in perms)
for m in [1,2]:
    M=diag(*([1]*m+[0]*(4-m)))
    F=[]
    for i in I:
        A=zeros(4)
        A[i,i]=1
        for k,(u,v) in enumerate(pairs):
            if (u<m)==(v<m):
                A[u,v]=A[v,u]=(i+2)**(k+1)
        F.append(A)
    cols=[]
    for i,j in pairs:
        g,h=F[i],F[j]
        # K[r,s,i,j] contraction for each distinct complementary pair
        T=zeros(6)
        for a,(r,s) in enumerate(pairs):
            u,v=sorted(set(I)-{r,s})
            T[a,pairs.index((u,v))]=sign((r,s,u,v))*(int(u<m)-int(v<m))
        Z=zeros(6)
        for a,(r,s) in enumerate(pairs):
            u,v=sorted(set(I)-{r,s})
            X=sign((r,s,u,v))*(g[:,u]*h[:,v].T-g[:,v]*h[:,u].T)
            for b,(k,l) in enumerate(pairs):
                Z[a,b]=X[k,l]+X[l,k]
        col=[]
        for a,b in combinations_with_replacement(I,2):
            f=F[a]+F[b]
            W=Matrix(6,6,lambda r,s:f.extract(pairs[r],pairs[s]).det())
            trace=(W*T*Z.T).trace()
            mixed=det(f,f,M*g,h)-det(f,f,g,M*h)
            assert 2*trace==mixed
            col.append(trace)
        cols.append(col)
    r=Matrix(cols).rank()
    print(m,4-m,r,r+2*m*(4-m))
    assert r==3*m
```

```text
1 3 3 9
2 2 6 14
```
