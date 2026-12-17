# 対称完全交叉の分割と全交叉

[主原稿](../../sections/clifford_block_incidence.tex)。[共通直交分解](clifford-common-blocks.md)で計算した代数の原始冪等元の階数を使う。階数一の個数が中心印数で、一個以上で中央 P、二個以上で Ore Q、四個で量子 L に入る。階数の部分和に二がある場合がちょうど純平方 N である。全ての点で反転 B にも入る。純平方所属の十分性には安定な楕円四次の族の閉包を使い、接次元だけから推論しない。

上記の五例に可逆な有理行列で基底変換を施し、直交射影の完全性、階数、判定規則の出力を Python 3 と SymPy で検算する。出力は順に分割、中心印数、反転以外の所属である。

```python
from itertools import combinations
from sympy import Matrix,zeros,eye
I=range(4)
pairs=list(combinations(I,2))
for part in [(4,),(3,1),(2,2),(2,1,1),(1,1,1,1)]:
    block=[j for j,n in enumerate(part) for _ in range(n)]
    F=[]
    for i in I:
        A=zeros(4)
        A[i,i]=1
        for k,(u,v) in enumerate(pairs):
            if block[u]==block[v]:
                A[u,v]=A[v,u]=(i+2)**(k+1)
        F.append(A)
    G=Matrix(4,4,lambda i,j:(i+1)**j)
    F=[G*A*G.T for A in F]
    def residual(M):
        return Matrix([(M*A-A*M.T)[i,j] for A in F for i,j in pairs])
    T=Matrix.hstack(*[residual(eye(16)[:,i].reshape(4,4)) for i in range(16)])
    projs=[]
    for j in range(len(part)):
        E=zeros(4)
        for u in I:
            E[u,u]=int(block[u]==j)
        projs.append(G*E*G.inv())
    assert 16-T.rank()==len(projs)
    assert sum(projs,zeros(4))==eye(4)
    for i,A in enumerate(projs):
        assert A*A==A and residual(A).is_zero_matrix and A.rank()==part[i]
        assert all((A*B).is_zero_matrix for B in projs[:i])
    ranks=[sum(s) for m in range(1,len(part)) for s in combinations(part,m)]
    c=ranks.count(1)
    print(part,c,''.join(x for x,t in zip("PNQL",[c,2 in ranks,c>=2,c==4]) if t) or '-')
```

```text
(4,) 0 -
(3, 1) 1 P
(2, 2) 0 N
(2, 1, 1) 2 PNQ
(1, 1, 1, 1) 4 PNQL
```
