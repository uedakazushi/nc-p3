# 対称完全交叉の共通直交分解

[主原稿](../../sections/clifford_common_blocks.tex)。[全対称完全交叉での二次障害](clifford-koszul-cone.md)を使う。四つの対称行列 f について未知行列 M の積 Mf が全て対称となる条件は一次方程式である。解空間の次元が最細分解のブロック数となる。その中の一般の元を同時対角化のために使える。具体的には相異なる固有値の数がこの次元に達するまで整数線型結合を試し、固有空間を取る。失敗条件は真の閉集合で整数格子が稠密だから停止する。

以下は Python 3 と SymPy での五つの実現例である。四つの対称行列を有理数上で作る。生成するイデアルの五次部分が全空間を張ることを確認し、自己共役条件の核の次元を計算する。表示された分割の後は順に五次積の階数、核次元、分割の層の次元、アフィンでの全接次元である。全四空間での主張は原稿の証明による。

```python
from sympy.polys.matrices import DomainMatrix
from itertools import combinations,combinations_with_replacement as tuples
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
    mons=list(tuples(I,5))
    def mult(A,m):
        z=zeros(len(mons),1)
        for i in I:
            for j in I:
                z[mons.index(tuple(sorted(m+(i,j))))]+=A[i,j]
        return z
    L=Matrix.hstack(*[mult(A,m) for A in F for m in tuples(I,3)])
    def residual(G):
        return Matrix([(G*A-A*G.T)[i,j] for A in F for i,j in pairs])
    T=Matrix.hstack(*[residual(eye(16)[:,i].reshape(4,4)) for i in range(16)])
    b=16-T.rank()
    rank=DomainMatrix.from_Matrix(L).rank()
    print(part,rank,b,8+sum(n*n for n in part),75+b)
    assert rank==56 and b==len(part)
```

```text
(4,) 56 1 24 76
(3, 1) 56 2 18 77
(2, 2) 56 2 16 77
(2, 1, 1) 56 3 14 78
(1, 1, 1, 1) 56 4 12 79
```
