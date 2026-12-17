# 十六行列式の消滅位数

[主原稿](../../sections/central_determinant_orders.tex)。行列式の基底は複体の各項から取る。特殊点での商の自由性を先に仮定すると、捩れによる補正が失われる。矢と中心四元の両Koszul複体で二通りの消去を行い、ホモロジーで比較するときは外積の分割を使う。

以下は Python 3 と SymPy 上の有理数計算である。検査上限、対称性と四階差分を満たす列の次元、長さ4から7への制限の階数を出す。長さ9でなお三次元なのは線形等式だけを使った場合で、実際の族で三次元が実現することを意味しない。一般の上限の証明は本文による。

```python
from sympy import Matrix,binomial,eye
for m in range(8,14):
    I=[(p,n) for n in range(12-m,m+1) for p in range(4)]
    U=eye(len(I))
    def a(p,n):return U[I.index((p%4,n)),:]
    A=Matrix.vstack(*[a(p,n)-a(p+n,12-n) for p,n in I],*[sum(((-1)**j*binomial(4,j)*a(p,n-j) for j in range(5)),a(p,n)*0) for n in range(16-m,m+1) for p in range(4)])
    Y=Matrix.hstack(*A.nullspace())
    print(m,Y.cols,(Matrix.vstack(*[a(p,n) for p,n in I if 4<=n<=7])*Y).rank())
    Z=Matrix([[1,(n-6)**2] for p,n in I])
    assert A*Z==Matrix.zeros(A.rows,2) and Z.rank()==2
    if m>=10:assert Y.cols==2
from itertools import combinations
for m in range(5):
    def sign(I,J):return 0 if set(I)&set(J) else (-1)**sum(i>j for i in I for j in J)
    M=Matrix([[sign(I,J) for J in combinations(range(4),4-m)] for I in combinations(range(4),m)])
    assert abs(M.det())==1
u=Matrix([[1,36],[1,4],[1,1],[1,0]])
assert Matrix([[0,1,-4,3],[1,-9,0,8],[44,-396,0,352]])*u==Matrix.zeros(3,2)
assert 44*u[0,:]-u[3,:]==Matrix([[43,1584]])
print('PASS')
```

```text
8 6 6
9 3 3
10 2 2
11 2 2
12 2 2
13 2 2
PASS
```
