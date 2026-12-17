# 全対称完全交叉での二次障害

[主原稿](../../sections/clifford_koszul_cone.tex)。四つの平方が生成する完全交叉での独立な有理数検算である。全パラメーターでの結論は本文の双対性と余鎖計算による。点スキームが正次元でも両軸を固定した計算が変わらないことを利用する。一次コホモロジーが消えるという仮定はこの検算に使わない。

Python 3 と SymPy で K の十列を四平方、六交代式の順に並べる。B は平方自由な二文字積の代表、D は完全交叉の中間対合で自身の逆、E は体積元に対応する符号付き相補行列である。第一切断を隣接二文字で区切り、固定両軸の百変数から K 上の対称制限を作り、核の列を N とする。混合ブロック T は後半六列への制限で、その二次積を D と E で縮約する。二次形式の倍率は階数に影響しない。最後の三つの数は固定軸の接次元、混合ブロックの階数、障害の階数である。

小次数の所属に使う入口は[一般辺の次数表](edge-generic-degrees.md)。反対軸を指定したまま全局所環を計算したと解釈しないこと。

```python
from itertools import product,combinations,combinations_with_replacement
from sympy import Matrix,zeros
I=range(4)
pairs=list(combinations(I,2))
sym=list(combinations_with_replacement(I,2))
def pos(a,b):return sym.index(tuple(sorted((a,b))))
def word(i,j):return 4*i+j
basis=[]
for i in I:
    v=zeros(16,1)
    v[word(i,i)]=1
    basis.append(v)
for i,j in pairs:
    v=zeros(16,1)
    v[word(i,j)],v[word(j,i)]=1,-1
    basis.append(v)
K=Matrix.hstack(*basis)
B=Matrix.hstack(*[Matrix.eye(16)[:,word(i,j)] for i,j in pairs])
D=Matrix(6,6,lambda i,j:int(len(set(pairs[i]+pairs[j]))==4))
assert D*D==Matrix.eye(6)
def sign(q):
    return (-1)**sum(q[i]>q[j] for i,j in pairs)
E=Matrix(6,6,lambda i,j:sign(pairs[i]+pairs[j])*D[i,j])
def change(r,s):
    return Matrix(16,16,lambda i,j:int(pos(i//4,j//4)==r and pos(i%4,j%4)==s))
L=[]
C=[]
for r,s in product(range(10),repeat=2):
    A=change(r,s)
    L.append((K.T*A*K).reshape(100,1))
    C.append((B.T*A*K[:,4:]).reshape(36,1))
N=Matrix.hstack(*Matrix.hstack(*L).nullspace())
assert N.shape==(100,46)
T=Matrix.hstack(*C)*N
Q=T.T*Matrix(36,36,lambda i,j:D[i//6,j//6]*E[i%6,j%6])*T
print('tangent, mixed block, Hessian',N.cols,T.rank(),Q.rank())
assert T.rank()==21 and Q.rank()==6
```

```text
tangent, mixed block, Hessian 46 21 6
```
