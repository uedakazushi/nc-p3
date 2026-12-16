# 二ブロックの混合障害の検算

[一般証明](../../sections/two_block_germs.tex)の両分割で有理数の一例ずつを検算する。
次数五の全単項式が四二次式から生成されることを確認し、双対四次式を線型系で復元する。
体積表示や余因子式を使わず、二交換で両正と両負の基底を作り、直接Schur補行列の混合係数を取る。
出力は両正アフィン接次元、両負一次行列の階数、両正で反対切断に残る次元、
完全交叉方向だけと全方向での混合条件の階数である。全て標数零の厳密計算で、
二標本だけから全点での主張は導かない。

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
def quintic(L):
    cols=list(tuples(v,5))
    a=[]
    for q,m in product(L,tuples(v,3)):
        row=[0]*56
        for i,j in product(v,repeat=2):
            row[cols.index(tuple(sorted((*m,i,j))))]+=int(q[i,j])
        a.append(row)
    return rank(a)
from sympy import zeros, kronecker_product
def flat(B):
    return B.reshape(B.rows*B.cols,1)
def cols(L):
    return Matrix.hstack(*L)
def top(L):
    eq=[]
    terms=list(tuples(v,4))
    for q,(i,j) in product(L,tuples(v,2)):
        row=[0]*35
        for k,l in product(v,repeat=2):
            row[terms.index(tuple(sorted((i,j,k,l))))]+=q[k,l]
        eq.append(row)
    w,=Matrix(eq).nullspace()
    return Matrix(16,16,lambda i,j:
        w[terms.index(tuple(sorted((*divmod(int(i),4),*divmod(int(j),4)))))])
for dims in [(1,3),(2,2)]:
    block=[j for j,n in enumerate(dims) for i in range(n)]
    rng=Random(174)
    L=[sum((rng.randrange(-4,5)*(e(i,j)+e(j,i)) for i,j in pairs
            if block[i]==block[j]), e(k,k)) for k in v]
    assert quintic(L)==56
    w=top(L)
    K=cols(list(map(flat,skew+L)))
    idx=w.rref()[1]
    assert len(idx)==6 and (w*K).is_zero_matrix
    U=eye(16)[:,idx]
    H=U*(U.T*w*U).inv()*U.T
    def restrict(T):
        return flat(K.T*T*K)
    def lin(b):
        return cols([restrict(kronecker_product(a,c)) for a,c in product(b,repeat=2)])
    def tensor(b,col):
        return sum((x*kronecker_product(a,c)
                    for (a,c),x in zip(product(b,repeat=2),col) if x),zeros(16))
    A,B=lin(skew),lin(sym)
    z,=A.nullspace()
    Z=tensor(skew,z)
    tangents=[tensor(sym,col) for col in B.nullspace()]
    T=cols([restrict(Z*H*t+t*H*Z) for t in tangents])
    # Symmetric deformations with the six opposite normal directions removed
    def other(t):
        return Matrix(16,16,lambda i,j:
          t[4*(i//4)+j//4,4*(i%4)+j%4])
    D=cols([restrict(other(t)) for t in tangents])
    C=cols(D.nullspace())
    r=A.rank()
    out=[len(tangents),r,D.rank(),A.row_join(T*C).rank()-r,A.row_join(T).rank()-r]
    print(dims,out)
    assert out==[46,35,6,*((6,9) if dims==(1,3) else (8,14))]
PY
```

```text
(1, 3) [46, 35, 6, 6, 9]
(2, 2) [46, 35, 6, 8, 14]
```
