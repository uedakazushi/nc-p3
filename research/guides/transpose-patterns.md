# 転置比較の核と一辺の接空間

[四比較の定理と局所環](../../sections/transpose_patterns.tex)の有理数上の検算。
主張に必要な有限計算は volume と central0,1,2 の first の結果である。
分類で標数零の代数閉体上の全該当軌道をこの四例に帰着した。
基底と可逆な二枠の変更は行列の階数を変えない。ほかの例は対照用である。

## 再現方法

[再現環境](reproduction.md)でコードを一つのファイルに保存し、
リポジトリのルートから PYTHONPATH=computations python3 -P にそのパスを与える。
二つの既存例の読み込みは verify_septic_point_curves と
verify_finite_square_tangent_instantons から行う。

各六平面は行優先順の16成分を列に並べて表す。
pm は両端交換の正負二つの核次元を返す。check は三辺行列の核と
核があるときの反対切断階数を左右両方の pm と照合する。
one axis は向きを区別し、片側だけが和4になる例である。

first は45次小行列式の一次条件を、核から余核への写像として全成分計算する。
60変数は列ごとに10次元の補空間を選んだもの。
有理数上で分母を払った後に整数行列の階数を計算し、60から引く。
volume で15、central の三例全てで28を得る。
七次での一般証明は双対数環で行い、ここでは二標本を照合する。

```python
from itertools import combinations, product
from sympy import Matrix, zeros, eye, symbols
from verify_septic_point_curves import mixed_row
v=range(4)
def rel(a,b,q=1):
    M=zeros(4);M[a,b]=1;M[b,a]=-q
    return M
def pair(R):
    return Matrix.hstack(*(r.reshape(16,1) for r in R))
def pm(R):
    def col(r,k,sgn):
        return Matrix([r[i,j]*int(l==k)-sgn*r[l,j]*int(i==k)
                    for i,j,l in product(v,repeat=3) if i<l or (sgn<0 and i==l)])
    return tuple(24-Matrix.hstack(*(col(r,k,s) for r in R for k in v)).rank()
                 for s in (1,-1))
def check(R):
    tr=[r.T for r in R]
    eq=[w.reshape(4,4) for w in pair(tr).T.nullspace()]
    cols=[Matrix([x for n in eq for x in a*n*b]) for a,b in product(R,repeat=2)]
    T=Matrix.hstack(*cols)
    assert T.shape==(160,36)
    ker=T.nullspace()
    p,q=pm(R),pm(tr)
    assert len(ker)==int(sum(p)==sum(q)==4)
    if not ker:return (p,q,None)
    a=pair(R)
    w=a*ker[0].reshape(6,6)*a.T
    rho=Matrix(16,16,lambda i,j:w[4*(i//4)+j//4,4*(i%4)+j%4]).rank()
    return (p,q,rho)
def quantum(q):
    return [rel(i,j,r) for (i,j),r in zip(combinations(v,2),q)]
cases=[('B',quantum([-1]*6)),('volume',quantum([1]*6))]
r,s,h,x,y=symbols('r s h x y')
for t in (0,1):
    H=h*h+t*r*s
    qs=[x*y-r*r-2*s*s-3*H,x*r-2*r*y-2*r*r-5*s*s-H,x*s+2*s*y-3*r*r+s*s-2*H]
    cases.append(('septic'+str(t),quantum([1]*6)[:2]+[rel(1,2)]+
                  [Matrix(4,4,mixed_row(q,(r,s,h,x,y))) for q in qs]))
for d in (0,1,2):
    R=quantum([-1,1,1,1,1,1])
    for i in range(d):R[0][2+i,2+i]=2
    cases.append(('central'+str(d),R))
cases.extend([('skew',quantum([2,1,1,1,1,1])),
              ('Ore',quantum([1,1,2,1,3,5])),('generic',quantum([2,3,5,7,11,13]))])
for (name,R),expected in zip(cases,[
    ((4,0),6),((0,4),6),((3,1),10),((3,1),12),
    ((2,2),10),((2,2),12),((2,2),12),
    ((0,2),None),((0,1),None),((0,0),None)],strict=True):
    a,b,rho=check(R)
    assert a==b and (a,rho)==expected
    print(name,a,b,rho)

from flint import fmpz_mat
from sympy import kronecker_product as kron
def first(R):
    def delta(r):
        return kron(pair(r),eye(4)).row_join(-kron(eye(4),pair([x.T for x in r])))
    A=delta(R)
    X=Matrix.hstack(*A.nullspace())
    Y=Matrix.hstack(*A.T.nullspace()).T
    assert X.cols==4 and Y.rows==20
    P=pair(R).row_join(eye(16))
    C=P[:,P.rref()[1][6:]]
    def variation(i,h):
        s=[zeros(4) for _ in R]
        s[i]=C[:,h].reshape(4,4)
        return (Y*delta(s)*X).reshape(80,1)
    J=Matrix.hstack(*(variation(i,j) for i in range(6) for j in range(10)))
    Z=J.to_DM().clear_denoms(convert=True)[1].to_Matrix()
    return 60-fmpz_mat(80,60,list(map(int,Z))).rank()
for (name,R),expected in zip(cases[:7],[45,15,35,35,28,28,28],strict=True):
    d=first(R)
    assert d==expected
    print(name,'tangent',d)

from verify_finite_square_tangent_instantons import edge
P=edge()
R=[P[:,i].reshape(4,4) for i in range(6)]
a,b,rho=check(R)
print('one axis',a,b,rho)
assert (sum(a)==4)!=(sum(b)==4)
```

```text
B (4, 0) (4, 0) 6
volume (0, 4) (0, 4) 6
septic0 (3, 1) (3, 1) 10
septic1 (3, 1) (3, 1) 12
central0 (2, 2) (2, 2) 10
central1 (2, 2) (2, 2) 12
central2 (2, 2) (2, 2) 12
skew (0, 2) (0, 2) None
Ore (0, 1) (0, 1) None
generic (0, 0) (0, 0) None
B tangent 45
volume tangent 15
septic0 tangent 35
septic1 tangent 35
central0 tangent 28
central1 tangent 28
central2 tangent 28
one axis (4, 0) (0, 0) None
```
