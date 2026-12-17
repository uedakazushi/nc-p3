# 二辺可逆な可換対と逆行列の差

[主原稿](../../sections/finite_single_line_commuting.tex)。[一辺可逆な場合](finite-single-line-invertible.md)に続き、二辺可逆の場合を扱う。二印の順は A が非スカラーで、その順で C,D が可換であると仮定する。位置0だけに第三印がある。指定印は単純とする。比例しない可換対では逆行列の差が可逆となる。比例すれば交換の負部分の消滅を使う。

Python 3 と SymPy で四つの有理標本の核を検算する。出力は D と C の差の係数、h の変更係数、制限核の次元、核全体の次元。対称化できる場合とそれ以外の上界の違いを見るための検査であり、全域の次元計数は本文で行う。標本のAS性は使わない。

```python
from itertools import product
from sympy import Matrix, eye, symbols

def check(shift,skew):
    C=Matrix.diag(2,3)
    D=C+shift*eye(2)
    r=Matrix([1,2])
    rho=Matrix([[3,4]])
    R=C*D+r*rho
    eta=rho*D.inv()*C.inv()
    z=(eta*r)[0]
    psi=Matrix([[1,0]])
    e=psi.T
    a=2
    A=eye(2)+e*psi
    B=Matrix([[2,1],[1,3]])
    beta=(a*z+1)/B.inv()[0,0]
    W=beta*B.inv()-eye(2)
    i=e*rho;F=rho.T*psi
    o=Matrix([[0,-1],[1,0]])
    G=r*psi*W/(a*z)+2*o*eta.T*e.T*o
    H=G.T+skew*o*psi.T*eta*o
    L=G.inv()*H.T
    assert (L==eye(2))==(skew==0)
    assert (G*B*e==H.T*B.T*psi.T)==(skew==0)
    assert Matrix.vstack(psi*G.inv(),psi*G.inv()*C).det()!=0
    m=-C.inv()*G*B;k=-D.inv()*H.T*B.T
    l=-A.T*F.T*C.inv();j=-A*i*D.inv()
    blocks = {name: [Matrix(2, 2, lambda r, q: symbols(f"{name}{idx}{r+1}{q+1}"))
                     for idx in (1, 2)] for name in "XYZT"}
    X, Y, Z, T = blocks.values()
    equations = {}
    for x, y, w in product(range(2), repeat=3):
        triple = f"{x+1}{y+1}{w+1}"
        equations[1, triple] = ((A*Z[y]-Z[y]*A)[x,w] + (j*T[w])[x,y] - (l*Y[x])[w,y])
        equations[2, triple] = ((C*T[w]-T[w]*C)[x,y] + (G*Z[y])[x,w] - (F*X[x])[y,w])
        equations[3, triple] = ((X[x]*B-B*X[x])[y,w] + (Y[y]*m)[x,w] - (T[w]*k)[x,y])
        equations[4, triple] = ((Y[y]*D-D*Y[y])[x,w] + (X[x]*i)[y,w] - (Z[w]*H)[y,x])
    vs=[v for pair in blocks.values() for mat in pair for v in mat]
    M=Matrix(list(equations.values())).jacobian(vs)




    assert C*D+G*i==D*C+H.T*F.T==R
    assert A*B+j*m==B*A+k.T*l.T==B+beta*e*psi
    assert all(Q.det()!=0 for Q in [A,B,C,D,R,A*B+j*m,G,H])
    Q=Matrix([x for mat in T for x in C*mat-mat*C]).jacobian(vs)
    d0=32-M.col_join(Q).rank()
    dim=32-M.rank()
    print(shift,skew,d0,dim)
    if skew==0:
        assert d0==5 and dim==(6 if shift else 8)
    else:
        assert d0<=1 and dim<=5

for shift in (0,3):
    for skew in (0,1):
        check(shift,skew)
```

```text
0 0 5 8
0 1 1 4
3 0 5 6
3 1 1 4
```
