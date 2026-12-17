# 比例対の交換対称点と階数八の差

[主原稿](../../sections/finite_adjacent_proportional_symmetry.tex)。[階数八の差](finite-three-edges-update.md)の補題から核と余核の計算を使う。比較する行列の階数上界は交換対称性から従う。対称点の存在は三行列の同時対称化で証明し、標本には依存しない。

以下は D=C の二入力で分解を動かした補助検算。リポジトリ直下で Python 3 と SymPy を使い、一時ファイルへ保存して `PYTHONPATH=computations python3 -P ファイル名` で実行する。位置1と3の交換を調べるため u を単位に戻した行列 rr を使う。[三段目の組立](../../computations/verify_two_mark_one_line.py)で二段目も検査する。出力は n、分解の係数、三段目の階数の順。

```python
from sympy import *
from itertools import product
from verify_two_mark_one_line import odd_matrix
def pair(a,h,t,n):
    A=Matrix([[a,1],[4*(a-5*h)+t*(h+1),h]])
    P=Matrix([[(a*n+a+25-5*h*n-n*t-t)/Integer(5),n],[(4*(a*(n+1)-5*h*n)+t*(n+1))/Integer(5),1]])
    B=A.inv()*P
    S=Matrix([[1,1],[0,5]])*P
    assert S==Matrix([[5,0],[t,1]])*B*A and A.det()*B.det()!=0
    return A,B,S
def check(a,n,cc,lam):
    A,B,S0=pair(a,2,1,n)
    C=Matrix([[2,1],[3,4]])
    D=C+cc*eye(2)
    R=diag(1,5)*C*D
    u=Matrix([[-1,Rational(1,4)],[0,-1]])
    v=Matrix([[0,1],[0,4]])
    r=Matrix([[0,lam],[4,1]])
    s=-diag(1,0)*Matrix([[0,1],[1,0]])
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    H=B.inv()*r.T;l=(B*A).T*s*D;k=-D.inv()*r;f=-C.T*l.T*A.inv()
    M=odd_matrix(A,B,C,D,R,S0,g,H,i,j,k,l,f,m)
    rr=u.inv()*r
    assert (A*B*rr==rr*(B*A).T)==(lam==Rational(75,4))
    assert C==D and (A*B-B*A).det()
    print(n,lam,M.to_DM().rank())
    return M.to_DM().rank()
for n in [2,S.Half]:
    assert check(4,n,0,Rational(75,4))==24
    assert check(4,n,0,2)==(32 if n==2 else 28)
```

```text
2 75/4 24
2 2 32
1/2 75/4 24
1/2 2 28
```
