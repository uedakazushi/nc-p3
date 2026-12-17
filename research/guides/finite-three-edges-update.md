# 三辺階数1と階数八の差

[主原稿](../../sections/finite_three_edges_update.tex)。[四辺の一般入力](finite-four-edges-distinct.md)と同じ有理入力を使う。三段目の核で各一組を零にした部分が二次元で、それらが直和をなすことを確認する。各一組の八列の独立性、交換子の可逆性と f の行とその B 倍の独立性も検査する。一般入力で各平面が存在する証明と、閉性による特殊値への延長は主原稿を参照。標本自体に有限窓への補完を課さない。

リポジトリ直下で Python 3、SymPy、python-flint を使い、一時ファイルの下記コードを `PYTHONPATH=computations python3 -P ファイル名` で実行する。[行列の組立](../../computations/verify_two_mark_unipotent.py)は二段目の八つのブロックの等式も検査する。

```python
from sympy import *
import verify_two_mark_unipotent as w
def pair(a,h,t,n,d):
    b=(d-1)*(a-d*h)+t*(h+1)
    A=Matrix([[a,1],[b,h]])
    P=Matrix([[(a*n+a+d**2-d*h*n-n*t-t)/d,n],[((d-1)*(a*(n+1)-d*h*n)+t*(n+1))/d,1]])
    B=(A.inv()*P).applyfunc(factor)
    F=Matrix([[1,1],[0,d]])
    Y=Matrix([[d,0],[t,1]])
    assert all(cancel(zz)==0 for zz in F*P-Y*B*A)
    return A,B,F*P
def check(a,h,t,n,c,f,x,y,d):
    A,B,S=pair(a,h,t,n,d)
    C,D,R=pair(c,f,x,y,d)
    u=Matrix([[0,-1],[0,1-d]])
    v=u/(1-d)
    r=Matrix([1-d,-x])*Matrix([[1-d,-t]])
    s=diag(1/(1-d),0)
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    H=(B.inv()*r.T).applyfunc(cancel);l=(B*A).T*s*D;k=-D.inv()*r;ff=-C.T*l.T*A.inv()

    M=w.odd_matrix(A,B,C,D,R,S,g,H,i,j,k,l,ff,m)
    assert ff.col_join(ff*B).rank()==2

    assert (C*D-D*C).det() and (A*B-B*A).det()
    assert all(M[:,j:j+8].rank()==8 for j in range(0,32,8))
    return M
M=check(*map(Integer,[4,2,1,2,3,4,5,4,5]))

N=Matrix.hstack(*M.nullspace())
Z=[N[j:j+8,:].nullspace() for j in range(0,32,8)]
assert N.cols==8 and [len(z) for z in Z]==[2]*4
assert Matrix.hstack(*sum(Z,[])).rank()==8
print(M.rank(),N.cols,[len(z) for z in Z],Matrix.hstack(*sum(Z,[])).rank())
```

```text
24 8 [2, 2, 2, 2] 8
```
