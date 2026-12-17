# 二対とも非可換な場合の全域上界

[主原稿](../../sections/finite_adjacent_pencil_extension.tex)。[一般の四乗式](finite-adjacent-pencil-formula.md)から二つの対角基底変換で得る。零係数への延長は二つの旗の相対空間の局所自明性による。以下は二つの右上成分が片方だけ零、両方零、両方非零の四入力での独立な検算で、全域の証明は原稿にある。

リポジトリ直下で Python 3 と SymPy を使い、下記を一時ファイルに保存して `PYTHONPATH=computations python3 -P ファイル名` で実行する。[三段目の組立](../../computations/verify_two_mark_one_line.py)で二段目も検査する。零でない予測値と32次行列式の一致を有理数上で確認し、右上二成分とそこから従う階数を表示する。

```python
from sympy import *
from verify_two_mark_one_line import odd_matrix
def pair(e,x):
    J=Matrix([[1,e],[0,5]])
    H=Matrix([[5,0],[x,1]])
    C=Matrix([[10+(e*3-x*(1+2*e))/Integer(4),1],[3,2]])
    Z=Matrix(2,2,symbols('b:4'))
    rows=Matrix(list(J*C*Z-H*Z*C)).jacobian(list(Z))
    P,Q=[p.reshape(2,2) for p in rows.nullspace()]
    D=P+7*Q
    assert C.det()*D.det()!=0 and J*C*D==H*D*C
    return C,D,J*C*D
for a,b in [(0,1),(1,0),(0,0),(2,3)]:
    A,B,S=pair(b,3)
    C,D,R=pair(a,5)
    mu=Integer(7);lam=Integer(11)
    u=Matrix([[-mu,(b*mu-a)/4],[0,-1]])
    v=Matrix([[0,b],[0,4]])
    r=Matrix([[4,3],[5,(lam+15)/4]])
    s=-diag(1,0)
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    H=B.inv()*r.T;l=(B*A).T*s*D;k=-D.inv()*r;f=-C.T*l.T*A.inv()
    M=odd_matrix(A,B,C,D,R,S,g,H,i,j,k,l,f,m)
    U=A[0,1]+b*A[1,1]
    LC=lam*(C[0,1]+a*C[1,1])-25*mu*(16-3*b)*C[1,0]
    LD=lam*D[0,1]-mu*(16-3*b)*(D[1,0]+5*D[0,0])
    rhs=(A*B*C*D).det()**2*(U*B[0,1]*LC*LD)**4/(5**6*4**8)
    assert rhs!=0 and M.det(method='domain-ge')==rhs
    print(a,b,32)
```

```text
0 1 32
1 0 32
0 0 32
2 3 32
```
