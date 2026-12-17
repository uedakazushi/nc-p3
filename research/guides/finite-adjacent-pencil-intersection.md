# 隣接二辺の三因子の交わり

[主原稿](../../sections/finite_adjacent_pencil_intersection.tex)。[四乗式](finite-adjacent-pencil-formula.md)の三因子を B,C,D とする。各二因子の零点を覆う入力の既約性は原稿の入射式による。下記は各一入力で三段目の核次元と四段目の斉次二次式の包の次元を有理数上で確認する。各標本で他の因子が非零であることも確認する。必要なのは二段目までの条件で、有限窓の存在は仮定しない。

リポジトリ直下で Python 3 と SymPy を使い、下記を一時ファイルに保存して `PYTHONPATH=computations python3 -P ファイル名` で実行する。[三段目の組立](../../computations/verify_two_mark_one_line.py)で二段目の等式も検査する。コードの w は主原稿の λ を表す。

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
def q(n):
    blocks=[n[4*i:4*i+4,:].reshape(2,2) for i in range(8)]
    X,Y,Z,T=[blocks[2*i:2*i+2] for i in range(4)]
    return Matrix([(X[x]*Z[z]-Z[z]*X[x])[y,t]+(Y[y]*T[t]-T[t]*Y[y])[x,z] for x,y,z,t in product(range(2),repeat=4)])
for n,y,w,case in [(S.Half,4,-3225,'BC'),(S.Half,4,-725,'BD'),(2,-Rational(17,152),-3225,'CD')]:
    A,B,S0=pair(4,2,1,n)
    C,D,R=pair(3,4,5,y)
    u=Matrix([[-4,0],[0,-4]])
    v=Matrix([[0,1],[0,4]])/4
    r=Matrix([[16,4],[20,5+w]])
    s=-diag(1,0)/4
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    H=B.inv()*r.T;l=(B*A).T*s*D;k=-D.inv()*r;f=-C.T*l.T*A.inv()
    M=odd_matrix(A,B,C,D,R,S0,g,H,i,j,k,l,f,m)
    forms=[B[0,1],w*(C[0,1]+C[1,1])-375*C[1,0],w*D[0,1]-15*(4*(5*D[0,0]-D[1,1])+5*D[0,1])]
    assert ''.join(u for u,v in zip('BCD',forms) if v==0)==case
    N=M.nullspace()
    Q=Matrix.hstack(*[q(n+m)-q(n)-q(m) for i,n in enumerate(N) for m in N[i:]])
    print(case,len(N),Q.rank())
    assert (len(N),Q.rank())==((6,3) if case=='CD' else (4,2))
```

```text
BC 4 2
BD 4 2
CD 6 3
```
