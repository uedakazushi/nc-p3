# 四積単位の八乗式と全域上界

[主原稿](../../sections/finite_four_edges_identity.tex)。[一組解](finite-four-edges-pure.md)を調べた後、四積単位の場合には三段目の行列式を八乗式に帰着する。四積とは本文の E,W,F,Y′ である。

Python 3 と SymPy で有理数上の二例を照合する。出力は j の係数、三段目の階数、各組の列階数、縮約した定数の階数、八乗の基になる跡。係数15のとき全ての基底対で極化の階数6も検証する。係数1のときは行列式が非零となる。前者を一般点に使うのは既約入力上で一般核次元が8である場合のみで、AS性や有限窓への補完は仮定しない。

```python

from itertools import product
from sympy import Matrix, eye, symbols



def check(A,B,C,D,G,U,a=15):
    R=C*D;S=A*B
    H=U.T
    m=-C.inv()*G*B
    j=a*(G*A.inv()).adjugate()*C
    i=-A.inv()*j*D
    k=-D.inv()*U*B.T
    l=(U*A.inv().T).adjugate()*D
    F=(-A.inv().T*l*C).T
    assert C*D+G*i==R and A*B+j*m==S
    blocks = {name: [Matrix(2, 2, lambda r, q: symbols(f"{name}{idx}{r+1}{q+1}"))
                     for idx in (1, 2)] for name in "XYZT"}
    X, Y, Z, T = blocks.values()
    equations = {}
    for x, y, z in product(range(2), repeat=3):
        triple = f"{x+1}{y+1}{z+1}"
        equations[1, triple] = ((A*Z[y]-Z[y]*A)[x,z] + (j*T[z])[x,y] - (l*Y[x])[z,y])
        equations[2, triple] = ((C*T[z]-T[z]*C)[x,y] + (G*Z[y])[x,z] - (F*X[x])[y,z])
        equations[3, triple] = ((X[x]*B-B*X[x])[y,z] + (Y[y]*m)[x,z] - (T[z]*k)[x,y])
        equations[4, triple] = ((Y[y]*D-D*Y[y])[x,z] + (X[x]*i)[y,z] - (Z[z]*H)[y,x])
    vs=[v for pair in blocks.values() for mat in pair for v in mat]
    M=Matrix(list(equations.values())).jacobian(vs)
    assert C*D+G*i==D*C+H.T*F.T and A*B+j*m==B*A+k.T*l.T
    ranks=[M[:,j:j+8].rank() for j in range(0,32,8)]

    u=G*A.inv();v=j*C.inv()
    r=U*B.T;s=(B*A).inv().T*l*D.inv()
    assert all(T.rank()==1 and all(T) for T in [G,H,i,j,k,l,m,F])
    assert all(P==Matrix.zeros(2) for P in [u*v,v*u,r*s,s*r])
    trace=lambda X,Y:(Y*(u*X*v-r*X.T*s)).trace()
    det0=(A.det()*B.det()*C.det()*D.det())**2*(trace(A,C)*trace(B,D))**4
    assert M.det() in (det0,-det0)
    print(a,M.rank(),ranks,(k*l-m*j).rank(),trace(A,C))
    if a!=15:
        assert M.rank()==32
        return
    assert M.rank()==24 and (k*l-m*j).rank()==2
    N=M.nullspace()
    def q(n):
        blocks=[n[4*i:4*i+4,:].reshape(2,2) for i in range(8)]
        X,Y,Z,T=[blocks[2*i:2*i+2] for i in range(4)]
        return Matrix([(X[x]*Z[z]-Z[z]*X[x])[y,t]+(Y[y]*T[t]-T[t]*Y[y])[x,z] for x,y,z,t in product(range(2),repeat=4)])
    rank=Matrix.hstack(*[q(n+m)-q(n)-q(m) for i,n in enumerate(N) for m in N[i:]]).rank()
    assert rank==6
    print("quadratic span",rank)
A=Matrix.diag(2,3);B=Matrix.diag(5,7)
C=Matrix.diag(2,5);D=Matrix.diag(3,7)
G=Matrix([[1,1],[1,1]]);U=Matrix([[1,3],[5,15]])
check(A,B,C,D,G,U)
check(A,B,C,D,G,U,1)
```

```text
15 24 [8, 8, 8, 8] 2 0
quadratic span 6
1 32 [8, 8, 8, 8] 2 -7
```
