# 一つの許容組による有限成分の排除

[主原稿](../../sections/finite_single_line_unit.tex)。[異なる二根](finite-single-line-ratio.md)と同じ階数・単純性の下で行列式比1を扱う。S=AB=BA なら随伴行列により隣接射影で二次元を失う。R=CD=DC なら A の二根を分け、異なる場合には可換対の跡で六座標に抑える。後者の既約入力で一般の三段目が四次元以下になることを確認する。

Python 3 と SymPy で有理数上の二積、非不変性、線型階数、核次元と隣接射影階数を検算する。標本にAS性は課さない。最後の系は八ブロックの階数1と三割線の存在を強制する既存二定理を引き続き使う。

```python

from itertools import product
from sympy import Matrix, eye, symbols



def check(C,D,B,c,a,r,p,J,L):
    e=eye(2)[:,0];psi=e.T*(a-c);t=eye(2)[:,1]
    A=c*eye(2)+e*psi
    be=1/B.inv()[0,0]
    R=C*D
    J=J*((a-c)*B[0,1]/B[1,1]/(J*C.inv()*r)[0])
    L=L*(B[1,0]/B[1,1]/(L*D.inv()*p)[0])
    G=r*t.T;H=t*p.T
    F=-C.T*L.T*psi/a;i=-e*J*D/a
    m=-C.inv()*G*B;k=-D.inv()*H.T*B.T
    l=-A.T*F.T*C.inv();j=-A*i*D.inv()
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
    from sympy import factor,cancel
    vs=[v for pair in blocks.values() for mat in pair for v in mat]
    M=Matrix(list(equations.values())).jacobian(vs)
    assert C*D+G*i==D*C+H.T*F.T and A*B+j*m==B*A+k.T*l.T
    N=Matrix.hstack(*M.nullspace())
    assert A*B+j*m==c*B+be*e*psi and R==C*D+G*i
    assert all(P.det()!=0 for P in (A,B,C,D,R,A*B+j*m))
    assert all(P.rank()==1 for P in (G,H,F,i,j,k,l,m))
    assert all(Matrix.hstack(v,P*v).det()!=0 for v,P in [(r,C),(p,D)])
    assert all(Matrix.vstack(v,v*P).det()!=0 for v,P in [(J,D),(L,C)])
    assert B[0,1]*B[1,0]*B[1,1]!=0
    projection=N[:8,:].col_join(N[24:,:])
    print(M.rank(),N.cols,projection.rank())
    assert (M.rank(),N.cols,projection.rank())==(28,4,2)

check(Matrix.diag(2,3),Matrix.diag(5,7),Matrix([[2,1],[1,3]]),1,2,Matrix([1,2]),Matrix([1,3]),Matrix([[4,1]]),Matrix([[1,2]]))
```

```text
28 4 2
```
