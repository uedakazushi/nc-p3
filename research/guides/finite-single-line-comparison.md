# 非可換な二辺の比較直線

[主原稿](../../sections/finite_single_line_comparison.tex)。[可換な場合](finite-single-line-commuting.md)に続き、非可換な場合の巡回条件 (1) を扱う。底の既約な入力は本文の定理の証明に従う。直線上で二つの指定点は各々一意である。

Python 3 と SymPy を使い、有理数上で三段目の全32行を立てて消去する。出力は直線上の指定（None は y=0、数値は z の指定）、比較行列の行列式、階数、T と Y をそれぞれ中心化環に制限した核の次元。三つの階数28が各入力での階数下界を一般点に与える。全点の核上界は本文の線型代数による。標本にAS性や補完の存在は仮定しない。

```python

from itertools import product
from sympy import Matrix, eye, symbols, solve



def check(C,D,z=None):
    rho=Matrix([[1,0]]);phi=Matrix([[0,1]])
    P=D-D[0,0]*eye(2)
    p=(C*D-D*C)[:,1];r=P*p
    L=phi*C.inv();J=rho*D.inv()
    x,y=symbols('x y')
    F=x*eye(2)+y*D if z is None else x*eye(2)+y*C+z*D
    F=F.subs(solve(list(L*F-J),[x,y]))
    assert F*C.inv()*r==D.inv()*p
    E=D*F*C.inv()
    e=Matrix([1,0]);psi=e.T
    a=2;A=eye(2)+e*psi
    G=r.row_join(Matrix([3,5]))
    H=(E*G).T
    eta=J*C.inv()
    W=(a*eta*G).col_join(Matrix([[a*(eta*G)[0,1],2]]))
    B=(W+eye(2)).inv()
    assert all(x.det() for x in [J.col_join(J*C), L.col_join(L*D), J.col_join(L), J.col_join(phi)])
    assert (C*D+r*rho).det() and (B+e*psi).det()
    assert (W+eye(2))*B==eye(2) and F.det()
    print(z,F.det(),end=" ")
    assert G.det()*H.det()*B[0,1]!=0
    i=e*rho;F=phi.T*psi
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
    vs=[v for pair in blocks.values() for mat in pair for v in mat]
    M=Matrix(list(equations.values())).jacobian(vs)
    assert C*D+G*i==D*C+H.T*F.T and A*B+j*m==B*A+k.T*l.T
    N=Matrix.hstack(*M.nullspace())

    assert M.rank()==28
    print(M.rank(),*[N.cols-(Matrix([x for mat in m for x in c*mat-mat*c]).jacobian(vs)*N).rank() for m,c in [(T,C),(Y,D)]])
for z in (None,0,1):
    check(Matrix([[2,1],[3,7]]),Matrix([[1,1],[5,3]]),z)
```

```text
None 121/46 28 2 2
0 33/4 28 2 2
1 193/12 28 1 1
```
