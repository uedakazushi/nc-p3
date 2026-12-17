# 固有行と三割線の全域上界

[主原稿](../../sections/finite_single_line_eigenrow.tex)。[比較直線の特殊点](finite-single-line-comparison-extension.md)で残った固有行を扱う。位置を交換すれば固有列の場合も従う。最後の系は反対二位置がどちらも射影非同定で、四辺有限かつ点グラフ被約な場合の全階数を含む。未知成分の一般点での三割線の存在には別途 two-mark-forced-line を使う。

Python 3 と SymPy で有理数上の三段目の階数と ηr を表示する。最初が非巡回な行の既約入力の標本で、二番目は巡回な比較例である。階数計算は前者で階数25以下が真の閉条件であることに使う。標本の有限窓への補完やAS性は不要である。

```python

from itertools import product
from sympy import Matrix, eye, symbols



def check(C,D,noncyclic):
    rho=Matrix([[1,0]]);phi=Matrix([[0,1]])
    P=D-D[0,0]*eye(2)
    p=(C*D-D*C)[:,1];r=P*p
    L=phi*C.inv();J=rho*D.inv()
    assert (J.col_join(J*C).det()==0)==noncyclic
    eta=J*C.inv();theta=L*D.inv()
    a=2
    G=eye(2)
    B=Matrix([[1,0],[3,2]])
    e=r; psi=a*eta
    A=(a-(psi*e)[0])*eye(2)+e*psi
    # B must have left eigenrow psi
    V=psi.col_join(Matrix([[1,2]]))
    B=V.inv()*B*V
    W=2*B.inv()-eye(2)
    S=(a-(psi*e)[0])*B+2*e*psi
    o=Matrix([[0,-1],[1,0]])
    H=(W*e*p.T)/(a*(eta*r)[0])+o*psi.T*theta*o
    assert psi*B==psi and B*e!=e
    assert all(T.det() for T in [C,D,A,B,C*D+r*rho,S,G,H])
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
    assert M.rank()==28
    print(M.rank(),(eta*r)[0])

D=Matrix([[1,1],[5,3]])
check(Matrix([[2,2],[9,5]]),D,True)
check(Matrix([[2,1],[3,7]]),D,False)
```

```text
28 -3
28 -47/22
```
