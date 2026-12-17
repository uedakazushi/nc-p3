# 比較直線の特殊点と巡回条件

[主原稿](../../sections/finite_single_line_comparison_extension.tex)。[比較直線](finite-single-line-comparison.md)の特殊点と行の非巡回性を扱う。B の両側巡回性だけを残す。B が ψ の核を e の直線に移すかどうかは ψ B^{-1}e で判定する。

Python 3 と SymPy で五つの有理入力の全32行を消去する。出力は非巡回な行の数 n、ψ B^{-1}e=0 の指標 b、追加の行条件 (1)、比較行列の行列式、階数。階数はそれぞれの既約入力の一般点の下界だけに使う。例外点全体の次元には本文の一様上界を使い、標本のAS性は仮定しない。

```python

from itertools import product
from sympy import Integer, Matrix, eye, symbols, solve



def check(C,D,a,z,n,b,extra,rank):
    rho=Matrix([[1,0]]);phi=Matrix([[0,1]])
    P=D-D[0,0]*eye(2)
    p=(C*D-D*C)[:,1];r=P*p
    L=phi*C.inv();J=rho*D.inv()
    x,y=symbols('x y')
    F=x*eye(2)+y*C+z*D
    F=F.subs(solve(list(L*F-J),[x,y]))
    assert F*C.inv()*r==D.inv()*p
    E=D*F*C.inv()
    e=Matrix([1,0]);psi=e.T
    A=(a-1)*eye(2)+e*psi
    m2=(P*E-eye(2)).columnspace()[0] if extra else Matrix([3,5])
    G=r.row_join(m2)
    H=(E*G).T
    eta=J*C.inv()
    W=(a*eta*G).col_join(Matrix([[a*(eta*G)[0,1],2]]))
    B=(W+eye(2)).inv()
    assert sum(int(not T.det()) for T in [J.col_join(J*C),L.col_join(L*D)])==n
    assert bool(J.col_join(L).det())==bool(n)
    assert (F==2*eye(2) or F==-2*eye(2))==(n==0)
    assert ((psi*B.inv()*e)[0]==0)==bool(b)
    assert (psi*G.inv()*(P*E-eye(2))==Matrix([[0,0]]))==extra
    assert all(T.det() for T in [C,D,A,B,C*D+r*rho,(a-1)*B+e*psi,G,H])
    print(n,b,extra,F.det(),end=" ")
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
    assert M.rank()==rank
    print(rank)

C=Matrix([[2,2],[9,5]])
D=Matrix([[1,1],[5,3]])
check(C,D,2,1,1,0,False,28)
check(C,D,Integer(1)/3,1,1,1,False,28)
check(C,Matrix([[1,1],[Integer(45)/4,3]]),Integer(1)/3,1,2,1,False,28)
for extra in [False,True]:
    check(Matrix([[2,1],[6,7]]),D,2,0,0,0,extra,26)
```

```text
1 0 False -8/3 28
1 1 False -8/3 28
2 1 False -8/3 28
0 0 False 4 26
0 0 True 4 26
```
