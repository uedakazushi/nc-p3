# 一辺可逆な一位置の三割線

[主原稿](../../sections/finite_single_line_invertible.tex)。[二位置以上の重なり](finite-adjacent-unit.md)を除いた一位置の三割線で、g が可逆で h は階数1の場合。二印と第三印は単純とする。三段目の核に T の各値と C の可換性を課すと、失う次元は4以下である。二つの跡で復元する際、J が C に関し非巡回的なら隣接射影だけを数える。この場合は四段目の定数項で一つ落とす議論を使わず、底の固有直線の指定を数える。

次は Python 3 と SymPy を用いた有理数上の独立な検算例である。非可換対で第二係数が1と0の場合について二つの積、非不変性と三段目の階数を調べる。全域の証明は本文の線型代数と次元計数による。この二例のAS性を仮定しない。

```python
from itertools import product
from sympy import Matrix, eye, symbols
def check(C,D,zero):
    R=(D*C)[:1,:].col_join((C*D)[1:,:])
    z=R.det()/(C.det()*D.det())-1
    print('z',z,end=" ")

    r=eye(2)[:,0];p=eye(2)[:,1]
    rho=(R-C*D)[0,:];phi=(R-D*C)[1,:]
    L=phi*C.inv()
    assert Matrix.vstack(L,L*D).det()!=0
    assert Matrix.vstack(phi,phi*C).det()!=0
    assert Matrix.vstack(rho,rho*D).det()!=0
    assert Matrix.hstack(p,D*p).det()!=0
    psi=Matrix([[1,0]]);v=Matrix([[0,1]])
    a=1/(z+1) if zero else 3
    e=Matrix([a-1,0 if zero else 1]);A=eye(2)+e*psi
    B=Matrix([[2,1],[1,3]]) if zero else Matrix([[1-a*z*2,-a*z*5],[2,5]])
    W=int(not zero)*B.inv()-eye(2)
    i=e*rho;F=phi.T*psi
    H=W*e*p.T/(a*z)
    l0=rho*D.inv()*C.inv()
    o=Matrix([[0,-1],[1,0]])
    G=r*psi*W/(a*z)+2*o*l0.T*e.T*o
    assert G.det()!=0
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
    assert A*B+j*m==B*A+k.T*l.T==B+int(not zero)*e*psi
    assert all(Q.det()!=0 for Q in [A,B,C,D,R,A*B+j*m,G])
    w=W*e/(a*z)
    assert Matrix.hstack(w,B*w).det()!=0
    assert M.rank()==28
    print("beta, rank",int(not zero),M.rank())

for zero in (False,True):
    check(Matrix([[2,1],[1,3]]),Matrix([[1,1],[1,3]]),zero=zero)
```

```text
z 2/5 beta, rank 1 28
z 2/5 beta, rank 0 28
```
