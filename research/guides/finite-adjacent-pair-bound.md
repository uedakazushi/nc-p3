# 隣接二位置の三割線と一位置への帰着

[主原稿](../../sections/finite_adjacent_pair_bound.tex)。[反対二位置](finite-opposite-nonscalar.md)を含まない重なりを扱う。非対角八ブロックがすべて階数1の許容組に限る。位置0,1の三割線だけでは h の階数1を保証しない。比1なら三割線の両側判定で行と列の零が組になり、一方だけが消える。比が異なれば、三段目の核の下界に頼らず、定数項で全域、二次部分で一般入力の上界を与える。

Python 3 と SymPy で有理数上の入力、二積、線型核と二次部分を検算する。三段目の32列は X,Y,Z,T それぞれ二個の行列の行優先順とする。二つの Hesse 行列をベクトル化して独立性を調べる。標本は既約入力上での小行列式の非消滅のために使い、この入力の点配置やAS性を仮定しない。

```python

from itertools import product
from sympy import Matrix, eye, symbols


def check(B,D,psi,chi,be=3,c=2,u=5,x=1,y=1):
    e,r=eye(2)[:,0],eye(2)[:,0]
    a=c+(psi*e)[0];n=u+(chi*r)[0]
    A=c*eye(2)+e*psi;C=u*eye(2)+r*chi
    W=be*B.inv()-eye(2)
    z=(psi*W*e)[0]
    ta=(n*z/a+(chi*r)[0])/(chi*D.inv()*r)[0]
    G=x*r*psi*W;F=y*chi.T*psi
    H=W*e*((ta*eye(2)-D)*r).T/(z*y)
    i=e*chi*(ta*eye(2)-D)/(z*x)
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
    assert N.shape==(32,8) and N[:16,:].rank()==8
    if N.cols:
        ts=symbols('v:'+str(N.cols))
        sol=dict(zip(vs,N*Matrix(ts)))
        U=[mat.xreplace(sol) for mat in X+Y+Z+T]
        def com(P,Q):return P*Q-Q*P
        q=Matrix([com(U[x],U[4+z])[y,t]+com(U[2+y],U[6+t])[x,z] for x,y,z,t in product(range(2),repeat=4)])
        from sympy import hessian
        R=C*D+G*i
        S=A*B+j*m
        assert R==u*D+ta*r*chi and S==c*B+be*e*psi
        assert R.det()*A.det()*B.det()==S.det()*C.det()*D.det()!=0
        assert S.det()!=A.det()*B.det()
        assert all(H0.rank()==1 for H0 in (G,F,H,i))
        assert (chi*D.inv()*r)[0]!=0 and z*ta!=0
        for row,U0 in [(G[0,:],B),(i[0,:],D)]:
            assert Matrix.vstack(row,row*U0).det()!=0
        L,Q=[hessian(r,ts) for r in q[:2]]
        assert L.rank()==8 and Matrix([list(L),list(Q)]).rank()==2
        print("z, tau, ratio",z,ta,S.det()/(A.det()*B.det()))
        print("linear rank, first Hessian rank, independent outputs",M.rank(),L.rank(),2)
check(Matrix([[2,1],[5,1]]),Matrix([[1,2],[4,2]]),Matrix([[1,2]]),Matrix([[3,4]]))
```

```text
z, tau, ratio 1 73/5 11/3
linear rank, first Hessian rank, independent outputs 24 8 2
```
