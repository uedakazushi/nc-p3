# 一位置の三割線と異なる二根

[主原稿](../../sections/finite_single_line_ratio.tex)。[隣接二位置](finite-adjacent-pair-bound.md)と同じく、非対角八ブロックの階数1を仮定する。三割線は一位置だけ、二印と第三印は単純で、他の点の被約性は不要である。行列式比が1の場合を含まない。

Python 3 と SymPy で有理数上、可逆交換子と可換対の順に計算する。三段目の32列は X,Y,Z,T それぞれ二個の行列の行優先順。零空間の標準基底は簡約行階段形で自由列の昇順に一つずつ1を入れる。零始まりの添字で (1,2,5) と (1,3) に制限し、二次部分の係数を読む。既約入力の開集合での次元上界に使う標本であり、そのAS性を仮定しない。

```python

from itertools import product
from sympy import Matrix, eye, symbols


def check(C,D,R):
    B=Matrix([[2,1],[1,3]])
    e=eye(2)[:,0];psi=e.T
    A=eye(2)+e*psi
    z=2*(R.det()/(C.det()*D.det())-1)
    be=(z+1)/(B.inv()[0,0])
    print('z,beta',z,be)
    W=(be*B.inv()-eye(2))/z
    def rank1(L):
        assert L.rank()==1
        v=next(s for s in L.columnspace())
        return v,L[list(v).index(next(x for x in v if x)),:]/next(x for x in v if x)
    r,rho=rank1(R-C*D)
    p,phi=rank1(R-D*C)
    G=r*psi*W;F=phi.T*psi
    H=W*e*p.T;i=e*rho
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
    if N.cols:
        ts=symbols('v:'+str(N.cols))
        sol=dict(zip(vs,N*Matrix(ts)))
        U=[mat.xreplace(sol) for mat in X+Y+Z+T]
        def com(P,Q):return P*Q-Q*P
        q=Matrix([com(U[x],U[4+z])[y,t]+com(U[2+y],U[6+t])[x,z] for x,y,z,t in product(range(2),repeat=4)])
        assert A*B+j*m==B+be*e*psi and R==C*D+G*i
        assert N.shape==(32,8) and M.rank()==24
        assert all(L.det()!=0 for L in (A,B,C,D,R,B+be*e*psi))
        assert z*be!=0
        assert all(Matrix.hstack(a,H*a).det()!=0 for a,H in [(r,C),(p,D)])
        assert all(Matrix.vstack(a,a*H).det()!=0 for a,H in [(rho,D),(phi,C)])
        from itertools import combinations_with_replacement
        from sympy import prod,Poly
        moving=[ts[j] for j in ([1,2,5] if C*D!=D*C else [1,3])]
        cut=[k.xreplace({t:0 for t in ts if t not in moving}) for k in q]
        mon=[prod(t) for t in combinations_with_replacement(moving,2)]
        mat=Matrix([[Poly(k,*moving).coeff_monomial(m) for m in mon] for k in cut])
        assert mat.rank()==len(mon)
        print('linear rank, dimension of slice, quadratic rank',M.rank(),len(moving),mat.rank())
    else:
        raise AssertionError()
check(Matrix.diag(2,3),Matrix([[1,1],[1,2]]),Matrix([[4,5],[5,9]]))
check(Matrix.diag(2,3),Matrix.diag(5,7),Matrix([[12,2],[4,25]]))
```

```text
z,beta 5/3 40/9
linear rank, dimension of slice, quadratic rank 24 3 6
z,beta 82/105 187/63
linear rank, dimension of slice, quadratic rank 24 2 3
```
