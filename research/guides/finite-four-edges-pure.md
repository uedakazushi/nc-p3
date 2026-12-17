# 四辺の一組解と四段目の縮約

[主原稿](../../sections/finite_four_edges_pure.tex)。[三割線の全域評価](finite-single-line-eigenrow.md)の後で三割線がなく四辺が階数1の場合を調べる。X に一組解があれば、核次元8でも縮約によって補完の上界が改善される。縮約の定数が零なら倍率の一自由度を失う。

Python 3 と SymPy で有理数上の五例を照合する。出力は行列式比、三段目の階数、各組だけの列階数、交換子と縮約した定数の階数。これらは式の検査で、全域上界の証明に標本は使わない。三割線の不存在や有限窓への補完も標本には仮定しない。

```python

from itertools import product
from sympy import Matrix, eye, symbols



def check(A,C,D,R,B=Matrix.diag(1,3)):
    I=eye(2);delta=R.det()/(C*D).det()
    S=A+((3*delta-1)/A[1,1])*A*(B-I)*A/2
    def node(P,Q):
        P,Q=I-P,I-Q
        assert P.rank()==Q.rank()==1
        i,j=next((i,j) for i,j in product(range(2),repeat=2) if P[i,j])
        k,l=next((k,l) for k,l in product(range(2),repeat=2) if Q[k,l])
        X=P[:,j]*Q[k,:]
        Y=Q[:,l]*P[i,:]/(P[i,j]*Q[k,l]*Q.trace())
        assert X*Y==P and Y*X==Q
        return X,Y
    u,v=node(R*(C*D).inv(),S*(A*B).inv())
    rr,ss=node(R*(D*C).inv(),(S*(B*A).inv()).T)
    G=u*A;j=v*C;m=-C.inv()*G*B;i=-A.inv()*j*D
    H=B.inv()*rr.T;l=(B*A).T*ss*D
    F=(-A.inv().T*l*C).T;k=-D.inv()*rr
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
    assert ranks[0]==6 and M.rank()==24
    K=H.T*F.T-G*i
    assert K==C*D-D*C
    T0=k*l-m*j
    print(delta,M.rank(),ranks,K.rank(),(K+T0).rank())
    assert K.rank() and (K+T0).rank()

C=Matrix.diag(2,3);D=Matrix([[1,1],[1,2]])
R=Matrix([[2,2],[2,1]])
for A in (Matrix([[2,1],[2,3]]),Matrix([[2,1],[3,4]]),Matrix([[2,5],[4,3]])):
    check(A,C,D,R)
for C,D in [(Matrix([[2,1],[3,5]]),Matrix([[1,1],[1,2]])),(Matrix([[3,2],[1,3]]),Matrix([[1,1],[3,4]]))]:
    R=(C*D)[:1,:].col_join((D*C)[1:,:])
    check(Matrix([[2,5],[4,3]]),C,D,R)
```

```text
-1/3 24 [6, 8, 6, 8] 2 2
-1/3 24 [6, 8, 8, 8] 2 2
-1/3 24 [6, 8, 8, 8] 2 2
1/7 24 [6, 8, 8, 8] 2 2
19/7 24 [6, 8, 8, 8] 2 2
```
