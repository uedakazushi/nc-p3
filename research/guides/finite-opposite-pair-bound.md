# 反対二位置の三割線と可換二次元代数

[主原稿](../../sections/finite_opposite_pair_bound.tex)。[四本の場合](finite-four-trisecant-bound.md)とは別に、二つの第三印だけを仮定する。行列式比1のもとで lem:two-mark-overlap-opposite の最後の射影を全域で反転する。

Python 3 と SymPy で有理関数の恒等式を検査する。入力の既約性と巡回列、巡回行による一意な正則解を先に証明する。そこで恒等式の確認だけは相異なる固有値を持つ稠密開でよい。C と D を同時に対角化して r を単位元に取り、二成分の差で積対合を与える。コードの h,g は本文の二つの非零倍率である。割る量は非零の固有値と固有値差、非零倍率、P の二成分とその積である。重根で対角化を適用しない。最後の出力は P が単位元のときの交換子の非対角成分である。

```python
from sympy import Matrix,diag,symbols,cancel,zeros
from itertools import product
a,b,c,d,c1,c2,d1,d2,p1,p2,h,g=symbols('a b c d c1 c2 d1 d2 p1 p2 h g',nonzero=True)
A=diag(a,c)
B=diag(b,d)
C=diag(c1,c2)
D=diag(d1,d2)
P=diag(p1,p2)
r=Matrix([1,1])
p=P*r
tau=Matrix([[1,-1]])
E=C*D
rho=h*tau*E
phi=g*tau*E*P.inv()
R=g/h
M=-d*C.inv()*r
K=-d*D.inv()*p
J=-a*rho*D.inv()
L=-a*phi*C.inv()
U,V=[Matrix(symbols(pair)) for pair in ('u1 u2','v1 v2')]
def pair(W):
    return tau*E*P.inv()*diag(*W)
def comm(A,B):return A*B-B*A
X=[[U,V],[R*V,Matrix(symbols('x1 x2'))]]
Z=[[Matrix([symbols('z1 z2')]),h*pair(U)],[g*pair(U),g*pair(V)]]
def solve(C,F,v,w,left):
    assert F[0,0]==F[1,1]==0
    H=Matrix(2,2,lambda i,j:0 if i==j else F[i,j]/(C[i,i]-C[j,j]))
    rem=w-(v*H if left else H*v)
    return H+diag(*(rem[i]/v[i] for i in range(2)))
T=[];Y=[]
for i in range(2):
    Ft=X[0][i]*phi-r*Z[1][i]
    Fy=X[i][0]*rho-p*Z[i][1]
    if i==0:
        T.append(solve(C,Ft,K,(b-d)*X[1][0],False))
        Y.append(solve(D,Fy,M,(b-d)*X[0][1],False))
    else:
        T.append(solve(C,Ft,J,(c-a)*Z[0][1],True))
        Y.append(solve(D,Fy,L,(c-a)*Z[1][0],True))
    assert all(cancel(u)==0 for u in comm(C,T[i])-Ft)
    assert all(cancel(u)==0 for u in comm(D,Y[i])-Fy)
for y,t in product(range(2),repeat=2):
    row=(A[y,y]-A[t,t])*Z[y][t]+(J*T[t] if y==0 else zeros(1,2))-(L*Y[y] if t==0 else zeros(1,2))
    col=(B[t,t]-B[y,y])*X[y][t]+(Y[y]*M if t==1 else zeros(2,1))-(T[t]*K if y==1 else zeros(2,1))
    assert all(cancel(u)==0 for u in [*row,*col])
print('PASS: all 32 identities')
W=p*phi+K*L-R*(r*rho+M*J)
ratio=g*((p1/p2-1)*c2*d2+a*d*(p1*d2/(p2*d1)-c2/c1))
assert cancel(W[0,1]+ratio)==0
print('PASS: nonzero constant on a dense open')
P0={p1:1,p2:1}
val=comm(Y[0],T[0]).xreplace(P0)[0,1]
print('P=1:',val.factor())
```

```text
PASS: all 32 identities
PASS: nonzero constant on a dense open
P=1: -c2*d2*g*(b - d)*(u1 - u2)*(v1 - v2)*(c1*d2 - c2*d1)/(d*(c1 - c2)*(d1 - d2))
```
