# 階数一交換子と等方直線

[主原稿](../../sections/finite_rank_one_contraction.tex)。[第一縮約の極化](finite-invertible-trace-span.md)で交換子が階数一の場合を使う。ここでは四次条件の二次部分が定数二項の包に入ることを核全体で仮定する。全段を解く一点だけではこの仮定を満たすとは限らない。

以下は Python 3 と SymPy で有理関数の恒等式を照合する。c,d は C の対角、u,v は D の対角、w は D の右上である。A の逆行列を M として二つの積と V2 の評価、三段目の第一式の両側に M を掛けた結果を検査する。M の左下が零でも代入できる式だけを用いる。

```python
from sympy import *
a,b,p,q,r,c,d,u,v,w,x,y,z,t,s,m,n,a1=symbols('a b p q r c d u v w x y z t s m n a1')
H=Matrix([[a,b],[b,0]])
f=Matrix([[0,p],[q,r]])
C=diag(c,d)
D=Matrix([[u,w],[0,v]])
I=eye(2)
e=I[:,0]
o=I[:,1]
E=e*o.T
i=H*f.T-C*D+D*C
G=i*D.inv()
F=C.inv().T*f
M=Matrix([[x,y],[z,t]])
A=M.inv()
B=Matrix([[s,m],[n,a1]])
j=-A*G
lT=-F*A
k=-D.inv()*H.T*B.T
m0=-C.inv()*B
def check(R):
    assert all(cancel(x)==0 for x in R)
U=I+i*D.inv()*C.inv()
V=I+H*D.inv().T*C.inv().T*f
check(A*U*B-A*B-j*m0)
check(B*V*A-B*A-k.T*lT)
check(U.diagonal()-Matrix([[1+b*p/(c*u),1+b*q/(d*v)]]))
check(V.diagonal()-U.diagonal()[:,::-1])
assert cancel(U[1,0])==cancel(V[1,0])==0
check(k.T*o*e.T*lT-j*e*o.T*m0-b*p*(B*E*A/(v*c)-A*E*B/(u*d)))
print('two products and the second constant OK')
alpha,beta=symbols('alpha beta')
Y=alpha*A*e
T=beta*o.T*A
R=M*((A*E-E*A)/b+j*o*T-j*e*o.T/(b*(c-d))-Y*o.T*lT+e*e.T*lT/(u-v))*M
S=(E*M-M*E)/b-beta*G*o*o.T+alpha*e*o.T*F+p*E*M/(u*(c-d))-p*M*E/(c*(u-v))
check(R-S)
check([S[0,0]-z/b-alpha*q/d-p*z/(u*(c-d)),S[0,1].diff(x)+1/b+p/(c*(u-v))])
check(M*(j*e*T-Y*e.T*lT)*M-p*(alpha/c-beta*b/u)*E)
print('two evaluations and pivots OK')
```

```text
two products and the second constant OK
two evaluations and pivots OK
```
