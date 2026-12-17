# スカラー入力と三つの冪零行列

[主原稿](../../sections/finite_scalar_polarization.tex)。[等方直線](finite-rank-one-contraction.md)までの二補題を使う。階数一の底が存在しないという結論には、そこでの次元計算は不要である。可逆な交換子については第一の縮約だけでなく、第二交換子の微分の像を使う。

[参照網](manuscript-links.md)で gather(['cor:scalar-polarization-commute']) を調べると、[全辺可逆な場合の下界](finite-weight-cover.md)を経由する。底次元20の等号定理、二縮約の一般階数上界、一律の九次元下界を使わない。共通スカラー四積からの続きは[判別式の評価](finite-scalar-discriminant.md)を使う。

以下は Python 3 と SymPy による検算。C の対角を c,d、D の対角を u,v、右上を w とする。八つの跡で自由な成分を一つ残し、残り七つの係数行列の小行列式は w と対角差が非零な全域で消えない。s は左固有行の第二成分である。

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
U=Matrix(2,2,symbols('U:4'));V=Matrix(2,2,symbols('V:4'))
W=[U,V]
eq=[]
for R in [I,C]:
 eq+=list(sum((R[j,:]*W[j] for j in range(2)),zeros(1,2))-R[:,0].T*f*H)
for R in [I,D]:
 eq+=list(sum((W[j]*R[j,:].T for j in range(2)),zeros(2,1))-i*R[:,0])
sol={U[0,0]:b*p,U[0,1]:0,U[1,0]:0,U[1,1]:0,
     V[0,1]:0,V[1,0]:0,V[1,1]:0}
assert all(expand(j.subs(sol))==0 for j in eq)
K=Matrix(eq).jacobian(list(U)+list(V))
print('minor',factor(K.extract([0,1,2,3,4,5,7],[0,1,2,3,5,6,7]).det()))
for P,t0 in [(U,p),(V,V[0,0]/b)]:
    assert (P.subs(sol)-t0*E*H).expand().is_zero_matrix
beta=e+s*o
tau=Matrix([x,y])
r0=(e.T*f*H*beta)[0]*x-(e.T*i*e)[0]*tau.dot(beta)
assert expand(r0+b*p*s*y)==0
print('scalar hyperplane and traces OK')
Q=Matrix([[0,1],[-1,0]])
ns=[Q*t*t.T for t in (e,o,e+o)]
assert all((j*j).is_zero_matrix for j in ns)
print('nilpotent span', Matrix.hstack(*[j.reshape(4,1) for j in ns]).rank())
```

```text
minor w*(c - d)**2
scalar hyperplane and traces OK
nilpotent span 3
```
