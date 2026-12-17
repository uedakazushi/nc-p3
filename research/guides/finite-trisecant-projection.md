# 一位置の三割線と四つの方向

[主原稿](../../sections/finite_trisecant_projection.tex)。[二平方の証明](../../sections/finite_single_line_ratio.tex)の第一式に $lY$ が残る。$T=0$ だけで交換子の像を指定した推論を撤回し、引数を $\ker\psi$ に制限して二行で復元する。隣接配置の二箇所は $Y=0$ を課している。従来の補完次元の上界7と6、射影次元74は維持される。位置交換で二組の入力を得る際には二つの印の順序を保つ。

[異なる二根の第一標本](finite-single-line-ratio.md)で、二つの射影の単射性と補正した持ち上げを Python 3 と SymPy で調べる。二つの入力を各々二変数で取り、斉次二次部分の二係数と四つの混合評価を有理数上で確認する。四直線という主張は集合についてのものである。

```python
from sympy import Matrix, eye, symbols, diag, expand
from itertools import product
I=eye(2)
e=I[:,0]
psi=e.T
A=I+e*psi
B=Matrix([[2,1],[1,3]])
C=diag(2,3)
D=Matrix([[1,1],[1,2]])
r=Matrix([2,2])
p=Matrix([2,3])
rho=Matrix([[2,3]])/2
phi=Matrix([[1,1]])
beta=I[0,0]*40/9
z=I[0,0]*5/3
W=(beta*B.inv()-I)/z
s=psi*W
w=W*e
g=r*s
h=w*p.T
f=phi.T*psi
i=e*rho
j=-A*i*D.inv()
m=-C.inv()*g*B
l=-A.T*f.T*C.inv()
k=-D.inv()*h.T*B.T
assert C*D+g*i==D*C+h.T*f.T
assert A*B+j*m==B*A+k.T*l.T
def com(H,L):
    return H*L-L*H
def mat(X,Y,Z,T):
    eq=[]
    for a,b,c in product(range(2),repeat=3):
        eq.extend([com(A,Z[b])[a,c]+(j*T[c])[a,b]-(l*Y[a])[c,b],
                   com(C,T[c])[a,b]+(g*Z[b])[a,c]-(f*X[a])[b,c],
                   com(X[a],B)[b,c]+(Y[b]*m)[a,c]-(T[c]*k)[a,b],
                   com(Y[b],D)[a,c]+(X[a]*i)[b,c]-(Z[c]*h)[b,a]])
    return Matrix(eq)
q=symbols('q:32')
L=mat(*[[Matrix(2,2,q[j:j+4]) for j in (b,b+4)]
          for b in range(0,32,8)]).jacobian(q)
assert L.rank()==24 and L[:,8:24].rank()==16
assert L[:,16:].rank()==16
print('both projections injective')
def lift(U,V,r,phi,a,b):
    K=U.inv()*r*phi*U.inv()
    mu=com(K,V)[0,1]/com(U,V)[0,1]
    assert mu and com(K,V)==mu*com(U,V)
    P=(a-b*(B.trace()-B.det()/beta))*I+b*B
    J=-b*z*B.det()/beta*I+a*e*psi
    assert (s*J-psi*P).expand().is_zero_matrix
    assert (J*w-P*e).expand().is_zero_matrix
    return K,[P*x for x in r],[-x*K.adjugate()/mu for x in P*e],[J*x for x in phi]
a,b,c,d=symbols('a b c d')
K,X,Y,Z=lift(C,D,r,phi,a,b)
H,U,T,V=lift(D,C,p,rho,c,d)
print('commutator',list(com(K,H)))
X=[m+n.T for m,n in zip(X,U)]
Z=[m+n.T for m,n in zip(Z,V)]
assert mat(X,Y,Z,T).expand().is_zero_matrix
Q=Matrix([com(X[x],Z[z0])[y,t]+com(Y[y],T[t])[x,z0]
          for x,z0,y,t in product(range(2),repeat=4)]).expand()
Q=Q.reshape(4,4)
R=Matrix.hstack(*[U.reshape(4,1) for U in (r*phi,p*rho,r*rho,p*phi)])
Q=(R.inv()*Q).expand()
assert Q[:2,:]==Matrix.vstack(*[v*com(B,e*psi).reshape(1,4) for v in (a*b,c*d)])
for u,v in product(((1,0),(0,1)),repeat=2):
    assert not Q.subs(dict(zip((a,b,c,d),u+v))).is_zero_matrix
print('two quadratics and all four mixed evaluations OK')
```

```text
both projections injective
commutator [0, 5/36, -5/36, 0]
two quadratics and all four mixed evaluations OK
```
