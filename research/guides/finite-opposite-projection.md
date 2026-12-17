# 反対二位置の射影核と例外の底

[主原稿](../../sections/finite_opposite_projection.tex)。[射影核](../../sections/finite_opposite_nonscalar.tex)の二つの交換子は跡直交で従属する。順序の選択は核次元の上界に用いる。可逆交換子の定理では元の順に戻って、射影像の次元を用いずに二組の解を構成する。例外では $D$ または $C$ の固有直線を使うか、$J^tM$ の非消滅で二直線を結ぶ。

[和の表示](../../sections/finite_two_mark_four_lines.tex)には第三印の相異を直接仮定し、[四位置の階数](../../sections/finite_two_mark_overlap.tex)では (3)–(5) の全入力を扱う。三割線を強制する議論はこれらの局所評価に不要である。

Python 3 と SymPy による有理数上の検算。二積と三段目を満たす標本を使い、二つの射影核、四段目の二係数と四通りの混合項、二差の分解を調べる。標本の AS 性や実現性は主張しない。

```python
from sympy import Matrix,eye,symbols,diag
from itertools import product
I=eye(2)
e,w=I[:,0],I[:,1]
eps,sig=1,-5
psi,theta=Matrix([[1,sig]]),Matrix([[eps,2]])
A=I+e*psi
B=I+w*theta
C=diag(2,3)
D=Matrix([[1,1],[1,2]])
r,p=Matrix([2,2]),Matrix([2,3])
rho,phi=Matrix([[2,3]])/2,Matrix([[1,1]])/sig
g,h,i,f=r*theta,w*p.T,e*rho,phi.T*psi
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
assert L[:,0:24].rank()==22 and L[:,list(range(8))+list(range(16,32))].rank()==22
print('kernel dimensions',32-L.rank(),2,2)
def lifted(U,V,u,v,E,W,a,b,al,be):
    K=U.inv()*u*v*U.inv()
    mu=com(K,V)[0,1]/com(U,V)[0,1]
    assert mu and com(K,V)==mu*com(U,V)
    P=a*I+b*W/al
    J=b*I+a*E/be
    y=-K.adjugate()/mu
    return K,[P*x for x in u],[x*y/be for x in P*E[:,0]],[J*x for x in v]
a,b,c,d=symbols('a b c d')
K,X,Y,Z=lifted(C,D,r,phi,e*psi,w*theta,a,b,sig,eps)
H,U,T,V=lifted(D,C,p,rho,psi.T*e.T,theta.T*w.T,c,d,eps,sig)
print('commutator',list(com(K,H)))
X=[m+n.T for m,n in zip(X,U)]
Z=[m+n.T for m,n in zip(Z,V)]
assert mat(X,Y,Z,T).expand().is_zero_matrix
Q=Matrix([com(X[x],Z[z0])[y,t]+com(Y[y],T[t])[x,z0]
          for x,z0,y,t in product(range(2),repeat=4)]).expand()
Q=Q.reshape(4,4)
R=Matrix.hstack(*[U.reshape(4,1) for U in (r*phi,p*rho,r*rho,p*phi)])
Q=(R.inv()*Q).expand()
assert Q[:2,:]==Matrix.vstack(*[(v*com(B,A)/(eps*sig)).reshape(1,4) for v in (a*b,c*d)])
for u,v in product(((1,0),(0,1)),repeat=2):
    assert not Q.subs(dict(zip((a,b,c,d),u+v))).is_zero_matrix
print('two quadratics and all four mixed evaluations OK')
F=com(C,D)
for M in [K,H]:
    assert (M*F).trace()==0
assert Matrix.hstack(r,p).inv()*F==Matrix.vstack(-eps*rho,sig*phi)
print('trace and splitting OK')
```

```text
kernel dimensions 8 2 2
commutator [0, -1/36, 1/36, 0]
two quadratics and all four mixed evaluations OK
trace and splitting OK
```
