# 二印の両極と種数五曲線

[主原稿](../../sections/two_mark_joint_poles.tex)。[両極での接触](../../sections/finite_two_mark_pencil_contact.tex)で使う行列式の延長を分離した。一般の両旗での曲線の結論を、特殊な旗での次元評価の代用にはしない。

次のコードを /tmp/joint.py に保存しリポジトリ直下で PYTHONPATH=computations python3 -P /tmp/joint.py として実行する。NumPy、SymPy、python-flint を使う。入力と開条件の持ち上げは本文に示す。共役二組と跡を先頭二十行に置く。列は O,Y,Z,T,Q,P の順。左上の補正係数と十六個の独立行を含めすべて標数101で確認し、判別式は整数係数の多項式から還元する。行列積は64ビット整数を使い、絡み合いの線型結合を還元後、最大でも絶対値300以下の二行二列行列六個の積で収まる。補間の積は各段で還元する。四乗の巡回積は指数が両側とも16以下なので折り返さない。

```python
from verify_two_mark_fixed_products import I,p,w,commutator_pair,intertwiner
import numpy as np

w.p = p
E = np.diag([3,5])
W = np.array([[2,1],[47,31]])
Y = np.array([[5,1],[125,28]])
assert p==101 and all(w.inv(G)[0,0]!=1 for G in [w.inv(E)@Y%p,w.inv(E)@W%p])
A,B = commutator_pair(w.inv(E)@Y % p)
C,D = commutator_pair(w.inv(E)@W % p)
R = intertwiner(W,Y.T,np.array([[13,35],[62,91]]))
def det(M):return int(w.mat(M).det())

def joint(u,r,C,D):
    i = -w.inv(I-E)@u@A % p
    h = w.inv(B)@r.T % p
    J = w.inv(W)@E % p
    N = w.inv(B@A)@r.T % p
    O,Y,Z,T,Q,P = np.eye(48,dtype=int).reshape(48,6,2,2,2).transpose(1,0,2,3,4)
    X = h@O@i % p
    L = [Q@D-D@Y,P@C-C@T,(Q-Y).trace(axis1=2,axis2=3),(P-T).trace(axis1=2,axis2=3)]
    P1 = np.einsum('lijm,ik->lkjm',P,N)
    Q1 = np.einsum('lijm,ki->lkjm',Q,u)
    L.append((u@(A@Z-Z@A)@N).transpose(0,2,1,3)+((I-E)@P1).transpose(0,2,3,1)
             -((I-W)@Q1@J).transpose(0,1,3,2))
    L.append((P-T@J).transpose(0,2,3,1)+(u@A@Z).transpose(0,2,1,3)+J.T@(I-W).T@O@i)
    L.append((X@B-B@X)-(Y@u@A@B).transpose(0,2,1,3)+(T@r).transpose(0,2,3,1))
    L.append((Y-Q@J).transpose(0,2,1,3)+h@O-(Z@h).transpose(0,3,2,1))
    return np.hstack([l.reshape(48,-1) for l in L]).T % p

U = [I,E-3*I,E-5*I]
S = [R]+[(W-j*I)@R%p for j in range(p) if det(W-j*I)%p==0]
assert len(S)==3 and all(det(z) for z in (A,B,C,D,R))
def piv(M):
    Z,r = w.mat(M).rref()
    return [next(j for j in range(Z.ncols()) if Z[i,j]) for i in range(r)]
from sympy import symbols, Poly, discriminant
x,y = symbols("x y")
def minor(u,r):
    M=joint(u,r,C,D)
    return det(M[ix])
ix=piv(joint(I,R,C,D)[:20].T)+list(range(20,52))
assert len(ix)==48
V=w.inv(np.array([[pow(i,j,p) for j in range(17)] for i in range(17)]))
F=np.array([[minor(I+i*E,(I+j*W)@R%p) for j in range(17)] for i in range(17)])
F=V@F%p@V.T%p*pow(int(F[0,0]),-1,p)%p
def power(H):
    P=np.zeros((17,17),dtype=int)
    P[0,0]=1
    for k in range(4):
        P=sum(np.roll(P,(i,j),(0,1))*H[i,j] for i,j in np.ndindex(5,5))%p
    return P
H=np.zeros((5,5),dtype=int)
H[0,0]=1
for i,j in list(np.ndindex(5,5))[1:]:
    H[i,j]=(F[i,j]-power(H)[i,j])*76%p
assert np.array_equal(power(H),F)
print(H)
T=sum(int(H[i,j])*x**i*y**j for i,j in np.ndindex(5,5))
for X,Y,e,f in [(x,y,3,5),(y,x,4,29)]:
    D0=Poly(discriminant(T,Y),X,modulus=p)
    D1=Poly(((1+e*X)*(1+f*X))**4,X,modulus=p)
    Z=D0.exquo(D1)
    print(Z.degree(),Z.gcd(D1).degree(),Z.gcd(Z.diff()).degree())
    assert Z.degree()==16 and Z.gcd(D1).degree()==Z.gcd(Z.diff()).degree()==0
ranks = [w.mat(joint(u,r,C,D)).rank() for u in U[1:] for r in S[1:]]
assert ranks==[44]*4
print(ranks)
```

```text
[[ 1 22 47 39 44]
 [ 5 79 52 35 43]
 [12 44 54 16  3]
 [63 20 88 20 21]
 [90 75 45 16 32]]
16 0 0
16 0 0
[44, 44, 44, 44]
```
