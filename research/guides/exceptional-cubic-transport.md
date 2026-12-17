# 例外成分の明示三次同型

[主原稿](../../sections/exceptional_cubic_transport.tex)。[例外軌道と旗](../../sections/exceptional_boundary.tex)および[被約零ファイバー](../../sections/polynomial_null_poisson.tex)の対応を使う。線型群の第一基本定理は同じ本数の上下添字を持つ不変式が置換縮約で張られるという形だけ使う。

Python 3、SymPy、NumPy を使用する。行は 01,02,03,12,13,23 の順、列は順序付き二文字の辞書順。二重添字を両順序で足す。整列は各段で添字和または転倒数を下げるので停止する。四文字から相異なる三つを選んだ降順語の二通りの整列差をすべて有理係数で求める。パラメーターは記号のまま保つ。続く二つの階数は補正前後の三次関係の階数。四次式は発散零射影後の一次変化である。

縮約だけは 2B と 84Q を整数配列で扱う。各項は絶対値 2105 以下の整数三つと最大一個の恒等行列の積で、自由添字を固定すると高々 4 の五乗個を足す。交代化と対称化、三方向の微分を含めても 12 × 4⁵ × 2105³ < 2⁶³ なのでオーバーフローはない。全ての連立方程式と行列式は有理数上で計算する。数値近似は行わない。

```python
from sympy import *
from itertools import combinations,product
D=diag(-5,-1,3,7)
N=Matrix(4,4,lambda i,j:int(i==j+1))
pairs=list(combinations(range(4),2))
def mk(X,Y):
 return Matrix(6,16,lambda l,q: X[pairs[l][0],q//4]*Y[pairs[l][1],q%4]-X[pairs[l][1],q//4]*Y[pairs[l][0],q%4])
def sym(M):
 return Matrix(6,16,lambda i,q:(M[i,q]+M[i,q//4+4*(q%4)])/2)
R=mk(eye(4),eye(4))
def rank3(M):
 A=R-M
 return Matrix.vstack(kronecker_product(eye(4),A),kronecker_product(A,eye(4))).to_DM().rank()
B=sym(mk(D,N))
s=[]
C=zeros(6,16)
for l,(i,j) in enumerate(pairs):
 for a in range(4):
  for b in range(a+1):
   if i+j-a-b in [3,5]:
    s.append(Symbol(f'b{i}{j}{b}{a}'))
    C[l,4*a+b]=C[l,4*b+a]=s[-1]
NN=kronecker_product(N,eye(4))+kronecker_product(eye(4),N)
M=(R*NN*R.T)/2
nsol=solve(list(M*C-C*NN),s,dict=True)[0]
print(s,nsol)
C=C.subs(nsol)
from functools import lru_cache
@lru_cache(None)
def reduce3(t):
 for i in (0,1):
    if t[i]>t[i+1]:return step(t,i)
 return {t:1}
def step(t,i):
 u,v=t[i:i+2]
 row=pairs.index((v,u))
 A=B+C
 poly=dict(reduce3(t[:i]+(v,u)+t[i+2:]))
 for j,h in enumerate(A.row(row)):
    if h==0:continue
    for k,x in reduce3(t[:i]+divmod(j,4)+t[i+2:]).items():
        poly[k]=poly.get(k,0)-h*x
 return poly
for p in combinations(range(4),3):
 t=p[::-1]
 a,b=[step(t,i) for i in (0,1)]
 for k in sorted(set(a)|set(b)):
    v=factor(a.get(k,0)-b.get(k,0))
    if v:print(t,k,v)
a,c,d,e=s[1],s[5],s[4],s[3]
Q=C.subs({a:Rational(135,4)-2*c,d:Rational(265,12)-2*c,e:5*(7*c-165)/6})
C=Q.subs(c,Rational(165,7))
Z=kronecker_product(N*N,eye(4))+kronecker_product(eye(4),N*N)
L=lambda T:R*Z*R.T*T/2-T*Z
assert L(B+Q)==-4*Q.diff(c)
print(rank3(B),rank3(B+C))
def pfcoef(A,B):
    x=Matrix(symbols('x:4'))
    u=kronecker_product(x,x)
    return expand(sum((-1)**(i in (1,4))*(A*u)[i]*(B*u)[5-i] for i in range(6)))
proj=C-65*sym(mk(eye(4),N**3))/4
print(pfcoef(B,proj))
import numpy as np
def tensor(A):
    T=np.zeros((4,4,4,4),dtype=np.int64)
    for p,(i,j) in enumerate(pairs):
        assert all(v.is_Integer for v in A[p,:])
        T[i,j]=np.array(A[p,:].reshape(4,4),dtype=np.int64)
        T[j,i]=-T[i,j]
    return T
def contract(k,X,Y,Z):
    rules=['abce,ciaf,efbg,jh','aice,cjaf,efgh','abce,ciag,ejbh','aice,cdag,ejdh']
    args=[X,Y,Z]+([np.eye(4,dtype=np.int64)] if k==0 else [])
    V=np.einsum(rules[k]+'->ijgh',*args,optimize=False)
    U=V-V.swapaxes(0,1)
    return U+U.swapaxes(2,3)
X=tensor(2*B)
Y=tensor(84*C)
cols=[]
for k in range(4):
    A=contract(k,X,X,X)
    T=contract(k,X,X,Y)+contract(k,X,Y,X)+contract(k,Y,X,X)
    cols.append(Matrix([int(A[1,2,0,0]),int(A[2,3,0,2]),int(A[2,3,1,1]),int(T[2,3,0,0])]))
M=Matrix.hstack(*cols)
v=M.inv()*(8*Matrix([C[3,0],C[5,2],C[5,5],0]))
print(M, M.det(),v)
print([q*14951664 for q in v])
assert [q*14951664 for q in v]==[-2766996,-2498885,3028166,-475616]
assert rank3(B)==47 and rank3(B+C)==44
xx=Matrix(symbols("x:4"))
def divergence(T):
    p=T*kronecker_product(xx,xx)
    Z=zeros(4,1)
    for h,(i,j) in enumerate(pairs):
        Z[j]+=p[h].diff(xx[i])
        Z[i]-=p[h].diff(xx[j])
    return Z
assert divergence(C)==65*N**3*xx
assert divergence(proj)==zeros(4,1)
assert pfcoef(B,proj)==35*xx[0]**2*xx[1]**2-70*xx[0]**3*xx[2]
print("PASS")
```

```text
[b0300, b1200, b1301, b2300, b2311, b2302] {b0300: -b1200 + 2*b2302 + 2*b2311, b1301: b2302 + b2311}
(3, 1, 0) (0, 0, 0) 12*b1200 - 24*b2302 - 24*b2311 + 125
(3, 2, 0) (0, 0, 0) 17*(12*b1200 - 24*b2302 - 24*b2311 + 125)/2
(3, 2, 0) (0, 0, 1) 12*b1200 - 24*b2302 - 24*b2311 + 125
(3, 2, 1) (0, 0, 0) (4*b1200**2 - 4*b1200*b2311 + 449*b1200 + 40*b2300 + 92*b2302 - 333*b2311 - 3875)/2
(3, 2, 1) (0, 0, 1) 3*(68*b1200 - 56*b2302 - 96*b2311 - 175)/2
(3, 2, 1) (0, 0, 2) 3*(4*b1200 + 8*b2302 - 135)
(3, 2, 1) (0, 1, 1) -24*b2302 - 12*b2311 + 265
47 44
-70*x0**3*x2 + 35*x0**2*x1**2
Matrix([[0, -4200, -4348, -2248], [780, -1920, 104, 284], [0, 120, -1068, -1128], [0, -1151400, -913100, 235900]]) -2239161200640000 Matrix([[-76861/415324], [-2498885/14951664], [1514083/7475832], [-29726/934479]])
[-2766996, -2498885, 3028166, -475616]
PASS
```
