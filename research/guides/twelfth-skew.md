# 位数十二の二重固有値

[二重固有値が四乗根](../../sections/graded_twelfth_skew.tex)と[残る鉛筆](../../sections/graded_twelfth_pencil.tex)を参照。位数八の最後の型は[二平面](../../sections/graded_eighth_double_planes.tex)で既存の有限安定群の分類と照合する。

## 指数 9915

有理数に i を加えた体で l=i を固定し、最後の巡回検査では m の最小多項式を用いる。実際 l は原始四乗根、m は原始十二乗根で m³=−l なので、m=l を外した二次式 m²+lm−1 を使える。もう一方の l は共役である。まずグラフの式、交代切断とパラメーターの四つの極限を検査する。開集合では式の分母は全て非零とする。最後に四次の全巡回係数を直接構成し二つの切断をそれぞれ可逆小行列から復元する。P=1 は開集合での対角変換で許される。t=0、z=0 の分類と一般点のAS証明は本文による。

```sh
python3 - <<'PY'
from sympy import Matrix, symbols, I, cancel, factor
from itertools import product
from math import gcd
x=(9,9,1,5)
words=[w for w in product(range(4),repeat=4) if sum(x[i] for i in w)%12==0 and min(w[j:]+w[:j] for j in range(4))==w and (w[:2]!=w[2:] or (x[w[0]]+x[w[1]])%12==0)]
print('words',len(words),*(''.join(map(str,w)) for w in words))
print('spectra',sorted(set(tuple(sorted(i*k%12 for i in x)) for k in range(12) if gcd(k,12)==1)))
l=I
m,h,z,t=symbols('m h z t',nonzero=True)
n=-1/m
d=1/m
A=Matrix([[0,1],[l,0]])
C=Matrix([[z,d],[l*h,0]])
H=C.T*A.inv().T
G=l*A*C.inv().T
B=m*H*C
p=Matrix([z,d-h])
q=Matrix([z,h+d])
def eq(a,b):
    assert (a-b).applyfunc(cancel).is_zero_matrix
eq(H,Matrix([[h,z],[0,d]]))
eq(G,Matrix([[1/h,-z/(d*h)],[0,-1/d]]))
eq(B,Matrix([[(1+l)*m*h*z,m*h*d],[l*m*h*d,0]]))
eq(H*p,d*p)
eq(G*q,-q/d)
eq(q.T*C.inv()*p,Matrix([[z*((l+1)*h+(l-1)*d)/(d*l)]]))
print('graph identities and scalar coupling')
a,b,g=symbols('a b g')
T=Matrix([[0,a,l*a,b],[-a,0,l*b,g],[-l*a,-l*b,0,-l*g],[-b,-g,l*g,0]])
assert (T.det()-((b*b-2*a*g)*l)**2).expand()==0
r=symbols('r')
S=Matrix([[1,0],[r,1]])
from sympy import kronecker_product
D=kronecker_product(S,S)
eq(D*T.subs({b:0,g:0})*D.T,T.subs({b:(1+l)*a*r,g:l*a*r*r}))
print('binary fourth power cut and shear')
K=d-h+(d+h)/l
r=-(1+l)*h*z/t
Q=-m**2*(1+l)*h/(t*K)
eq((q*Q).T*A.inv().T*p,Matrix([[m*m*r]]))
p0,p1,w=symbols('p0 p1 w',nonzero=True)
from sympy import limit
for j in [1,-1]:
    for power in [0,1]:
        tau=symbols('tau',nonzero=True)
        S={h:j*(d-w*p1),z:w*p0,t:tau*w**power}
        scale=Q.subs(S)*w
        e,f=(p,q) if j==1 else (q,p)
        eq(e.subs(S)/w,Matrix([p0,p1]))
        E=(f.subs(S)*scale).applyfunc(lambda a:cancel(limit(a,w,0)))
        assert E[0]==0 and ((E[1]==0)==(power==0))
        if power:assert tau not in cancel(tau*E[1]).free_symbols
print('coupling and four limits')
from sympy import zeros
W={}
from sympy import rem
def test(a):
    num,den=cancel(a).as_numer_denom()
    assert rem(num,m**2+l*m-1,m)==0 and rem(den,m**2+l*m-1,m)!=0
def put(w,a):
    for i in range(4):
        if w in W:test(W[w]-a)
        W[w]=a
        a*=[l,l,m,n][w[0]]
        w=w[1:]+w[:1]
    test(W[w]-a)
put((0,0,0,1),t)
put((2,2,3,3),r)
for i in range(2):
    put((i,2,2,2),p[i])
    put((i,3,3,3),Q*q[i])
    for j in range(2):
        put((i,j,2,3),A[i,j])
        put((i,j,3,2),B[i,j])
        put((i,2,j,3),C[i,j])
def cut(a,b):
    return Matrix([[W.get((i//4,i%4,j//4,j%4),0) for j in b] for i in a])
I0=[0,1,4,5,11,14]
D=cut(I0,I0)
L=cut([2,6,8,9,15],[3,7,12,13,10])
for M,rows,cols in [(D,[0,1],[0,1]),(L,[0,1],[2,3])]:
    N=M.extract(rows,cols)
    assert N.det()!=0
    for term in M-M[:,cols]*N.inv()*M[rows,:]:test(term)
print('two rank-two cuts, cyclic construction')
PY
```

```text
words 20 0001 0011 0023 0032 0111 0123 0132 0203 0213 0222 0231 0312 0321 0333 1123 1132 1213 1222 1333 2233
spectra [(1, 5, 9, 9), (3, 3, 7, 11)]
graph identities and scalar coupling
binary fourth power cut and shear
coupling and four limits
two rank-two cuts, cyclic construction
```

## 指数 1159

有理数上、l の円分多項式と r⁹=l⁻³ に行列式の分子を加える。l と r は単元である。得られた基底で三つの巡回倍率の一致と縮約の階数一を確認する。行列式非零側で支持を落とす議論と鉛筆の分岐は本文にある。

```sh
python3 - <<'PY'
from sympy import symbols, cancel, groebner, Matrix, eye
from itertools import product
l,r=symbols('l r')
m=-1/l
k=1/l/r**4
a=-m*k/r-l**4*r**2
b=m*k*r
c=l**2*r-m
d=l**2/r**2-m
f=cancel(a*d-b*c).as_numer_denom()[0]
G=groebner([l**4-l**2+1,r**9+l**3,f],r,l,domain='QQ')
assert G.reduce(r**3-l**3)[1]==0
print('determinant',list(G))
for i in [1,5,9]:
 assert cancel((f.subs(r,l**i))).as_poly(l).rem((l**4-l**2+1).as_poly(l)).is_zero
rho=l/r
def check(y):
    assert G.reduce(cancel(y).as_numer_denom()[0])[1]==0
check(rho**3-1)
for u,v,w in [(r*r,l*r,l*l),(l,-k,r),(l**4/r**2,l*l,r*r)]:
    check(rho*u-v)
    check(rho*v-w)
    check(rho*w-u)
W=Matrix([[rho*rho,1,rho],[rho,rho*rho,1],[1,rho,rho*rho]])
for i in range(3):
    for j in range(3): check(W[i,j]*W[0,0]-W[i,0]*W[0,j])
print('three cyclic triples give a pure relation')
PY
```

```text
determinant [-l**3 + r**3, l**4 - l**2 + 1]
three cyclic triples give a pure relation
```
