# 二平面の中山スペクトルの検算

[部分転置](../../sections/graded_split_equation.tex)、[直交共役](../../sections/graded_split_mobius.tex)、[異符号](../../sections/graded_split_signs.tex)に対応する。
標数零、記号式は有理数体に虚数単位と二、三の平方根を加えた体上の有理関数計算。逆行列を使うのは行列式が単元の部分である。二符号の式には交互語の可逆性を仮定する。重複した固有値、固定点での鎖型とその特殊化、成分の基底付き次元は本文で別に証明する。

最後の検査では固有直線の順を固定し、行列式一の符号付き置換の全候補に対して、行列式一の対角符号と全体符号の軌道、さらに二平面の交換に対応する行列式負一の共役による逆行列の像を除いていく。二つの2巡回、2巡回と二固定点、4巡回の順。3巡回と固定点では固定点反転で向きを変えられ、二つの固定値を平面交換で同一視する。

```sh
python3 - <<'PY'
from sympy import (symbols,Matrix,diag,eye,I,kronecker_product as kp,
                   cancel,sqrt,zeros,simplify,expand)
from itertools import product
from math import prod
a,b,c,d,m,n,j,k=symbols('a b c d m n j k')
J=Matrix([[0,1],[-1,0]])
E=kp(J,J)
Z=diag(1,-1)
U=Matrix([[a,b],[c,d]])
V=Matrix([[m,n],[j,k]])
def eq(X,Y):
    assert (X-Y).applyfunc(cancel)==zeros(X.rows,X.cols)
def pt(H):
    return Matrix(4,4,lambda x,y:H[2*(x//2)+y%2,2*(y//2)+x%2])
def rhs(A,B,P,K):
    return -kp(A,B.T)*P.inv()*kp(A.T*K.inv().T,B)
for s in [1,-1]:
    M=Matrix(4,4,symbols('z:16'))
    P=M+s*M.T
    T=P*E
    eq(E*T.T*E,s*T)
    if s==1:
        eq(-pt(P)*E,T.trace()*eye(4)/2-T)
    else:
        D=Matrix([[a,b],[c,-a]])
        F=Matrix([[m,n],[j,-m]])
        T=kp(D,eye(2))+kp(eye(2),F)
        eq(-pt(T*E)*E*T,(D*D-F*F)[0,0]*eye(4))
G=kp(U*J,V.T*J)
eq(E*G.T*E*G,U.det()*V.det()*eye(4))
print('adjoints and partial transpose')
Y=diag(m,n)
def reordered(P,B):
    order=[0,3,1,2]
    inv=[order.index(i) for i in range(4)]
    H=P.extract(inv,inv)
    return pt(H).extract(order,order),rhs(Y,B,H,Z).extract(order,order)
L,R=reordered(diag(Matrix([[a,b],[b,c]]),d*J),diag(j,k))
eq(L,diag(Matrix([[a,d],[-d,c]]),Matrix([[0,b],[b,0]])))
eq(R.subs({m:1,n:1,j:1,k:1}),
   diag(Matrix([[-c,-b],[b,a]])/(a*c-b*b),Matrix([[0,-1],[-1,0]])/d))
O=zeros(2)
def cross(U):return Matrix.vstack(O.row_join(U),(-I*U.T).row_join(O))
L,R=reordered(cross(U),Matrix([[0,j],[k,0]]))
for H in [L,R]:eq(H[2:,:2],I*Z*H[:2,2:].T*Z)
eq(L[:2,2:],Matrix([[-I*a,b],[c,-I*d]]))
eq(R[:2,2:]*U.det(),Matrix([[-d*j*k*m*m,-b*k*k*m*n],[c*j*j*m*n,a*j*k*n*n]]))
for sign in [1,-1]:
    for sol in [{k:sign*I*j,a:0,d:0,c:-j*j*m*n/b},
                {k:sign*j,a:(1-sign*I)*j*m/sqrt(2),d:-(1+sign*I)*j*n/sqrt(2),c:0}]:
        eq(L.subs(sol),R.subs(sol))
print('two opposite pairs')
x=symbols('x')
for length,t,extra,numerator,denominator in [
    (3,1,(1+sqrt(-3))/2,x**3+((1+sqrt(-3))/2-2)*x*x-(1+(1+sqrt(-3))/2)*x+1,x*(x-1)),
    (4,sqrt(2),0,(x*x-1)*((x-sqrt(2))**2-1),x*(x-sqrt(2))*(x-sqrt(2)/2))]:
    u=x
    total=extra-2*t
    for _ in range(length):
        total+=u
        u=cancel(1/(t-u),extension=True)
    assert simplify(u-x)==simplify(total-numerator/denominator)==0
print('periodic traces')
def parity(p):
    return (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
def perm(p,u):
    return Matrix(4,4,lambda i,j:u[j]*int(i==p[j]))
def key(M):
    return tuple(map(int,M))
def checkcount(p,r):
    candidates=[perm(p,u) for u in product([1,-1],repeat=4) if parity(p)==prod(u)]
    pool={key(G) for G in candidates}
    # r satisfies r*p*r^-1=p^-1 and reverses x by c-x.
    for G in candidates:
        if key(G) not in pool:continue
        for signs in product([1,-1],repeat=4):
            for w in [1,-1]:
                if prod(signs)==1:
                    H=diag(*signs)
                    pool.discard(key(w*H*G*H.T))
                if prod(signs)*parity(r)==-1:
                    H=perm(r,signs)
                    pool.discard(key(w*H*G.T*H.T))
        yield 1
counts=[sum(checkcount(p,r)) for p,r in [
 ((1,0,3,2),(2,3,0,1)),((1,0,2,3),(1,0,3,2)),
 ((1,2,3,0),(3,2,1,0))]]
assert counts==[2,2,1]
print('signed two-cycles and four-cycle:',counts)
PY
```

```text
adjoints and partial transpose
two opposite pairs
periodic traces
signed two-cycles and four-cycle: [2, 2, 1]
```
