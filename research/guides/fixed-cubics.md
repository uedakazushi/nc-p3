# 固定接平面での二つの三次式

[定理と証明](../../sections/fixed_tangent_cubics.tex)。
平面三次への還元は平面への制限が三次元以下のときに使う。
残りは標数零で二つの切断の全係数を比較する。四辺有限のときは
二つの局所方程式がともに四次以上となる場合は空である。
共通八点に関する旧条件付き証明のうち、三次部の消滅を使わない枠変更は引き続き利用できる。

次のブロックは本文の式 (*) の左辺から右辺を引き、
同時零方向での全正規化と、それ以外の共通方向での符号を検算する。
添字は 0,1 で、本文の 1,2 に対応する。分母に現れる r,s は可逆行列の
非零成分の比であり、r=s と rs=−1 の重複も許す。
後半では単項式を全次数と x 次数で並べ、有理数上で関係の全単項式倍から最低次の主元を取る。
20次の商が零なので Nakayama によりそれ以上も零である。
窓で実現するかどうかをこの切断検査で判定していない。

```sh
python3 -P - <<'PY'
from itertools import product
from fractions import Fraction
from sympy import Matrix, symbols, expand, cancel
r,s,K,x,y,d=symbols('r s K x y d')
a=symbols('a:4')
b=symbols('b:4')
t=symbols('t:4')
v=Matrix([x,y])
def equations(A,k):
    def delta(i,j,h,l):
        return (A[0][i,j]*A[2][h,l]+k*A[1][i,j]*A[3][h,l]
                -k*A[1][j,h]*A[3][l,i]-A[2][j,h]*A[0][l,i])
    c={''.join(map(str,w)):expand(delta(*w)) for w in product(range(2),repeat=4)}
    F=(v.T*A[0]*v)[0]*A[2].T*v-k*(v.T*A[1]*v)[0]*A[3]*v
    return c,F
def check(q):
    assert cancel(q)==0,q
A=[Matrix([[a[i],1],[t[i],0]]) for i in range(4)]
c,_=equations(A,K)
for key,p in zip(['0011','0110','1001','1100','0101'],
                 [-K*t[3]-t[0], K*t[3]+t[2],K*t[1]+t[0],-K*t[1]-t[2],
                  1+K-t[0]*t[2]-K*t[1]*t[3]]):
    check(c[key]-p)
check(c['0101'].subs(dict(zip(t,(r,s,r,s)))).subs(K,-r/s)+(r-s)*(r*s+1)/s)
for u in [r,-1/r]:
    B=[M.subs(dict(zip(t,(r,u,r,u)))) for M in A]
    c,F=equations(B,-r/u)
    if u==r:
        p=(a[0]+(r-1)*a[1])/r
        q=(1-r)*a[0]+r*a[1]
        check(c['0100'].subs({a[2]:p,a[3]:q})+(a[0]-a[1])*(r-1)*(r*r+1)/r)
        G=F.subs({r:1,a[1]:-a[0],a[2]:a[0],a[3]:-a[0]})
        expected=Matrix([2*a[0]**2*x**3+4*x*y**2,4*x*x*y])
        h=(r+1)**2
    else:
        p=a[0]/r+(r+1)*a[1]
        q=((r-1)*a[0]-r*a[1])/r**2
        G=F.subs({a[2]:p,a[3]:q})
        L=(a[0]+r*a[1])*x
        expected=x*(L+2*r*y)*Matrix([(L+r*y)/r,x])
        h=2*r
    check(c['0001']+r*(a[2]-p))
    check(c['0010']-(1 if u==r else -r*r)*(a[3]-q))
    check(expand(F[0]).coeff(y,2)-h*x)
    check(expand(F[1]).coeff(y,1)-h*x*x)
    check(expand(F[1]).coeff(y,2))
    for e in G-expected:check(e)
C=[Matrix([[1,b[i]],[b[i-1],a[i]]]) for i in range(4)]
c,F=equations(C,1)
for i,key in enumerate(['1100','0110','0011','1001']):
    check(c[key]-(-1)**i*(C[i].det()+C[(i+1)%4].det()))
sub={a[i]:b[i]*b[i-1]+(-1)**i*d for i in range(4)}
check(c['0111'].subs(sub)-d*(b[0]-b[1]+b[2]-b[3]))
M=(b[0]+b[2])*y
for e in F.subs(sub).subs(b[3],b[0]-b[1]+b[2])-d*y*(2*x+M)*Matrix([y,x+M]):check(e)
print('PASS: both adjacent cuts and all common directions')
def hilbert(f,g):
    rows={}
    for gen in (f,g):
        for m in range(21):
            for i in range(m+1):
                w={(m+j+k,i+j):Fraction(1) for j,k in gen if m+j+k<=20}
                while w:
                    h=min(w)
                    if h not in rows:
                        rows[h]={j:z/w[h] for j,z in w.items()}
                        break
                    u=w[h]
                    for j,z in rows[h].items():
                        w[j]=w.get(j,0)-u*z
                        if not w[j]:del w[j]
    return [sum((m,j) not in rows for j in range(m+1)) for m in range(21)]
count=0
for m in range(4,15):
    H=hilbert([(2,1),(0,m)],[(1,2),(3,0)])
    assert H==[1,2,3,2]+[1]*(m-2)+[0]*(19-m) and sum(H)==m+6
    count+=1
for i in range(4,9):
    for j in range(i,18-i):
        H=hilbert([(2,1),(0,i)],[(1,2),(j,0)])
        assert H==[1,2,3,2]+[2]*(i-3)+[1]*(j+1-i)+[0]*(19-j) and sum(H)==i+j+3
        count+=1
assert count==41
print('PASS: 11 + 30 formal normal forms through degree 20')
PY
```

出力は以下の二行となる。

```text
PASS: both adjacent cuts and all common directions
PASS: 11 + 30 formal normal forms through degree 20
```
