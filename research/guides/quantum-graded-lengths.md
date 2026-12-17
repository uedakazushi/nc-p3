# 通常量子像の正規化前の全長さ

[主原稿](../../sections/quantum_graded_lengths.tex)。[導手](quantum-graded-conductor.md)の上で、四位置側の極大イデアルを元の環で使う。四式に e を掛けた四式も含める。さらにスペクトルの式は導手に入らないため、像からの引き戻しには Koszul の一次だけでなく零次の差引きが必要である。

Python 3 と SymPy で有理数上の剰余と行列階数を検算する。L 上で三式は可逆変換により最初の一式に帰着するので、一次のサイクルは後二欄が任意で決まり、境界はその t の r 乗倍である。r は高々2なので、これらを八次未満に制限しても商の長さを保つ。切断後に新たに生じるサイクルは加えない。出力は二つの群位数、正規化上の局所長、一次の加算、零次の減算、平方零の寄与、局所長、総長の順である。

```python
from sympy import symbols,groebner,prod,expand,Matrix
from itertools import combinations
u=symbols("u:3")
a,b,c=u
e,f,g=sum(t*t for t in u),sum(i*i*j*j for i,j in combinations(u,2)),prod(u)**2
J=prod(u)*prod(i*i-j*j for i,j in combinations(u,2))
G=groebner([e**2,f,g],*u,order='grevlex')
def red(v):return G.reduce(expand(v))[1]
assert red(e*J)!=0
z=(a+b+c,a-b-c,-a+b-c,-a-b+c)
w=[t**2-e for t in z]
assert all(red(v*J)==0 for v in w)
assert all(red((3*t*t-e)*J)==0 for t in u)
C=(1,1,1,-3)
v=[t.subs(dict(zip(u,(1,1,-1)))) for t in w]
assert v==[-2,-2,-2,6]
assert sum(v)==0
assert [sum(y*x**i for x,y in zip(C,v)) for i in (1,2)]==[-24,48]
for E,B in [(6,6),(24,6),(24,24)]:
 r=1+(E==24)
 delta=int(B==24)
 h=91*E//B
 # Compute ranks directly on L/(t^8).
 from sympy import zeros,Matrix
 T=zeros(8)
 for i in range(7):T[i+1,i]=1
 P,Q,R=([T,zeros(8),zeros(8)] if r==1 else [T**i for i in (2,3,4)])
 z0=zeros(8)
 d1=Matrix.hstack(P,Q,R)
 d2=Matrix.vstack(Matrix.hstack(-Q,-R,z0),Matrix.hstack(P,z0,-R),Matrix.hstack(z0,P,Q))
 assert d1*d2==zeros(8,24)
 # Kernel over the power series ring has two free summands.
 # Its image mod t^8 consists of solutions with exact first
 # coordinate determined by the other two.
 V=Matrix.vstack(Matrix.hstack(-T,-T**2) if r==2 else zeros(8,16),Matrix.eye(16))
 assert d1*V==zeros(8,16) and V.row_join(d2).rank()==16
 add=16-d2.rank()
 sub=8-d1.rank()
 assert add==2*r and sub==r
 corr=add-sub+3*delta
 print(E,B,h,add,sub,3*delta,h+corr,16*91+corr)
```

```text
6 6 91 2 1 0 92 1457
24 6 364 4 2 0 366 1458
24 24 91 4 2 3 96 1461
```
