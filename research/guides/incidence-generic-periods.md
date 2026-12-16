# 六十四閉集合と三座標

[主原稿](../../sections/incidence_generic_periods.tex)で、CW は負・Walsh交叉。
三座標はそのうち zD(z²−1)≠0 の負交換表示を持つ部分に使う。
一移動は末尾二座標を交換する。二次方程式と平方根による復元は代数閉体で行う。
通常表示の列挙は[二平面](../../sections/negative_shift_planes.tex)の各一移動を用いる。
有限群商は z=−1 までを含む。交叉の z=0 は射影表示で扱う。
六十四閉集合の一般周期表は負交換表示の外も含む。

以下の Python を一時ファイル qc21.py に保存し、リポジトリのルートから
PYTHONPATH=computations python3 -P /tmp/qc21.py で実行する。
交叉表の380包含、一般周期の整除関係、重みの線型包は整数と有理数で検査する。
二次曲面と各変換は有理関数体での恒等式。八直線の検算は各直線の一つの斉次座標を
1とした稠密開を用い、斉次性で全直線に戻す。対角上の特殊値の検算では p=1 とする。
p=r=0、重根、座標の零、例外線の逆包含は主原稿の証明で処理する。

~~~python
from itertools import product
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
import sympy as s
from verify_higher_incidence import incidence, components
with redirect_stdout(StringIO()):
    table,tags,dim,closed,faces=incidence()
generic={k:components[k][2] if k in components else 2 if k in ('BW','CW') else 1 for k in tags}
assert all(generic[k]%generic[j]==0 for k in tags for j in closed[k])
assert Counter(generic.values())=={1:57,2:6,4:1}
assert sum(1 for k in tags for j in closed[k] if k!=j)==380
assert sum(1 for k in tags for i in (1,2,4) if generic[k]%i==0)==72
print('closures',len(tags),'periods',sorted(Counter(generic.values()).items()))
words=[w for w in product(range(4),repeat=4)
       if sum(x//2 for x in w)==2 and sum(x%2 for x in w)%2==0]
A=s.Matrix([[int(x==i)-int(x==3) for x in w for i in range(3)] for w in words])
assert A.shape==(48,12) and A.rank()==11 and s.ones(1,48)*A==s.zeros(1,12)
print('balanced words',A.rows,'rank',A.rank())
z,p,q,r,t=s.symbols('z p q r t')
a,b,c,d=(p+q)/2,(r+t)/(2*z),(r-t)/2,(p-q)/2
H=(a+d)*(z*b+c)+(z+1)*(a*d+b*c)
for u in (1,z):
    assert s.cancel(4*z*H.subs(r,-u*p)-u*(z-1)**2*p**2+(z+1)*(z*q**2+t**2))==0
assert s.cancel(H.subs({z:1/z,t:-t/z,r:r/z}, simultaneous=True)-H/z)==0
assert s.cancel((4*(a*d-b*c)).subs({p:0,r:0}).expand().subs(t**2,-z*q**2)+2*q**2)==0
print('both plane sections, exchange and determinant: PASS')
def coordinates(z,p,q,r,t):
    X,Y=r+p,r+z*p
    V,T=z*p*p-r*r,z*q*q-t*t
    return (X*Y,V,T,4*z*p*r+(z+1)*(z*(p*p-q*q)+r*r-t*t))
base=coordinates(z,p,q,r,t)
L,V,T,F=base
assert s.expand(F-((r+z*p)**2+z*(r+p)**2-(z+1)*(z*q*q+t*t)))==0
for subs,mults in [
    ((1/z,p,q,r/z,-t/z),[z**-2]*3+[z**-3]),
    ((z,r,-t,z*p,z*q),[z,-z,-z,z]),
    ((z,2*z*p+(z+1)*r,-(z-1)*t,-z*(z+1)*p-2*z*r,-z*(z-1)*q),
     [-z*(z-1)**2]*3+[z*(z-1)**2])]:
    assert all(s.cancel(y-m*x)==0 for x,y,m in zip(base,coordinates(*subs),mults))
h=s.symbols('h')
for i,(a,b,c,d) in enumerate([(1,1,1,h),(z,1,z*z,h),(h,1,1,1),(h,1,z*z,z),
                             (1,1,h,z),(z,1,h,1),(1,h,z,z),(z,h,z,1)]):
    A,B,C,G=coordinates(z,a+d,a-d,-z*b-c,-z*b+c)
    assert s.expand(G)==0
    assert s.cancel(4*(B+(-1 if i<4 else 1)*A)-(z+1/z+2)*(B-C))==0
for q2,t2,v in [(0,(z-1)**2/(z+1),(z+1)/(2*z)),
                ((z-1)**2/(z*(z+1)),0,(z+1)/2)]:
    assert s.cancel(z-1-v*(z-1-z*q2+t2))==0
    assert s.cancel(16*(v-(z+1/z+2)/4)**2-(z+1/z)**2+4)==0
print('U, J, fourth generator, eight lines, two special values: PASS')
N=V-T
w0=(z*(r+p)**2+(r+z*p)**2)/N
b0=(z*q*q+t*t)/N
assert s.cancel(w0*w0-(z-1)**2*(V/N)**2-4*z*(L/N)**2)==0
assert s.cancel(w0-(z+1)*b0-F/N)==0
v,s0,c0=s.symbols('v s0 c0')
for sign in (-1,1):
    u=sign*(v-(s0+2)/4)
    assert s.expand((s0-2)*v**2+4*u**2-(s0+2)*(v**2-2*v+(s0+2)/4))==0
assert s.expand(1-((v-1)**2-c0)-(c0-v**2+2*v))==0
A,B=s.symbols('A B')
P=B-A-1
Q2=P**2+4*P+4*A
assert s.expand((P**2-Q2)/4-A)==1-A-B
assert s.expand(Q2-(P+2*A)**2-4*(1-A)*(P+A))==0
assert s.expand(Q2-P**2)==4*B-4
assert s.expand(-P-2+(A+P+1)+1)==A
print('quotient and both ends: PASS')
~~~

~~~text
closures 64 periods [(1, 57), (2, 6), (4, 1)]
balanced words 48 rank 11
both plane sections, exchange and determinant: PASS
U, J, fourth generator, eight lines, two special values: PASS
quotient and both ends: PASS
~~~
