# 長さ二の印と四辺の判別式

[四縮約と二切断](../../sections/finite_curvilinear_contractions.tex) の三群を使う。
[定数項と判別式](../../sections/double_site_constants.tex) の各計算は repo 直下から行う。
Python 3、SymPy、python-flint、NumPy、Singular のある環境で実行する。

## 定数項

次の前半は交換子条件を課す前の恒等式を展開する。末尾のコマンドは
可逆辺を単位にした既存の切断で、単元主元、八行の行列式、射影切断長108を調べる。
四辺が階数一のときは方向の一致する位置数で分けた証明を使う。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
import sympy as s
from verify_double_site_odd_matrix import system
L=[s.Matrix(2,2,s.symbols('l%d_0:4'%i)) for i in range(4)]
def tr(i):
 a,b,c=s.symbols('t%d_0:3'%i)
 return s.Matrix([[a,b],[c,-a]])
T=list(map(tr,range(4)))
_,V,R,q,v=system(L,T,check_base=False)
h=[s.Matrix(v[2*i:2*i+2]) for i in range(4)]
def f(i,M):return h[i].dot(M*h[(i+1)%4])
W=sum(f(i,-T[i-1].T*L[i]+L[i]*T[i-2].T)*f(i-2,L[i-2]) for i in range(4))
assert (W-V.subs(dict.fromkeys(q,0))).expand()==0
print('PASS: derivative over Q')
u=[s.Matrix(s.symbols('u%d_0:2'%i)) for i in range(4)]
w=[s.Matrix(s.symbols('w%d_0:2'%i)) for i in range(4)]
sub={k:l for i in range(4) for k,l in zip(L[i],u[i]*w[(i+1)%4].T)}
U,N=[x[2]*x[0].T for x in (u,w)]
P,S=[x[1]*x[3].T for x in (u,w)]
A,B,C,D=T[0].T,T[1].T,T[2],T[3]
def g(E,O):return h[2].dot(E*h[0])*h[1].dot(O*h[3])
assert (R.xreplace(sub)-g(U,S)+g(N,P)).expand()==0
Z=-g(B*U+U*D,S)+g(D*N+N*B,P)-g(N,A*P+P*C)+g(U,C*S+S*A)
assert (W.xreplace(sub)-Z).expand()==0
print('PASS: four decomposable edges over Q')
PY
python3 computations/verify_double_site_constant_section.py
~~~

## 標数1009の横断性

有理数上の四変数二次式と平方根の選択は
[既存の構成](../../computations/verify_double_site_divisor.py) に従う。
四辺を別々に計算する。各辺で同じ乱数種に戻し、四つの整数でアフィンチャートを、
次の四つで冪を取る元を固定する。最後の四行追加は一つずつ独立に試す。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
import random
from itertools import product
from flint import nmod_mat
from verify_double_site_divisor import (
    K, PRIME, witness, recover, conormals, relations, point_algebra,
)

W = recover(*witness())
conormals(W)
p = PRIME
rs = relations(W)
one = nmod_mat([[int(i == j) for j in range(20)] for i in range(20)],p)
for i,rel in enumerate(rs):
    rng = random.Random(772)
    a,u = point_algebra(rel,[rng.randrange(1,30) for _ in K])
    M = one*0
    for j in K:
        M += a[j]*rng.randrange(p)
    basis = [one]
    for j in range(19):
        basis.append(M*basis[-1])
    assert nmod_mat([[int(z[t,u]) for t in range(20)] for z in basis],p).rank() == 20
    def trace(z):
        return sum(int(z[t,t]) for t in range(20)) % p
    assert nmod_mat([[trace(x*y) for x in basis] for y in basis],p).rank() == 19

def kernel(rel):
    R = nmod_mat([[int(x) for x in r] for r in rel],p)
    N,n = R.nullspace()
    assert n == 10
    return [[int(N[t,j]) for t in range(16)] for j in range(10)]

rows = []
for i in (0,1):
    for a,b in product(kernel(rs[i]),kernel(rs[i+2])):
        rows.append([a[4*t[i]+t[i+1]]*b[4*t[i+2]+t[i-1]] % p
                     for t in product(K,repeat=4)])
assert nmod_mat(rows,p).rank() == 180
for i in K:
    r = [int(t[i] == 1 and sum(t) == 1) for t in product(K,repeat=4)]
    assert nmod_mat(rows+[r],p).rank() == 181
print('PASS: four ranks 19, conormal 180 and four augmentations 181 over F1009')
PY
~~~

次数20の有限平坦性と印の局所長二を本文の通りに併用する。
階数180だけでは滑らかさは出ず、有限平坦族の余法線恒等式による局所次元下界も必要となる。
この計算では全次数の AS 性も成分名も判定しない。
