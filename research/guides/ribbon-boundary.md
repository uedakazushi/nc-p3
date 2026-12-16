# 通常像が閉じない二重二次曲線の族

[境界・正規化と非閉性](../../sections/ribbon_period_boundary.tex)・[二束の積と直線条件](../../sections/reflection_vertical_cubics.tex)・[閉代表での保存](../../sections/finite_shift_limits.tex)。

二重二次曲線上で基点自由な四次の鉛筆と二次形式への線型写像を動かす。ここでの周期1部分の閉包は次元6、8、8、5の四成分で、混合対合による八次元成分だけに最小周期2の点が加わる。これは鉛筆空間内の既約分解である。全AS域に対しては通常像の非閉性を与える。

* 跳びの類は重み (2,3,3,2,1) での (a,b,c,d,e) のうち、本文の三つの除外条件のどれにも属さないもの。順に四次式の中二項、二次式の三項の係数である。直線はちょうど一本。混合像の正規化で失われた対合は冪零行列の一点になり、e が消えるところで像が非正規になる。正規化定理の範囲は二次式への写像が非零の部分。
* a=b=c=0、d=e=1 の例では t が非零のとき四辺有限で一次中山が負恒等の通常表示を持つ。t=0 では最小周期2。全次数のAS性と添字類の比較は曲線復元と基点自由性による。通常表示での基底は t=0 に延長しない。
* 閉代表の周期1は保たれる。七次の二中心が異なる成分では[周期1部分が閉じる](septic-images.md)。

## 再現

標数零の代数閉体で、符号判定は有理係数一変数多項式の最大公約数で全32台を調べる。変形式は独立変数を用いる。
例では積商の一次元双対から四位置の全256係数を作り、有理関数体 Q(t) 上で巡回式を確認する。
t=0,1 の二点に限り両切断と既存の認識コードも検査する。別に位数4の一例の巡回倍率を Q(i) 上で確認する。
末尾は直線判定と三直線の自己同型の既存検算。リポジトリ直下で実行する。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product
import sympy as s
from verify_vertical_cubics import product as pairprod, column, coeffs, u, v
from finite_rank_recognition import recognize
t,a,b,c,d,e=s.symbols("t a b c d e")
p=v**4+a*u**2*v**2+b*u**3*v
q=c*u**2+d*u*v+e*v**2
def swap(f):
    return f.subs({u:t*v,v:u},simultaneous=True)
assert column((swap(p),t*swap(q)))==column((
    u**4+a*t**2*u**2*v**2+b*t**3*u*v**3,
    c*t**3*v**2+d*t**2*u*v+e*t*u**2))
for A,B,C,D,E in product((0,1),repeat=5):
    fs=[f for f,h in zip([t**2-1,t**3-1,t**3+1,t**2+1,t+1],
                          [A,B,C,D,E]) if h]
    ok=not fs or s.degree(s.gcd_list(fs),t)>0
    assert bool(ok)==(not (C or D or E) or not (B or D) or not (A or B or C or E))
L=[(u*u,0),(u*v,0),(v*v,0),(0,1)]
M=s.Matrix.hstack(*(pairprod(*x,*y) for x in L for y in L))
N=[(u**(4-j)*v**j,0) for j in range(5)]+[(0,u**(2-j)*v**j) for j in range(3)]
def mul(x,y):
    f,g=x
    h,j=y
    return s.Matrix(coeffs(f*h,8)+coeffs(f*j+g*h,6))
def tensor(W):
    Q=s.Matrix.hstack(*(mul(x,y) for x in W for y in N))
    ell,=Q.T.nullspace()
    ell=(s.lcm([s.denom(s.cancel(x)) for x in ell])*ell).applyfunc(s.cancel)
    ell=(ell/s.gcd_list(list(ell))).applyfunc(s.cancel)
    assert (ell.T*Q).applyfunc(s.expand).is_zero_matrix
    H=s.Matrix(8,8,lambda i,j:ell.dot(mul(N[i],N[j])))
    return M.T*H*M
def rotate(T):
    return s.Matrix(16,16,[T[4*(i%64)+i//64] for i in range(256)])
def ordinary(T,F,factor):
    assert F**4==s.eye(4)
    w=s.kronecker_product(s.eye(4),F).T*T*s.kronecker_product(F**2,F**3)
    assert (rotate(w)-factor*w).applyfunc(s.cancel).is_zero_matrix
T=tensor([(v**4,u*v+v**2),(u**4,t**2*u*v+t*u**2)])
assert s.gcd_list(list(T)) in (1,-1)
ordinary(T,s.Matrix([[0,0,-1/t,0],[0,-1,0,0],[-t,0,0,0],[0,0,0,-1]]),1)
for z in (0,1):
    R=T.subs(t,z)
    assert R.rank()==rotate(R).rank()==6
    assert recognize(R,as_only=True)
    print(z,recognize(R))
i=s.I
ordinary(tensor([(u**4+v**4,u*v),(u**3*v,v**2)]),s.diag(i,1,-i,-1),-i)
print("PASS: 32 supports, family, both cuts, cyclic signs")
PY
python3 computations/verify_vertical_cubics.py
~~~

認識結果は 0 で positive-dimensional、1 で B のみ。係数検算では 32 supports、既存検算では 24 actions を含む PASS 行を確認する。
