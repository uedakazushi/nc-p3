# 滑らかな反対曲線を持つ交叉への通常表示

[主原稿](../../sections/walsh_period_one_contact.tex)の D は楕円八次被覆型と30節点四次三様体型の交叉で反対曲線が滑らかな部分である。
ここで安定な切片を使う理由と二法線の指標は[最小周期二の接触](walsh-period-two.md)を参照。
D に接する通常成分十個、添字像閉包七個とその D への制限の証明には固定as4の尽性を用いない。
全通常成分で次元23のものが二つだけという照合は[固定次元表](graded-source-totals.md)の仮定の下で行う。
D の外だけを通る成分にはこの十個の数を適用できない。

## 固有直線、安定群と通常逆像

初式は負交換の r = −p での恒等式である。次に E[8] の基底を選び p = (1,0) とする。
二束を保つか交換する平行移動 (a,b) は b が偶数で、a が偶数なら二束を保つ。
Weil対により指数への作用は b を加える操作になる。反転を許して (e,a,b) と表す。
二直線の全28組について共役による通常類数を検査する。出力の各行は指数対の代表、同時偶数移動の軌道長、
四位置群の位数・平行移動型通常類数・正の反転型通常類数・正負の反転型通常類数である。
指数差4のときは一移動が正規化する四元群も列挙する。
最後に正と正負の二反転について l を固定する法四の群と t の符号による全軌道を出力する。
幾何学的入力は本文に従う。SymPy の多項式恒等式と整数の有限演算を使う。

~~~sh
python3 -P - <<'PY'
from itertools import combinations,product
from collections import Counter
from sympy import symbols,expand
z,p,q,t=symbols('z p q t')
H=-p**2+(z+1)*((p**2-q**2)/4+(p**2-t**2)/(4*z))
assert expand(4*z*H-(z-1)**2*p**2+(z+1)*(z*q**2+t**2))==0
def move(P,e,b):
    return tuple(sorted((e*i+b)%8 for i in P))
def orbit(P):
    return min(move(P,1,b) for b in range(0,8,2))
pairs=list(combinations(range(8),2))
classes=Counter(orbit(P) for P in pairs)
assert len(classes)==8
assert {orbit(P) for P in pairs if sum(P)%4==0}=={(0,4),(1,3)}
def mul(g,h):
    e,a,b=g
    f,c,d=h
    return e*f,(a+e*c)%8,(b+e*d)%8
def inv(g):
    e,a,b=g
    return e,(-e*a)%8,(-e*b)%8
def conj(g,h):
    return mul(mul(g,h),inv(g))
def verify(P):
    G={g for g in product([1,-1],range(8),range(0,8,2))
         if move(P,g[0],g[2])==P}
    H={g for g in G if g[1]%2==0}
    S=G-H
    assert all(mul(g,h) in G for g,h in product(G,repeat=2))
    reps={min(conj(g,h) for g in H) for h in S}
    trans=[h for h in reps if h[0]==1]
    flips=[h for h in reps if h[0]==-1]
    plus=[h for h in flips if (-P[0]+h[2])%8==P[0]]
    counts=len(H),len(trans),len(plus),len(flips)-len(plus)
    diff=(P[1]-P[0])%8
    if diff==4:
        assert counts==(16,4,1,1)
        assert {mul(g,g) for g in S if g[0]==1}=={(1,2,0),(1,6,0)}
        s=(1,1,0)
        candidates={g for g in H if mul(g,g)==(1,0,0)}
        valid=[]
        for K in combinations(candidates,4):
            if not all(mul(g,h) in K for g,h in product(K,repeat=2)): continue
            if all(conj(s,h) in K for h in K): valid.append(set(K))
        assert valid==[set(product([1],[0,4],[0,4]))]
    elif diff%2==0:
        assert counts==(8,2,0,1)
    else:
        assert counts==(4,4,0,0)
        assert {orbit(move(P,a,0)) for a in [1,3,5,7]}=={(0,k) for k in [1,3,5,7]}
    return counts
for R in sorted(classes):
    values={verify(P) for P in pairs if orbit(P)==R}
    assert len(values)==1
    print(R,classes[R],values.pop())
print('PASS: 28 pairs, 8 marked orbits and all shift conjugacy classes')
L=(1,0)
T=set(product(range(4),repeat=2))-{(0,0)}
def orbit_t(a,b):
    return {(e*(a+k*b)%4,e*b%4) for k,e in product(range(4),[1,-1])}
orbits={min(orbit_t(a,b)) for a,b in T}
assert len(orbits)==5
for a,b in sorted(orbits):
    n=2 if a%2==b%2==0 else 4
    twice=(2*a%4,2*b%4)
    beta=(2,0)
    if n==2:
        reach=(a,b)==beta
    elif twice!=beta:
        reach=True
    else:
        reach=L not in {(j*a%4,j*b%4) for j in range(n)}
    print(n,(a,b),60+8//n,reach)
print('PASS: five level-four orbits')
PY
~~~

通常逆像は指数差4で六類、差2または6で三類、差が奇数なら四類。二反転は五軌道となる。
