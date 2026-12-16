# 最小周期の上昇と二つの閉包

[閉代表で四辺有限](../../sections/finite_period_boundary.tex)・[原始四乗根の量子商](../../sections/quantum_period_boundary.tex)・[通常像が閉じない二重二次曲線](ribbon-boundary.md)。

* 半安定商の閉代表で四辺有限なら、通常像の閉包に入る必要十分条件は閉代表の最小周期が1であること。閉包で増える点は二つの67次元部分に分かれ、四辺有限な安定点で中山が負恒等の通常像から来る。周期が2を割る部分はここで閉じている。閉代表と元の点を区別する。
* 原始四乗根の量子商では、通常像の閉包が加える点はない。周期が2を割る部分はこの商ファイバー内では閉である。全AS域で先に閉包を取ると、最小周期4の六成分が加わる。台は本文の六行の部分台を偶置換まで調べ、[十八座標の比較](../../sections/quantum_attraction_fiber.tex)で最小周期4を選ぶ。
* この二つの検査が扱わない閉代表もある。閉代表が正次元の辺を持つすべての場合への拡張には別の証明が要る。

## 係数の検算

標数零の代数閉体。単重みは Q(b)、中央二重は Q(s) で a=s² として計算する。分母は b、b−1、a、a−1 と s の積の因子だけで、除外値と有限性の判別式は本文を参照。二表の全語と各文字での四乗を検算する。最後に既存の法空間の検算を再実行する。特殊値への拡張は法束の階数、安定群と持上げの比較による。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product
from verify_finite_torus_slices import double_middle
from verify_simple_weight_torus import B as b, monomial_chart, rotate, solve_chart
import sympy as sp
s=sp.Symbol("s")
a=s**2
h=a-1
_,line=solve_chart(monomial_chart()[0])
D=range(4)
def verify(w,pi,L,A,B):
    def equal(x,y):
        assert sp.cancel(x-y)==0,(x,y)
    def g(q):
        return sp.prod(L[j][l] for j,l in enumerate(q))
    def r(q):
        return tuple(pi[l] for l in rotate(q,1))
    def value(q):
        return sp.sympify(w.get(q,0))
    for j,l in product(D,D):
        equal(sp.prod(L[(j-i)%4][pi[l] if i%2 else l] for i in D),1)
    for q in product(D,repeat=4):
        x,y,z,t=q
        p=A[x]/A[z]
        u=B[y]/B[t]
        equal(g(q)*value(q),value(r(q)))
        equal(g(q)*g(r(q)),p*u)
        equal(p*value(q),value((z,y,x,t)))
        equal(u*value(q),value((x,t,z,y)))
    print("PASS: 256 words and 16 fourfold products")
one=sp.Integer(1)
verify(line,(3,2,1,0),[
    [b**-2,b**-3,b**-4,b**-5],[b**3,b**2,b,1],
    [b**2,b**2,b,1],[b**2,b,1,1]],[b,one,one,one],[one]*4)
mid=double_middle(a)
assert sum(sp.cancel(x)!=0 for x in mid.values())==28
verify(mid,(3,1,2,0),[
    [a**3/h**2,s**7/h**2,a**4/h**2,-a**5/h**4],
    [h**2/a**3,h/s**3,-h/a**2,1],[h**2/a**3,h/s**3,-h/a**2,1],
    [-h**2/a**2,1/s,1,1]],[one,one,a,one],[one,-h,h,-a])
PY
python3 computations/verify_torus_fiber_periods.py
~~~

## 量子商の壁と全整数関係

固定添字は δ の指数が対の積の半分になる。δ の候補を四乗根で検査する。壁方向は二成分の差に直交する両向きを全て取り、同じ半空間を重複除去する。18座標の四つの極大台と12偶置換を使う。整数核は Smith 変換のユニモジュラー行列から取り、有理零空間の分母消去では代用しない。

~~~sh
python3 - <<'PY'
import itertools as it
import sympy as s
W=sorted(set(it.permutations((2,0,-1,-1)))|set(it.permutations((1,1,-1,-1))))
b=[3,2,1,1,3,2,2,3,1]+[0]*9
D=range(4)
A=[p for p in it.permutations(D) if sum(p[i]>p[j] for i,j in it.combinations(D,2))%2==0]
def act(p,S):
    return frozenset(W.index(tuple(W[j][i] for i in p)) for j in S)
def orbit(S):return min(tuple(sorted(act(p,S))) for p in A)
pi=(1,0,3,2)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
d=[(x-z,y-t) for x,z,y,t in W]
R=set((u,v) for x,y in d if x or y for u,v in [(y,-x),(-y,x)])
def walls(typ):
    E=[j for j in range(18) if (j not in (1,14) if typ else sum(W[j][:2])%2==0)]
    return {frozenset(j for j in E if dot(d[j],r)>=0) for r in R if any(d[j]!=(0,0) and dot(d[j],r)==0 for j in E)}
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
def period(S,k):
    M=s.Matrix([W[j] for j in S])
    H,U,V=smith_normal_decomp(DomainMatrix.from_Matrix(M))
    B=U.to_Matrix()[M.rank():,:]
    return all(x%4==0 for x in B*s.Matrix([k*b[j] for j in S]))
maxima=[range(11),(0,1,2,3,4,5,7,9,12),(0,1,2,3,4,5,9,10,12),(0,1,2,3,4,6,8,10,13)]
def allowed(k,delta):
    out=[]
    for j in range(18):
        l,=act(pi,[j])
        r=sum(W[j][:2])
        power=r//2 if l==j else r
        phase=b[j] if l==j else b[j]+b[l]
        if s.sympify(delta)**power==s.I**(k*phase):
            out.append(j)
    return tuple(out)
for z,E in zip([1,-1,s.I,-s.I],[(0,2,11,14,17),(0,1,2,11,17),
                                  (4,8,9,15),(3,7,10,16)]):
    assert allowed(1,z)==E and period(E,1)
for typ in (0,1):
    E=allowed(2,(-1)**typ)
    assert set(E)==set().union(*walls(typ))
    assert len(walls(typ))==8*(typ+1)
    M=s.Matrix([W[j] for j in E])
    assert M.rank()==3 and s.ones(1,len(E))*M==s.zeros(1,4)
def maximal(sets):
    reps={orbit(X) for X in sets}
    result=sorted(S for S in reps if not any(len(Y)>len(S) and act(p,S)<=set(Y)
                            for Y in reps for p in A))
    return len(reps),result
negative={j for j in range(18) if sum(W[j][:2])<0}
n,internal=maximal(S&negative for S in walls(1))
assert internal==[(0,2,3,4),(0,3,4,9),(0,3,8,9)]
assert all(period(S,2) for S in internal+[(0,1,2)])
n,large=maximal(S&act(p,X) for S in walls(1)|walls(0) for X in maxima for p in A)
assert n==99 and large==[(0,1,2,3,4,5,7,8,9),(0,1,2,3,4,5,7,9,10),
    (0,1,2,3,4,6,8,9,10),(0,1,2,5,6,11),(0,1,5,11,12),(0,1,5,12,17)]
for S in large:
    assert s.Matrix([W[j] for j in S]).rank()==3
    assert not period(S,2) and sum(act(p,S)==set(S) for p in A)==1
print("PASS: 99 supports, six maximal jumps")
PY
~~~
