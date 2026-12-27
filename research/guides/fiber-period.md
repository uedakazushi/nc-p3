# 商点を固定した周期の変化

[一移動と全ての商ファイバー](../../sections/fiberwise_period_one.tex)は
[全AS域の閉包](period-jumps.md)の議論に続く。商点を固定した族で周期が上がるのは
四面値が全て −1 の場合の 1 から 2 だけである。
この三成分は一般点も動かす必要がある。一軌道の特殊化では最小周期は元の周期を割る。

## 調和六直線型

[七座標](../../sections/mixed_flip_fiber.tex)の順に位相を i の指数で記す。
五つの極大正台から全ての非空台を作り、指標行列の Smith 左変換で整数関係を求める。
CDF が揃うときの交換による比較では D,G をそれぞれ 1 として比を検査する。
G=E=0 の場合は E,G の式を外せばよい。

~~~sh
python3 -P - <<'PY'
import itertools
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
letters="ACBEFDG"
chars=dict(zip(letters,[(-1,0),(-1,2),(0,-1),(0,2),(1,1),(2,-1),(2,0)]))
S=dict(zip(letters,[0,2,3,2,3,3,0]))
Q=dict(zip(letters,[2,2,2,0,0,2,0]))
J=dict(zip(letters,[1,1,1,3,0,1,1]))
def flip(x):return x.translate(str.maketrans("ABCDEFG","BADCGFE"))
def diag(T):
    B=s.Matrix([chars[x] for x in T])
    _,U,_=smith_normal_decomp(DomainMatrix.from_Matrix(B))
    M=U.to_Matrix()[B.rank():,:]
    return any(all(x%4==0 for x in M*s.Matrix([S[x]-q*Q[x] for x in T])) for q in range(2))
def sub(T):
    return {''.join(sorted(L)) for n in range(1,len(T)+1) for L in itertools.combinations(T,n)}
sets=set.union(*[sub(T) for u in ['ABC','ACEF','CDEFG'] for T in [u,flip(u)]])
bad={x for x in sets if not diag(x)}
assert len(sets)==52 and bad=={x for x in sets if set("CDF")<=set(x)}
assert sorted({T for T in sets-bad if not any(set(T)<set(V) for V in sets-bad)})==[
    'ABC','ABD','ACEF','BDFG','CDEG','CEFG','DEFG']
b=s.Symbol('b',nonzero=True)
a=-s.I/b
for q in range(2):
    v=dict(zip("CDEFG",[(-1)**q*b**3,1,-s.I*b**2,1,1]))
    for h in v:
        x,y=chars[h]
        assert s.cancel(s.I**S[h]*v[h]-a**x*b**y*s.I**(J[flip(h)]+q*Q[h])*v[flip(h)])==0
    assert s.cancel(v["E"]**3-s.I*v["C"]**2)==0
print("PASS: mixed flip on 52 nonempty supports and both lifts")
PY
~~~

## 反転付き重複

[四軸指標](../../sections/reflected_collision_fibers.tex)のシフト倍率を検査する。
最初の恒等式は Q(i)(t) で 256 語全てに適用し、分母は t と f の冪に限る。
二つの有限値の決定は、本文の連結性の証明により t=2 で足りる。
ここで第一軸の比較だけ二乗する。最後の列が軌道接を除く一本の代表である。
この場合の周期上昇は商ファイバー外から来る。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
import sympy as sp
from verify_reflected_collision_fibers import S, AXES, WORDS, CharacterEquations, surface
t=S
f=(t**2-1)/(2*t)
i=sp.I
L=[i*t*f,i*f,t,t*t,i*f,1,-i/f,1,1/t,-i/(t*t*f),-i/(t*f),1,1,1,1,1]
w=surface(t,i)
def phase(q):return sp.prod(L[4*j+x] for j,x in enumerate(q))
def move(q):return tuple((2,1,0,3)[x] for x in q[1:]+q[:1])
for q in WORDS:
 assert sp.cancel(w.get(move(q),0)-phase(q)*w.get(q,0))==0
def at(x):return sp.cancel(sp.sympify(x).subs(S,2))
eq=CharacterEquations({q:at(z) for q,z in w.items()},sp.QQ_I)
for h in sorted(AXES):
 words,B=eq.tangent(h)
 B=B.to_Matrix()
 col=B[:,-1]
 J=sp.zeros(len(words),1)
 for j,q in enumerate(words):
    r=move(q)
    multiple=phase(q)
    if h[0]:
        multiple*=phase(r)
        r=move(r)
    J[words.index(r)]=at(multiple)*col[j]
 val={(0,-2):-2*i,(0,2):i/2}.get(h,1)
 assert B[:,:-1].row_join(J-val*col).rank()==B.cols-1
print("PASS: reflected shift at t=2")
PY
~~~

## 全面値が −1 のとき

[支持数零の量子窓](../../sections/central_pbw_components.tex)の十八指標を使う。
三種の余指標に全置換を施す。各互換型に対し、置換不変な台は正台とその像の共通部分に入る。
付値差の符号は二重互換の場合も二次元で済む。各壁の両向きと、隣接する二つの向きの和を使う。
全ての指標の零直線がリストに入ることも確認する。
上界では各係数の比較の可解性を課さず、下界で三行それぞれの持上げを構成する。
perm が返す指数は一移動と置換を合わせた符号で、m は対角倍率の −1 による指数である。
最後に全部分台を調べ、二つの低階数台の符号が互換で吸収されることを確認する。

~~~sh
python3 -P - <<'PY'
from functools import lru_cache
from itertools import product,permutations,combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
Q=range(4)
T=tuple(permutations(Q))
H={'a%d%d'%(i,j):tuple(3*(i==k)+(j==k)-1 for k in Q) for i,j in permutations(Q,2)}
H.update({'b%d%d'%(i,j):tuple(1 if k in (i,j) else -1 for k in Q)
          for i,j in combinations(Q,2)})
def perm(h,p):
    i,j=(p[int(x)] for x in h[1:])
    if h[0]=='b' and i>j:return 'b%d%d'%(j,i),0
    return h[0]+str(i)+str(j),int(h[0]=='b')
def dot(w,d):return sum(a*b for a,b in zip(w,d))
def move(W,p):return frozenset(perm(h,p)[0] for h in W)
def sub(S):
    for k in range(1,len(S)+1):
        for L in combinations(sorted(S),k):yield frozenset(L)
def chars(W):return s.Matrix([H[h] for h in sorted(W)])
@lru_cache(None)
def diag(W):
    M=chars(W)
    D,U,V=smith_normal_decomp(DomainMatrix.from_Matrix(M))
    L=U.to_Matrix()[M.rank():,:]
    return all(x%2==0 for x in L*s.Matrix([int(h[0]=='b') for h in sorted(W)]))

E=[frozenset(u.split()) for u in ['a10 a12 a21 a23 b01 b12',
    'a21 a23 a31 a32 b12 b23','a03 a10 a12 a13 b01']]
saturate={move(V,p) for V in E for p in T}
chambers={frozenset(h for h,w in H.items() if dot(w,z)>0)
          for d in [(0,1,4,6),(0,3,5,9),(0,6,8,9)] for z in permutations(d)}
assert len(chambers)==48
P=(1,0,2,3)
R=(1,0,3,2)
walls=[(1,0),(3,1),(1,1),(1,3),(0,1),(-1,3),(-1,1),(-3,1)]
walls+= [(-x,-y) for x,y in walls]
probes=walls+[(a+c,b+d) for (a,b),(c,d) in zip(walls,walls[1:]+walls[:1])]
for p,count in [(P,8),(R,2)]:
    common={W&move(W,p) for W in chambers}
    large=[W for W in common if not any(W<V for V in common)]
    assert len(large)==count
    directions=[(1,-1,0,0),(-1,1,0,0)] if p==P else [(a,-a,b,-b) for a,b in probes]
    if p==R:
        for x,y,z,t in H.values():
            assert any(a*(x-y)+b*(z-t)==0 for a,b in walls)
    for W,d in product(large,directions):
        if all(dot(H[h],d)==0 for h in W):continue
        L=frozenset(h for h in W if dot(H[h],d)>=0)
        assert L and (diag(L) or any(L<=F for F in saturate))

small=set()
for V,p,d,m,lam in zip(E,[P,P,R],[(-1,1,0,0),(-1,1,0,0),(-1,1,-3,3)],
                [(0,0,0,0),(0,0,0,1),(0,0,0,0)],[(6,8,9,0),(0,1,6,4),(4,6,0,1)]):
    W=V|move(V,p)
    assert all(dot(H[h],lam)>0 for h in W)
    assert {h for h in W if dot(H[h],d)>=0}==V
    tied=set()
    for h in W:
        g,a=perm(h,p)
        k,b=perm(g,p)
        assert k==h
        assert (a+b+dot(H[g],m)+dot(H[h],m))%2==0
        if g==h:assert (a+dot(H[h],m))%2==0
        elif dot(H[h],d)==0:tied.add(h)
    assert tied==({'a03','a12'} if p==R else set())
    assert not diag(V) and chars(V).rank()==3
    assert [(j,q) for j in range(3) for q in T if move(V,q)<=E[j]]==[(E.index(V),tuple(Q))]
    small.update(L for L in sub(V) if not diag(L) and chars(L).rank()<3)
assert small=={frozenset(u.split()) for u in ['a10 a23 b12','a03 a12 b01']}
for L in small:
    x,y,z=sorted(L)
    assert chars(L).rank()==2 and all(a+b==c for a,b,c in zip(H[x],H[y],H[z]))
    assert any(perm(x,p)==(y,0) and perm(y,p)==(x,0) and perm(z,p)==(z,0) for p in T)
print("PASS: 48 chambers, three jumps and two lower rank comparisons")
PY
~~~

有理数体、ガウス数体、整数の計算はいずれも標数零を使う。倍率の冪根は代数閉体で取る。
検算の対象は三つの PASS 行であり、切片の被覆と全次数での正則性は本文の定理を使う。

軌道の鎖で中間周期を除く際は [原始四乗根の十八指標](../../computations/verify_period_four_symmetry.py)
を `python3 computations/verify_period_four_symmetry.py` で再検査する。
正の三点台の原始関係で巡回倍率の指数 0,1,3 が各六個となる。
