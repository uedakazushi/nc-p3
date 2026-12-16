# 最小周期の特殊化と二移動の閉性

[全組と十六指標](../../sections/global_period_specializations.tex)は四枠の射影 AS 域で、周期が j を割る部分を Pj とする。
P1、P1 の閉包、P2、P2 の閉包、全域の順に真に増える。
最小周期 1 から 4 へ直接移ることはできない。二つの上昇を別々に実現する族は
[有限な閉代表と量子商](finite-period.md)を参照。全ての商ファイバー内部で P2 は閉じる。
通常分類の成分集計を使わない。

## 反転付き重複の十六指標

[横断接の計算](../../sections/reflected_collision_fibers.tex)の語・指標・軌道接の順序を使う。
下の S は本文の t。標数零、最初の三行は有理関数体で比較し、分母は t と f の冪のみ。
t(t^4−1)≠0 の全域で使え、二乗から決まらない符号だけを直線束上の定数性により t=2 で調べる。
最後の行は Q(√2) で直接計算する。u=1 のもう一つの類には一移動で運ぶ。

正値を取る開半平面は八直線の十六領域で調べる。傾き 1/3 の両側の (4,1), (2,1)
から正方形の対称性で全てを生成する。軌道をまとめる際に許す置換は通常は四元群で、
u=1 でのみ八元群とする。四分の一回転の同順位の壁は全差の垂直方向を取る。
指標行列の整数関係は Smith 分解の左変換の末尾の行から得る。
符号がその全てで消えることは代数閉体上でトーラスから来るための必要十分条件である。
特定の係数で周期が落ちるかは元の全比較を用いる。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
import sympy as sp
from verify_reflected_collision_fibers import (CharacterEquations,character,
        WORDS,S,surface)
def check(t,p,L,kind,fixed):
    w=surface(t,sp.Integer(1))
    f=(t**2-1)/(2*t)
    def perm(q):
        return tuple(p[j] for j in q[2:]+q[:2])
    def phase(q):
        return sp.prod(L[4*i+j] for i,j in enumerate(q))
    def zero(x):
        assert sp.cancel(sp.expand(x))==0,x
    for q in WORDS:
        zero(w.get(perm(q),0)-phase(q)*w.get(q,0))
        x,y=character(q)
        target=[(-1)**(x%2),(-f**2)**((x+y)//2),(-1)**(((x-y)//2)%2),1][kind]
        zero(phase(q)*phase(perm(q))-target)
    field=sp.QQ if kind<3 else sp.QQ.algebraic_field(sp.sqrt(2))
    def at(v):
        return sp.expand(sp.sympify(v).subs(S,2))
    eq=CharacterEquations({q:at(v) for q,v in w.items()},field)
    for h,z in fixed.items():
        words,frame=eq.tangent(h)
        B=frame.to_Matrix()
        col=B[:,-1]
        image=sp.zeros(len(words),1)
        for j,q in enumerate(words):
            image[words.index(perm(q))]=at(phase(q))*col[j]
        assert B[:,:-1].row_join((image-at(z)*col).applyfunc(sp.expand)).rank()==B.cols-1
f=(S**2-1)/(2*S)
check(S,(2,3,0,1),[-1,-1,S**2,S**2,-1,1,-1,1,S**-2,-S**-2,-1,1,1,1,1,1],0,{})
check(S,(1,0,3,2),[1,1,-f**-2,-f**-2,-f**2,-f**2]+[1]*10,1,
      {(2,2):f**2,(-2,-2):f**-2})
check(S,(3,2,1,0),[-1,-1,-S**2,-S**2,1,-1,-1,1,S**-2,-S**-2,-1,1,1,1,1,1],2,
      {(2,-2):1,(-2,2):1})
q=1+sp.sqrt(2)
check(q,(2,1,0,3),[q-2,-1,q,1,1,1,1,1]*2,3,{(0,2):1,(0,-2):1})
print("PASS: four lifts on all words and six fixed lines")
from itertools import product
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
H={(x,y) for x,y in product(range(-3,4),repeat=2) if abs(x)+abs(y)==4 or x*y==0 and abs(x)+abs(y)==2}
N={(-3,1),(-2,0),(-1,3),(1,3),(2,0),(3,1)}
def induced(S):
 M=sp.Matrix(sorted(S))
 D,U,V=smith_normal_decomp(DomainMatrix.from_Matrix(M))
 B=U.to_Matrix()[M.rank():,:]
 return all(int(v)%2==0 for v in B*sp.Matrix([int(z in N) for z in sorted(S)]))
def turns(x,y):return (y,-x)
def diag(x,y):return (y,x)
def neg(x,y):return (-x,-y)
def half(S,d):
 return frozenset((x,y) for x,y in S if x*d[0]+y*d[1]>0)
def orbit(S,p):
 return frozenset(p(*z) for z in S)
def group(S,k):
 R={S}
 for p in [neg,diag]+[turns]*k:R|={orbit(X,p) for X in R}
 return R
def canon(S,k):return min(tuple(sorted(Z)) for Z in group(S,k))
def maximal(L,k):
 R={canon(Z,k) for Z in L if Z}
 return sorted(S for S in R if not any(len(S)<len(Z) and any(X<=set(Z) for X in group(frozenset(S),k)) for Z in R))
adj=[(4,1),(2,1)]
chambers={X for d in adj for X in group(half(H,d),1)}
def circ(h):
 x,y=h
 return {(x,y),(y,-x),(-x,-y),(-y,x)}
def keep(d):
 val=lambda h:h[0]*d[0]+h[1]*d[1]
 return frozenset(h for h in H if val(h)==max(map(val,circ(h))))
def reps(k,internal):
 SS=[]
 def add(S):SS.extend(S&c for c in chambers)
 if not internal:
    for c in chambers:add(frozenset(z for z in c if z[0]%2==0))
 for parity in (0,1):
    S=frozenset((x,y) for x,y in H if x>y and parity==0 or x>=y and (x+y)%4==0 and parity==1)
    add(half(S,(1,1)) if internal else S)
    add(orbit(half(S,(1,1)) if internal else S,turns))
 if k:
    add(half(half(H,(2,0))|{(0,2)},(0,1)) if internal else half(H,(2,0))|{(0,2)})
    if not internal:
        for d in ties:add(keep(d))
 return maximal(SS,k)
ties={(y-v,u-x) for x,y in H for u,v in circ((x,y)) if (x,y)!=(u,v)}
assert len(chambers)==16
expected=[[[0,1,2,3,5,7,9],[0,1,3,4,6,8,10],[0,2,4,10],[1,2,4,9],
           [2,3,4,7],[2,3,4,8]], [list(range(8)),[0,1,2,3,5,7,9],[0,2,4,10]]]
for k in range(2):
 assert all(induced(S) for S in reps(k,True))
 J=reps(k,False)
 assert [[sorted(H).index(z) for z in S] for S in J]==expected[k]
 for S in J:
    assert not induced(S)
    B=sp.Matrix(S)
    assert B.rank()==2
    for i,j,l in product(range(2),range(2),range(1+k)):
       def move(z):
          for g,n in [(diag,i),(neg,j),(turns,l)]:
             if n:z=g(*z)
          return z
       if (i or j or l) and {move(z) for z in S}==set(S):
          P=sp.eye(len(S))[[S.index(move(z)) for z in S],:]-sp.eye(len(S))
          assert B.row_join(P).rank()>2
print("PASS: reflected jumps, six and three")
PY
~~~

四つの持上げ・六直線、次に極大台の六成分・三成分の順に PASS を確認する。
