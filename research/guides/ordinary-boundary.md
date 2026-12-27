# 通常像の閉包の全点判定

[閉包と安定点](../../sections/ordinary_image_boundary.tex)で商点も動かす。
[商点を固定する場合](fiber-period.md)の三成分より大きな集合を得る。
通常表示そのものの存在には一移動比較が必要であり、閉包所属だけでは足りない。

## 入力と分岐

対象を四位置軌道で与え、最小周期と半安定商の閉代表を取る。
周期一は全て受理、周期四は全て棄却する。周期二では閉代表の周期が一であることが必要。
閉代表の安定群が有限なら本人が閉代表なので跳びはない。

- 次元1では [重みを反転する比較と飽和](../../sections/global_period_specializations.tex) を用いる。
  計算に使うのは実際の切片の式であり、特異な切片の接錐だけでは判定しない。
- 次元2では [反転衝突の二軌道](../../sections/fiberwise_period_one.tex) だけである。
- 量子閉代表では全面値が負一なら下の検査、共鳴二重対なら
  [二表示](../../sections/resonant_fiber_classification.tex) の混合二族で θ が非零の全点である。
  他の量子閉代表では跳びがない。

## 全面値が負一の場合

四十八の正台を八直線の各半直線と各開領域の代表で切る。
置換の二乗による付値の縮約は本文による。比較の列空間検査は有理数上、
符号の判定は指標行列の整数左核で行う。変形は独立な係数を記号のまま残し、
壁上の一対だけをトーラスで規格化する。標数零の代数閉体では非自明な指標は全射である。
正台の内容と記号は [十八座標](../../sections/central_pbw_components.tex) に従う。

~~~sh
python3 -P - <<'PY'
from functools import lru_cache
from itertools import permutations,combinations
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
def chars(W):return s.Matrix([H[h] for h in sorted(W)])
@lru_cache(None)
def diag(W):
    M=chars(W)
    D,U,V=smith_normal_decomp(DomainMatrix.from_Matrix(M))
    L=U.to_Matrix()[M.rank():,:]
    return all(x%2==0 for x in L*s.Matrix([int(h[0]=='b') for h in sorted(W)]))

chambers={frozenset(h for h,w in H.items() if dot(w,z)>0)
          for d in [(0,1,4,6),(0,3,5,9),(0,6,8,9)] for z in permutations(d)}
assert len(chambers)==48
P=(1,0,2,3)
R=(1,0,3,2)
walls=[(1,0),(3,1),(1,1),(1,3),(0,1),(-1,3),(-1,1),(-3,1)]
walls+= [(-x,-y) for x,y in walls]
probes=walls+[(a+c,b+d) for (a,b),(c,d) in zip(walls,walls[1:]+walls[:1])]
rows=[
 'a01 a02 a03 a20 a21 a23 a30 b02 b03 b23',
 'a01 a02 a03 a20 a21 a23 b01 b02 b03',
 'a01 a02 a03 a20 a23 a30 a32 b02 b03 b23',
 'a01 a02 a03 a20 a23 a30 b01 b02 b03']
M=[frozenset(x.split()) for x in rows]
def compare(d):return {h for h in H if dot(H[h],d)>=0}
def sat(M):return {move(E,p) for E in M for p in T}
def maxes(M):return {x for x in M if not any(x<v for v in M)}
allsets={W & compare((a,-a,b,-b)) for W in chambers for a,b in probes}
assert maxes(sat(allsets))==sat(M)
assert len(sat(M))==72
assert all(not any(move(V,p)==W for p in T) for V,W in combinations(M,2))
for h in H.values():
    assert any(dot(h,(a,-a,b,-b))==0 for a,b in walls)
L=[M[0],M[2],M[3]|{'a32'},M[1]|{'a30'},M[1]|{'b12','b23'}]
large={frozenset(compare((a,-a,b,-b))-({h} if abs(a)!=abs(b) else set()))
       for a,b in probes for h in ['b01','b23']}
assert maxes(sat(large))==sat(L)
assert len(sat(L))==78 and [len(sat([V])) for V in L]==[24,12,12,24,6]
z=s.Symbol('z')
for k,V in enumerate(M+L[2:]):
    assert not diag(V) and chars(V).rank()==3
    autom=[p for p in T if move(V,p)==V and p!=tuple(Q)]
    assert autom==[[],[(0,3,2,1)],[(0,1,3,2)],[],[(0,1,3,2)],[],
                   [(0,3,2,1),(2,1,0,3),(2,3,0,1)]][k]
    for p in autom:
        x=['','a01','a02','','a02','','a01'][k]
        A=s.Matrix([int(h==x)-int(perm(h,p)[0]==x) for h in sorted(V)])
        assert chars(V).row_join(A).rank()==4
    p=[R,R,P,P,P,R,R][k]
    d=[(3,-3,1,-1),(2,-2,1,-1),(1,-1,0,0),(1,-1,0,0),
       (1,-1,0,0),(3,-3,1,-1),(1,-1,1,-1)][k]
    m=(0,0,0,int(k==2))
    j={h:dot(H[h],d) for h in H}
    assert {h for h in H if j[h]>0}<=V<=compare(d)
    if k>=4:
        wall=sorted(h for h in V if j[h]==0)
        assert chars(wall).rank()==2
        assert s.Matrix([[1,1,2],[1,1,1],[1,1,1,1]][k-4]).T*chars(wall)==s.zeros(1,4)
    def step(h):
        g,e=perm(h,p)
        return g,(-1)**((e+dot(H[g],m))%2)
    def target(h):
        if k==6:
            if h=='b12':return -target('b03')
            if h=='b23':return target('b03')**2/target('b01')
        return s.Symbol('a21' if k in (0,5) and h=='a30' else h,nonzero=True)
    D={h:z**j[h]*target(h) for h in V}
    if k==3:D['a32']=z
    for h in V:
        g,e=step(h)
        if j[h]>0:D[g]=e*D[h]
    keep=['b23','b01','b23','b01','b01','b01','b01'][k]
    other='b01' if keep=='b23' else 'b23'
    D[other]=(D['b03']**2-D['b02']**2)/D[keep] if k not in (2,3,4) else 0
    assert set(D)==set(H)
    assert s.expand(D['b01']*D['b23']-D['b02']*D['b13']+D['b03']*D['b12'])==0
    for h in H:
        g,e=step(h)
        assert s.expand(D[g]-e*D[h])==0 and step(g)==(h,e)
        if h[0]=='a':assert D[h]!=0
        f=s.cancel(D[h]*z**(-j[h]))
        assert not s.denom(f).has(z)
        assert s.cancel(f.subs(z,0)-(target(h) if h in V else 0))==0
def plane(h,g):
    a,b=H[h],H[g]
    u=[a[j]*b[k]-a[k]*b[j] for j,k in [(1,2),(2,0),(0,1)]]+[0]
    if any(u):
        return frozenset(l for l in H if dot(H[l],u)==0)
planes={V for h,g in combinations(H,2) if (V:=plane(h,g))}
small={W&V for V in planes for W in chambers if W&V}
fail={V for V in small if not diag(V)}
assert fail==sat([frozenset('a01 a23 b02'.split())])
assert all(diag(V-frozenset([h])) for V in fail for h in V)
assert (len(planes),len(small),len(fail))==(61,168,12)
print('PASS: 72 supports in four classes, 78 branches in five classes, seven deformations, 61 planes')
PY
~~~

同じ手順で正台との共通部分を取らず、壁で残る Pfaffian の因子を分ければ
大域成分の横断枝を得る。最後の三つの変形はこのための検査である。
最後の行では壁上で二つの b を逆符号に規格化し、残る一係数は式から解く。
大域成分の相異性には文字置換に加えて、閉代表の恒等安定群を使う。

## 共鳴での交叉

[四形式枝](../../sections/resonant_formal_intersections.tex) の九次元枝は滑らかなので、
一移動も加えた群に同変な接射影が使える。二捩れ点付き楕円四次型内での通常像の閉包は二因子の和。
実際に周期が跳ぶ部分の閉包については、共鳴で三形式枝、通過する大域成分は二つである。
後者は AS 域全体の既約成分数でも通常像の既約成分数でもない。
