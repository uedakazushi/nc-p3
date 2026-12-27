# 薄い指標上の跡対合

[原稿](../../sections/finite_thin_trace_pairing.tex)の底は四辺有限な30節点四次三様体型から
非AS因子を全て除いた部分である。[薄い基点の排除](finite-thin.md)により
一周倍率を含む薄い単純に対し五中心の一つは非零である。
全閉路の跡を点グラフの上で正則に延長し、各幾何点での値を半単純表現で実現する。
特殊点で代数自体が中心上有限であることは仮定しない。

## 一始点からの読取り

* 四文字二組の跡の行列の階数と指定した点から薄い因子の台を求める。
  階数10なら指定点だけである。この場合は像と点グラフの交叉を使わない。
  それ以外では交叉の接方向も除ける。これは中心指標の射の繊維の被約性を主張しない。
* 四文字三組の跡もあれば行列の核を割って積を復元する。
  四文字の跡を各原始冪等元で読むと重複度も決まる。
  AS部分では同じアフィン中心指標上の全単純を得る。
* 固定した窓の表現を対象としている。異なる窓の添字保持同型の検査には
  一辺の同型と[一意な復元](finite-edge-rigidity.md)を用いる。

## 検算

下を /tmp/pairing.py に置き、SymPy で python3 -P /tmp/pairing.py を実行する。
次元の不等式は整数で確認する。非薄な因子の頂点次元は0（なし）、2、3のいずれか、
残る次元の全分割が薄い因子の重複度の候補である。
各候補で有理数上の行列単位の積を全て復元し、対合の階数の重なりを調べる。
八次の階数だけでは薄い因子の重複度の分割までは確定しない。
各候補の実現可能性は検算の前提にしない。行列係数の独立性と特殊化は本文で証明する。

```python
from itertools import product
from sympy import Matrix,eye,zeros
assert 3+3-1==5 and 2+(3+2-1)==6 and 5-3<3
assert [2*r-3*h for h,r in enumerate((3,4,6),1)]==[3,2,3]
def partitions(n,m):
 if not n:yield ()
 for i in range(1,min(n,m)+1):
  for p in partitions(n-i,i):yield (i,)+p
types={}
for d in (0,2,3):
 for mult in partitions(4-d,4-d):
  sizes=[1]*len(mult)+([d] if d else [])
  weights=list(mult)+([1] if d else [])
  basis=[(k,i,j) for k,n in enumerate(sizes) for i,j in product(range(n),repeat=2)]
  def tr2(a,b):
   k,i,j=a
   return weights[k]*int(b==(k,j,i))
  def tr3(a,b,c):
   k,i,j=a
   h,u,v=b
   return tr2((k,i,v),c) if k==h and j==u else 0
  G=Matrix([[tr2(a,b) for b in basis] for a in basis])
  assert G.det()
  inv=G.inv()
  for a,b in product(basis,repeat=2):
   recovered=inv*Matrix([tr3(a,b,c) for c in basis])
   expected=zeros(len(basis),1)
   if a[0]==b[0] and a[2]==b[1]:expected[basis.index((a[0],a[1],b[2]))]=1
   assert recovered==expected
  assert types.setdefault(G.rows,(d,len(mult)))==(d,len(mult))
assert sorted(types)==[1,2,3,4,5,6,10]
print('rank, non-thin dimension per site, distinct thin factors')
for r in sorted(types):print(r,*types[r])
```

```text
rank, non-thin dimension per site, distinct thin factors
1 0 1
2 0 2
3 0 3
4 0 4
5 2 1
6 2 2
10 3 1
```
