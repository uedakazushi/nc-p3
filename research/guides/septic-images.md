# 七次の二中心が異なる成分の通常像

[成分と交叉の表](../../sections/septic_graded_images.tex)・[八係数と全ファイバー](../../sections/septic_complete_chart.tex)・[一移動の共役類](../../sections/ordinary_twist_graph.tex)。
この入口では AS 部分での被約な成分と、四枠で飽和した像を扱う。中心が一致する導分 Ore 表示は別である。

* 通常関係空間を双楕円七次曲線型の上に制限すると40成分。対角型35、交換型5である。うち対角型の t だけの一行は調和六直線型を支配する通常成分の一部である。通常関係空間全体で双楕円七次曲線型の上に収まる39成分を得る。
* 同じ添字像は19種類、像閉包は18種類。各行の固定条件で移動の倍率を保ち、共役で割ると通常同型のファイバーを復元できる。係数に射影した後で倍率を改めて選ぶと別の行が混ざり得る。
* 最小周期1の部分は閉で、五成分の次元は64,63,63,62,61。非閉な二像のうち大きい方では、共通比を射影直線まで延ばすと二つの端が加わる。どちらも別の通常像に入る。正規化では二次・三次の欠けた単項式を加える。
* 39成分の導出に通常分類の成分数は不要。残り207という差引きだけは[固定版の通常成分集計](graded-source-totals.md)を仮定する。これは双楕円七次曲線型と交わらない非支配成分数である。未分類の添字付き成分数を意味しない。

## 再現

標数零の代数閉体。リポジトリ直下で実行する。対角型では w は四乗根である。
二倍率に関する重み行列の二次小行列式の絶対値は最大4なので、独立な二条件の交点は
Cramer の公式から位数が 4,8,12,16 のいずれかを割る。従って48乗根上の整数指数で全て検出できる。
一次元の条件では指数の公約数が2なら符号ごとに直線に分ける。各曲線に48点あり、他の六曲線との交点の合計は高々24なので、曲線固有の台が残る。曲線の重なりと自由倍率は本文の表に従う。
交換型では有理数体とガウス有理数体上の多項式恒等式で判定する。許容条件は行ごとの非空性を調べた後も個々の点に課す。
末尾の集計は中山公式・一定倍率の分類に基づく。既存の台別の検査も再実行する。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from verify_septic_twist_classes import (DELTA, NAMES, SWAP, V, WEIGHTS, s)
from itertools import product,combinations
from collections import Counter
f,p,g,q,d,e,t,l=V
F=DELTA.as_expr()
def restrict(word):
    return s.expand(F.subs({x:0 for x,n in zip(V,NAMES) if n not in word}))
def swap(word):
    return frozenset(NAMES[SWAP[NAMES.index(n)]] for n in word)
def orbit(word):
    return frozenset([frozenset(word),swap(word)])
def inside(a,b):
    return any(x<=y for x in a for y in b)
def valid(word):
    return any(all(not x or n in word for x,n in zip(mon,NAMES))
               for mon in DELTA.monoms())

M=WEIGHTS[:,0:2]
assert {abs(M.extract(pair,(0,1)).det()) for pair in combinations(range(8),2)}==set(range(5))
# w exponent in Z/48. Each stratum is either open, a curve, or a point.
records=[]
for w in [0,24,12,36]:
    groups=Counter()
    for a,b in product(range(48),repeat=2):
        values=[a-2*b,a-w,b-2*a,b-w,2*a,2*b,w,a+b-w-24]
        word=''.join(n for n,z in zip(NAMES,values) if not z%48)
        if valid(word):
            groups[word]+=1
    for word,size in groups.items():
        codim=M.extract([NAMES.index(n) for n in word],(0,1)).rank()
        if codim==2:
            copies=size
        else:
            # For rank one d or e alone (besides t), discard the +1
            # line where p or q is allowed as well. Remaining curves primitive.
            assert size>12
            copies=1
        records.extend([(orbit(word),len(word),2-codim,w)]*copies)
counts=Counter((o,w) for o,r,k,w in records)
target={0:{'t':1,'ft':2,'pdt':2,'dt':2,'tl':1,'fpgqdet':1,'fpdetl':2,
           'ftl':4,'fdt':4,'fgt':2,'det':1},
        24:{'pd':2,'fpd':4,'pgde':2,'pqdel':1},
        12:{'pgel':2},36:{'pgel':2}}
assert counts=={(orbit(n),w):i for w,table in target.items() for n,i in table.items()}
print('X',len(records),len(set(o for o,r,k,w in records)))
assert restrict('pd')==d**2*p**4
assert restrict('pgel')==e*g**2*p**4 and restrict('pdel')==d**2*p**4
assert s.expand(restrict('pqde')-(d*p**2+e*q**2)**2)==0
a=s.symbols('a',nonzero=True)
for w in (1,-1,s.I,-s.I):
    v=F.subs({f:a**3*g if w**2==1 else 0,p:a*q/w,e:-a**2*d,
              t:t if w==-1 else 0,g:g if w**2==1 else 0})
    print(w,s.factor(v))
    if w==1: assert not s.expand(v)
    elif w==-1: assert s.expand(v).coeff(t,4)==1
    else: assert s.expand(v)==4*d**2*a**4*q**4
for I in ['gqdtl','fpetl']:
    assert restrict(I)==t**4
D=[(1,2),(3,0),(6,0),(3,0),(3,0)]
dims=Counter(12+r+k for o,r,k,w in records if o!=orbit('t'))
dims.update(12+r+k for r,k in D)
assert dims=={15:26,16:8,17:1,18:3,19:1}
print('global',sum(dims.values()),sorted(dims.items()))
orbits=set(o for o,r,k,w in records)
assert {x for x in orbits if not any(x!=y and inside(x,y) for y in orbits)}=={
    orbit(k) for k in ('fpgqdet','fpdetl','pqdel','pgel')}
for x,y in combinations(('fpgqdet','fpdetl','pqdel','pgel'),2):
    pairs={orbit(i&j) for i in orbit(x) for j in orbit(y) if valid(i&j)}
    print(x,y,sorted(''.join(sorted(i)) for h in pairs for i in h))
print('PASS: septic sources')
kind=Counter()
for o,r,k,w in records:
    if o==orbit('t'): continue
    word=next(iter(o))
    assert WEIGHTS.extract([NAMES.index(n) for n in word],range(3)).rank()==3-k
    kind['variable' if k else 'scalar' if w%24 else 'other']+=1
kind.update(variable=1,scalar=2,other=2)
assert kind==dict(variable=10,scalar=6,other=23)
non=[124,68,25,16,7,1,1,0,2,2]
rest=[n-dims[15+j] for j,n in enumerate(non)]
assert sum(rest)==207 and rest==[98,60,24,13,6,1,1,0,2,2]
print('PASS: spectrum and conditional subtraction')
PY
python3 computations/verify_septic_twist_classes.py
python3 computations/verify_septic_nakayama.py
~~~
