# 滑らかな反対曲線での接触の重複

[平行移動核と全交叉](../../sections/walsh_period_incidence.tex)、
[二反転の五成分](walsh-period-one.md)、[周期二の七成分](walsh-period-two.md)。

法四の二次元加群で l=(1,0) を固定する。全ての部分群は高々二生成である。
順序を保つ平行移動群 K と鉛筆上の射影核 J を動かす。J の位数が四なら完全系の議論を使い、
K が全群なら二乗がスカラー、それ以外では K/J が巡回であることを課す。
二反転の場合は 2K が J に含まれる。正の反転を替える操作も調べる。

二法線の指標は原始四乗根の指数で表す。全部分群で二生成元の値を全て動かし、
補題 walsh-two-elliptic の制限を課す。第五行の表外の場合の包含も使う。
反転がある場合は 2a の四選択を動かし、反転の全剰余類で指標を照合する。
候補がこれ以上ないことの有限検査である。実現、既約性、次元、局所環は本文で証明する。

~~~sh
python3 -P - <<'PY'
from itertools import product
def add(x,y):
    return ((x[0]+y[0])%4,(x[1]+y[1])%4)
def dbl(x):
    return add(x,x)
def lin(i,x,j,y):
    return ((i*x[0]+j*y[0])%4,(i*x[1]+j*y[1])%4)
E=list(product(range(4),repeat=2))
O=(0,0)
T=frozenset(map(dbl,E))
L=(1,0)
B=dbl(L)
sub={}
for x,y in product(E,repeat=2):
    K=frozenset(lin(i,x,j,y) for i,j in E)
    sub[K]=(x,y)
assert len(sub)==15
def pairs():
    for K in sub:
        for J in sub:
            if not (J<=K and len(J)<=4): continue
            if len(J)==4 and K!={x for x in E if dbl(x) in J}: continue
            if len(K)==16:
                if J!=T: continue
            elif not any({add(z,lin(i,x,0,O)) for z in J for i in range(4)}==K for x in K):
                continue
            yield K,J
def cyclic(x):
    return {lin(i,x,0,O) for i in range(4)}
def double_rows(K,J,l):
    def row(x):
        if x in T: return 1 if x==B else 2
        if dbl(x)!=B: return 5
        return 3 if l in cyclic(x) else 4
    return tuple(sorted({row(x) for x in K-J}))
overlaps=set()
for K,J in pairs():
    if not all(dbl(x) in J for x in K): continue
    rows=double_rows(K,J,L)
    assert all(double_rows(K,J,add(L,dbl(z)))==rows for z in J)
    if len(rows)>1: overlaps.add(rows)
assert overlaps=={(1,2),(1,2,5),(2,3),(2,4),(3,4,5)}
print('X',sorted(overlaps))
def characters(K):
    x,y=sub[K]
    for a,b in product(E,repeat=2):
        h={}
        for i,j in E:
            k=lin(i,x,j,y)
            v=lin(i,a,j,b)
            if h.setdefault(k,v)!=v: break
        else: yield h
U,V,W=(2,0),(0,2),(2,2)
def allowed(x,J):
    if x==O: return [O]
    if x in T: return [W if (x==B)!=(x in J) else O]
    same=dbl(x)==B
    if dbl(x) in J:
        return [O,W] if same else [(1,3),(3,1)]
    return [(1,1),(3,3)] if same else [U,V]
def refl(c):
    return U if c==O else V if c==B else O
def supports(K,J,h):
    r=set()
    for x in K:
        if x in T and h[x]==W: r.add(3 if x==B else 4)
        if x not in T and h[x]==W and x not in J: r.add(5)
        if h[x] in (U,V): r.add(6 if h[x]==U else 7)
    if 5 not in r and any(x not in T and h[x]==W for x in K): return
    yield r
    for c in T:
        images={x:refl(add(c,dbl(x))) for x in K}
        if all(images[x]==add(refl(c),h[x]) for x in K):
            yield r|{i for i,v in [(1,U),(2,V)] if v in images.values()}
contacts=set()
for K,J in pairs():
    for h in characters(K):
        if all(h[x] in allowed(x,J) for x in K):
            for r in supports(K,J,h):
                contacts.add(tuple(sorted(r)))
print('Y',sorted(contacts))
assert contacts=={(),*((i,) for i in range(1,8)),(1,2,5),(1,6),(2,7),(3,4),(3,4,6,7),(4,5)}
print('PASS: 15 subgroups, 5 and 6 multiple supports')
PY
~~~
