# 面値から決まる全特異曲線と付加成分

[主原稿](../../sections/quantum_fibre_curves.tex)。[全特異型](graded-fibre-singularities.md)の三次元部分を面値で引き戻す。Python 3 と SymPy で有理関数として三巡回と二重互換を調べ、二重互換では全符号を比較する。続いて単項型で現れる非自明な六群を生成し、恒等以外の各共役類について巡回長と中心化群が巡回の集合に非自明に作用するかを出す。倍率の有限群は一次元トーラスを同型なトーラスに移す。単独互換で固定二文字が交換される場合だけは本文の二変数の商を用いる。

```python
from itertools import combinations, product
import sympy as s
p,b,v,w=s.symbols('p b v w',nonzero=True)
def frame(row):
    q=dict(zip(combinations(range(4),2),map(s.sympify,row)))
    q.update({(j,i):1/t for (i,j),t in q.items()})
    return q
def faces(q):
    def tri(a,b,c):return q[a,b]*q[b,c]*q[c,a]
    return list(map(s.cancel,[tri(1,2,3),tri(0,3,2),tri(0,1,3),tri(0,2,1)]))
def moved(q,g):
    return [q[g[i],g[j]] for i,j in combinations(range(4),2)]
z=frame([p,1/p,b,p,b,b])
assert faces(z)==[p,p,p,p**-3] and moved(z,[1,2,0,3])==[p,1/p,b,p,b,b]
for a,c in product([1,-1],repeat=2):
    q=frame([a,v,w,w,v,c])
    assert faces(q)==[c*w/v]*2+[a*v/w]*2
    assert moved(q,[1,0,3,2])==[a,v,w,w,v,c]
    assert moved(q,[2,3,1,0])==[c,1/w,1/v,1/v,1/w,a]
    assert moved(q,[1,0,2,3])==[a,w,v,v,w,c]
    assert moved(q,[2,3,0,1])==[c,1/v,1/w,1/w,1/v,a]
print('PASS: both fixed families and all signs')
V=tuple(range(4))
def mul(g,h):return tuple(g[i] for i in h)
def generated(gens):
    G={V,*gens}
    while True:
        H=G|{mul(g,h) for g in G for h in G}
        if H==G:return G
        G=H
def pieces(G):
    rem=G-{V}
    out=[]
    while rem:
        g=min(rem)
        C={h for h in G if mul(g,h)==mul(h,g)}
        U={mul(mul(h,g),tuple(h.index(i) for i in V)) for h in G}
        rem-=U
        cycles={frozenset(h[i] for h in generated([g])) for i in V}
        types=tuple(sorted(map(len,cycles)))
        ex=any(frozenset(h[i] for i in t)!=t for h in C for t in cycles)
        out.append((types,ex))
    return sorted(out)
for gens in [[(1,0,2,3)],[(1,0,3,2)],[(1,2,0,3)],[(1,2,3,0)],
             [(1,0,3,2),(1,2,0,3)],[(1,0,2,3),(1,2,3,0)]]:
    G=generated(gens)
    print(len(G),pieces(G))
```

```text
PASS: both fixed families and all signs
2 [((1, 1, 2), False)]
2 [((2, 2), False)]
3 [((1, 3), False), ((1, 3), False)]
4 [((2, 2), True), ((4,), False), ((4,), False)]
12 [((1, 3), False), ((1, 3), False), ((2, 2), True)]
24 [((1, 1, 2), True), ((1, 3), False), ((2, 2), True), ((4,), False)]
```
