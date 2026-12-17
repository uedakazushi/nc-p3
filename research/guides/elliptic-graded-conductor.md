# 通常商の局所環と導手

[主原稿](../../sections/elliptic_graded_conductor.tex)。[量子境界](elliptic-graded-boundary.md)の二つの通常商への正規化を検証する。次は Python 3.10 以降と SymPy での独立検算である。

* 六係数を独立にして、ガウス有理数体上の特性多項式を積と比較する。巡回番号を使い、時計行列のねじれの指数だけを4で還元する。
* フェルマー点で使う全64語を巡回移動と文字の一斉加算で生成し、一次方向と残る語を照合する。安定群の独立な四乗根作用について、次数4と6の積の指数条件を調べる。法束の切断を持ち上げる証明は主原稿にある。
* 六コピーと六つの交代記号の縮約は整数の符号付き和である。各記号への既出文字集合を4ビットとし、コピーを順に一つずつ加える。重複を捨て、既出文字のうち追加した文字より大きなものの個数だけ符号を反転する。これで全順列を尽くし、同じ状態での以後の値を再利用できる。

```python
import sympy as s
from itertools import combinations
h,d,e,r,p,q=s.symbols('h d e r p q')
I=s.I
words={}
for c,v in zip((h,d,e,r,p,q),((0,0,0,2),(0,0,1,1),(0,1,0,1),(0,1,3,2),(0,1,2,3),(0,3,2,1))):
 for i in range(4):
    for j in range(4):
        w=tuple((b+i)%4 for b in (v[j:]+v[:j]))
        assert words.setdefault(w,c)==c
pairs=list(combinations(range(4),2))
def perm(v):
 return (-1)**sum(a>b for i,a in enumerate(v) for b in v[i+1:])
def wedge(x,t):
 C=s.zeros(6)
 for w,c in words.items():
    u,v=tuple(w[i] for i in t[:2]),tuple(w[i] for i in t[2:])
    if u[0]==u[1] or v[0]==v[1]:continue
    b=tuple(i for i in range(4) if i not in v)
    C[pairs.index(tuple(sorted(u))),pairs.index(b)]+=perm(u)*perm(v+b)*c*I**(-x*sum(i*a for i,a in enumerate(w))%4)
 return C
l=I*(p-q)/2
u,v=r-d,r+d
b,c=(p+q)/2-e,(p+q)/2+e
R,S=u-b,v-c
t=s.Symbol('t')
for x,roots in [(1,[2*I*t0 for t0 in (l+u,l+v,u+v) for _ in range(2)]),(0,[0,0,2*R,-2*R,2*S,-2*S])]:
    C=wedge(x,range(4))
    assert s.expand(C.charpoly(t).as_expr()-s.prod(t-m for m in roots))==0
K=s.zeros(4)
for w,a in words.items():
    for j in range(4):
        z=w[1:]+(j,)
        if len(set(z))==4:K[w[0],j]+=a*perm(z)
print('K',K.diagonal())
print('wedge PASS')
from collections import Counter
for w,a in words.items():
    z=tuple((j-i)%4 for i,j in enumerate(w))
    if a==p:
        assert len(set(z))==1
    if a in (h,d,r):
        j=next(i for i in z if z.count(i)==2)
        rel=tuple((i-j)%4 for i in z)
        assert sorted(rel)==[0,0,1,3]
        assert a=={(0,0,1,3):r,(0,0,3,1):d,(0,1,0,3):h,(0,3,0,1):h}.get(next(rel[k:]+rel[:k] for k in range(4) if (rel[k:]+rel[:k])[:2]==(0,0) or (rel[k:]+rel[:k])[::2]==(0,0)))
    if a in (e,q):assert len(set(z))==2
for ns in ((1,1,1,1),(0,1,2,3)):
    assert all((2*ns[j]+ns[j-1]+ns[(j+1)%4])%4==0 for j in range(4))
print('Fermat words PASS')
from itertools import permutations
from functools import lru_cache
def value(rows):
 @lru_cache(None)
 def rec(j,seen):
    if j==len(rows):return 1
    tot=0
    for cols in permutations(range(4)):
        nxt=list(seen)
        t=1
        for i,c in zip(rows[j],cols):
            if seen[i]>>c&1:break
            t*=(-1)**((seen[i]>>(c+1)).bit_count())
            nxt[i]|=1<<c
        else:tot+=t*rec(j+1,tuple(nxt))
    return tot
 return rec(0,(0,)*len(rows))
print(value([[i for i in range(6) if i//2!=j//2] for j in range(6)]))
```

```text
K Matrix([[-p + q, p - q, -p + q, p - q]])
wedge PASS
Fermat words PASS
3072
```
