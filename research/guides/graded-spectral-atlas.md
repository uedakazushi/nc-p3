# 真の中山の全像と共通の有限表

[主原稿](../../sections/graded_spectral_atlas.tex)。[合流による復元](graded-spectral-collisions.md)と違い、ここでは全成分への所属を同時に保つため、二文字の積の一致を全て保つ。一つの交叉成分だけでの上界21、周期一の添字像だけを覆う最小数13とは目的が異なる。

Python 3.9 以上の標準ライブラリだけを使う。次のブロックをそのまま実行する。全ての検査値は最後の集合 `tests` に入り、各組は共通位数と原始根に対する四つの指数である。根の組を表示するには最後に `print(sorted(tests))` を加える。

* 有理数の整数を法とする剰余で根を表す。曲線は方向を原始化して平行移動の重複を除く。正規化用の小さな整数ベクトルの探索は一つ見つければ十分で、見つからなければ停止する。
* 零次元では全ての二文字の重複度以下の逆指標三対を許す。十二次までの非負性を課すと六条件に入るものに一致する。実現の証明は独立で、[三文字の検算](spectral-pairs.md)の番号4、5、27、28などを使う。
* 次元二の六つは同じ根、逆符号二型、二対の積が正負一の二型、平方と積の一致の順である。次元三とともに三十七乗根を使い、指定した二文字の積の一致の階数を照合する。

```python
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as multisets, permutations, product
from math import gcd, lcm
from collections import Counter
I=range(4)
P=list(multisets(I,2))
W=list(multisets(I,4))
def rank(p,w):
    diff=[]
    for a,b in combinations(P,2):
        i,j=a
        k,l=b
        if (p[i]+p[j]-p[k]-p[l])%1 or w[i]+w[j]!=w[k]+w[l]:continue
        r=[a.count(x)-b.count(x) for x in range(3)]
        for v in diff:
            h=next(x for x in range(3) if v[x])
            r=[v[h]*u-r[h]*y for u,y in zip(r,v)]
        if any(r):diff.append(r)
    return len(diff)
def lifts(p,w):
    s={sum(p[i] for i in a)%1 for a in W if not sum(w[i] for i in a)}
    for c in s:
        for j in I:yield tuple((x+(j-c)/4)%1 for x in p)
def linekey(w,q):
    b=next(v for v in product(range(-3,4),repeat=4) if sum(x*y for x,y in zip(w,v))==1)
    out=[]
    for perm in permutations(I):
        if tuple(w[i] for i in perm) not in (w,tuple(-x for x in w)):continue
        s=sum(x*q[i] for x,i in zip(b,perm))
        out.append(tuple((q[i]-x*s)%1 for x,i in zip(w,perm)))
    return min(out)
def candidates():
    z=(0,0,0,0)
    for m in range(1,9):
        for u in multisets(range(m),3):
            if gcd(m,*u)!=1:continue
            p=(F(0),)+tuple(F(x,m) for x in u)
            if rank(p,z)==3:
                for q in lifts(p,z):yield z,tuple(sorted(q))
    for a in ('0124','0123','0012','0112','0001','0011'):
        v=list(map(int,a))
        d=gcd(*(4*x-sum(v) for x in v))
        w=tuple((4*x-sum(v))//d for x in v)
        free=[i for i in range(1,4) if i!=v.index(1)]
        for m in range(1,5):
            for u in product(range(m),repeat=2):
                if gcd(m,*u)!=1:continue
                p=[F(0)]*4
                for i,x in zip(free,u):p[i]=F(x,m)
                if rank(p,w)!=2:continue
                for q in lifts(p,w):yield w,linekey(w,q)
S=set(candidates())
def positive(n, x, relations):
    history = [[1]+[0]*(n-1)]
    steps = [x, relations, [-a for a in x], [0]]
    for degree in range(1, 13):
        result = [0]*n
        for j, chars in enumerate(steps[:degree], 1):
            for i, m in enumerate(history[-j]):
                for a in chars:
                    result[(i+a) % n] += m if j % 2 else -m
        if min(result) < 0:
            return False
        history.append(result)
    return True
def ints(p):
    n=lcm(*(c.denominator for c in p))
    return n,tuple(int(c*n) for c in p)
def possible(p):
    n,x=ints(p)
    pairs=Counter((a+b)%n for a in x for b in x)
    vals=[i for i in range(n//2+1) if pairs[i] and pairs[-i%n]]
    for b in multisets(vals,3):
        R=tuple(i for j in b for i in (j,-j%n))
        mult=Counter(R)
        if any(mult[i]>pairs[i] for i in mult):continue
        if not positive(n,x,R):continue
        return True
    return False
def locus(w,p):
    h=sum(p)%1
    if not h:return 'plus'
    if h==F(1,2):
        if any(w[i]==w[j] and (p[i]-p[j])%1==h for i,j in combinations(I,2)):return 'minus'
    if h.denominator in (3,4):
        for i,j,k in permutations(I,3):
            if w[i]==w[j]==w[k] and (p[j]-p[i])%1==h and (p[i]-p[k])%1==h:return str(h)
    return '-'
def dot(p,w):
    return tuple((a+F(b,37))%1 for a,b in zip(p,w))
tests=set()
counts=Counter()
def add(p):
    n,x=ints(p)
    tests.add((n,tuple(sorted(x))))
for w,p in sorted(S):
    r=int(any(w))
    c=locus(w,p)
    if not r:assert possible(p)==(c!='-')
    if c=='-':assert not r;continue
    q=dot(p,w)
    assert rank(q,(0,)*4)==3-r
    counts[r,c]+=1
    add(q)
print('candidates',Counter(int(any(w)) for w,p in S))
for r in range(2):
    print(r,[counts[r,k] for k in ('plus','minus','1/3','2/3','1/4','3/4')])
half=F(1,2)
for w,p in [
    ((1,1,5,-7),(0,0,0,0)),
    ((1,1,5,-7),(0,half,0,half)),
    ((1,1,5,-7),(0,half,0,0)),
    ((1,-1,5,-5),(0,0,0,0)),
    ((1,-1,5,-5),(0,half,0,half)),
    ((1,6,-4,-3),(0,0,0,0)),
    ((-11,-7,1,17),(0,0,0,0))]:
    q=dot(p,w)
    assert rank(q,(0,)*4)==int(w[0]==1)
    add(q)
print('spectra',len(tests),'orders',sorted(Counter(n for n,x in tests).items()))
assert len(tests)==221
```

```text
candidates Counter({0: 332, 1: 34})
0 [63, 43, 8, 8, 29, 29]
1 [21, 9, 1, 1, 1, 1]
spectra 221 orders [(1, 1), (2, 4), (3, 3), (4, 18), (5, 1), (6, 7), (7, 2), (8, 19), (10, 1), (12, 10), (14, 2), (16, 26), (20, 2), (24, 16), (28, 4), (32, 64), (37, 10), (74, 14), (111, 3), (148, 10), (296, 4)]
```
