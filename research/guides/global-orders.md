# 全忘却ファイバーでの大位数判定

[証明](../../sections/global_large_orders.tex)の有限検査。Python 3 と python-flint のみで動く。
四つの基底文字、非順序二文字対の差、法 n の単元倍と平行移動を除いた全重みを取る。
二次関係の重複度は全範囲を取り、空の重みは零のみ。次数12までの群環係数は棄却にだけ使う。
一重の関係では全順序対の二個以上の部分集合を尽くし、二重ブロックは隣接回転から復元する。
全係数は非零変数の単項式で、指数行の演算は整数上。標数零代数閉体で
4n 乗根の指数を法 4n で取り、全 m を検査する。基礎体上の近似や特定素数での階数を使わない。
free は巡回式に残った台ごとに、射影位数・語数・変数数・階数・共通指数・欠けた対を示す。
counts の空タプルはどの m も残らなかった台。最後の通常同型類の存在には
[三次元接点の全表示](flag-orders.md)の独立な構成を用いる。

```python
from itertools import product, combinations, combinations_with_replacement as cwr
from math import gcd
from collections import Counter
from flint import fmpz_mat as Z

pairs = list(cwr(range(4),2))
roots = sorted({tuple(b.count(j)-a.count(j) for j in range(3))
                for a,b in combinations(pairs,2)})
def dets(D):
    return [abs(int(Z(list(B)).det())) for B in combinations(D,3)]
print(len(roots),max(dets(roots)))
def spectra(n):
    for v in cwr(range(n),4):
        if v[0] or gcd(*v,n)!=1:continue
        if min(tuple(sorted((a*x+b)%n for x in v))
               for a in range(n) if gcd(a,n)==1 for b in range(n))!=v:continue
        D=[r for r in roots if sum(x*(y-v[-1]) for x,y in zip(r,v))%n==0]
        if any(dets(D)):yield v

def koszul(n,v,L,d):
    h=[[1]+[0]*(n-1)]
    for i in range(1,13):
        def p(a,b):return h[a][b%n] if a>=0 else 0
        h.append([sum(p(i-1,j-x)+p(i-3,j-L+x) for x in v)
                  -sum(r*p(i-2,j-x) for x,r in enumerate(d))
                  -p(i-4,j-L) for j in range(n)])
        if min(h[-1])<0:return False
    return True

def mults(n,v):
    cap=[sum((a+b)%n==j for a,b in product(v,repeat=2)) for j in range(n)]
    for L in range(n):
        lifts=[m for m in range(4*n) if (m+L)%n==0 and 4*n//gcd(m,4)>12]
        if not lifts:continue
        for d in product(*(range(max(1,c)) for c in cap)):
            if sum(d)!=6:continue
            if any(d[j]!=d[(L-j)%n] or ((2*j-L)%n==0 and d[j]%2)
                   for j in range(n)):continue
            if any(sum(not d[(a+b)%n] for b in v)>1 for a in v):continue
            if koszul(n,v,L,d):yield L,d,lifts

def rot(w):return w[1:]+w[:1]
def supports(n,v,L,d):
    J=[j for j in range(n) if d[j]==1]
    def choices(j):
        A=[p for p in product(v,repeat=2) if sum(p)%n==j]
        return [B for l in range(2,len(A)+1) for B in combinations(A,l)]
    for P0 in product(*map(choices,J)):
        P=dict(zip(J,P0))
        A=sorted(set().union(*P0))
        S={a+b for j in J for a in P[j] for b in P[(L-j)%n]}
        T={rot(w) for w in S if d[sum(w[1:3])%n]==2}
        W=S|T
        if any(rot(w) not in W for w in W):continue
        if Z([list(r) for r in {tuple(w.count(i) for i in v) for w in W}]).rank()<4:continue
        active={w[:2] for w in W}
        if any(sum((x,y) in active for y in v)<3 or
               sum((y,x) in active for y in v)<3 for x in v):continue
        yield J,A,sorted(T),sorted(W)

def solve(n,v,J,A,T,W,lifts):
    def row(w):
        return ([int(sum(w[:2])%n==i) for i in J]+
                [int(p==w[:2])+int(p==w[2:]) for p in A]+
                [int(w==t) for t in T])
    R=Z([[a-b for a,b in zip(row(w),row(rot(w)))] for w in W])
    H,U=R.hnf(transform=True)
    assert H==U*R and abs(U.det())==1
    rhs=U*Z([[1,4*w[0]+2*n] for w in W])
    good=[m for m in lifts if all((i*m+j)%(4*n)==0
           for (i,j),r in zip(rhs.tolist(),H.tolist()) if not any(r))]
    if good:
        assert R.ncols()-R.rank()==4+len(J)
        assert all(abs(t)<=1 for t in R.snf().entries())
        print('free',n,len(W),R.ncols(),R.rank(),good,
              sorted(set(product(v,repeat=2))-{w[:2] for w in W}))
    return good

for n in range(5,9):
    for v in spectra(n):
        print('spectrum',n,v)
        if n==5:v=(1,2,3,4)
        assert len(set(v))==4
        for L,d,lifts in mults(n,v):
            print('mult',L,d,lifts)
            assert max(d)==1 or (n==5 and L==0 and d==(2,1,1,1,1))
            print('counts',Counter(tuple(solve(n,v,*u,lifts)) for u in supports(n,v,L,d)))
```

出力

```text
27 8
spectrum 5 (0, 1, 2, 3)
mult 0 (2, 1, 1, 1, 1) [5, 15]
free 5 40 25 17 [5, 15] [(3, 3)]
free 5 40 25 17 [5, 15] [(1, 1)]
free 5 40 25 17 [5, 15] [(4, 4)]
free 5 40 25 17 [5, 15] [(2, 2)]
counts Counter({(5, 15): 4, (): 1})
spectrum 6 (0, 1, 2, 3)
mult 3 (1, 1, 1, 1, 1, 1) [3, 9, 15, 21]
counts Counter({(): 4})
spectrum 6 (0, 1, 2, 4)
mult 1 (1, 1, 1, 1, 1, 1) [5, 11, 17, 23]
counts Counter({(): 6})
mult 3 (1, 1, 1, 1, 1, 1) [3, 9, 15, 21]
counts Counter({(): 1})
mult 5 (1, 1, 1, 1, 1, 1) [1, 7, 13, 19]
counts Counter({(): 1})
spectrum 7 (0, 1, 2, 4)
mult 0 (0, 1, 1, 1, 1, 1, 1) [7, 14, 21]
free 7 36 21 11 [7, 14, 21] [(0, 0)]
counts Counter({(7, 14, 21): 1})
spectrum 8 (0, 1, 2, 4)
mult 1 (1, 1, 0, 1, 1, 1, 1, 0) [7, 15, 23, 31]
counts Counter()
mult 3 (1, 1, 1, 1, 0, 1, 1, 0) [5, 13, 21, 29]
counts Counter()
mult 5 (1, 1, 1, 1, 1, 1, 0, 0) [3, 11, 19, 27]
counts Counter({(): 1})
mult 7 (0, 1, 1, 1, 1, 1, 1, 0) [1, 9, 17, 25]
counts Counter()
```
