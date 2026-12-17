# 正規四元商の検査

[前提と必要性](../../sections/normal_socle_cut.tex)の順次正規性と頂点対角性を先に確認する。
打切り商で各始点の最上次元と片側ソクルを調べる。ここまで通れば
[検査点の定理](../../sections/normal_profile_three.tex)で指定した高々三次数で
全頂点の合計次元を上から調べればよい。全次数への移行は最初の差の符号と
Euler式の二次モーメント、[商からの復元](../../sections/quotient_socle_recognition.tex)による。

右自由分解での持ち上げの向きは、量子平面 xy = 2yx において g = x^4 とすると区別できる。
σ(y) = 16y であり、g(y/16) = yg となる。右作用を通常のものに移す写像は σ である。
両側加群として自明な捩れとは限らない。

以下を Python 3 で実行する。前半は有理数上の単項式の比較、後半は各次数が頂点数の
1〜6倍の順序付き四組で、積公式と検査箇所数別の集計を整数で検算する。
正規性や正則性を有限標本から推定する用途には使わない。

```python
from fractions import Fraction as F
from itertools import combinations, product
# coefficient times x^i y^j
def mul(u,v):
    a,i,j=u
    b,k,l=v
    return a*b*F(2)**(-j*k),i+k,j+l
def twist(u,n):
    a,i,j=u
    return a*F(16)**(n*j),i,j
g=1,4,0
for i,j in product(range(5),repeat=2):
    v=1,i,j
    assert mul(g,twist(v,-1))==mul(v,g)
    assert (mul(g,twist(v,1))==mul(v,g))==(j==0)
    for h,l in product(range(4),repeat=2):
        u=1,h,l
        assert twist(mul(u,twist(v,-1)),1)==mul(twist(u,1),v)
print("lift and right action OK")
def conv(a,b):
    t=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            t[i+j]+=x*y
    return t
counts=[0]*4
for r in (2,4):
    for d in product(range(r,7*r,r),repeat=4):
        N=sum(d)
        h=[r]
        f=[r]
        for a in d:
            h=conv(h,[1]*a)
            f=conv(f,[1]+[0]*(a-1)+[-1])
        assert h==h[::-1] and f==f[::-1]==conv(h,[1,-4,6,-4,1])
        t={a+b-1 for a,b in combinations(d,2) if 2*(a+b)<N}
        assert all(0<=i<len(h) for i in t)
        counts[len(t)]+=1
        if len(set(d))==1: assert not t
        if len(set(d))==2:
            a,b=sorted(set(d))
            assert t=={a+(b if d.count(a)==1 else a)-1}
        if d==(4,8,12,20): assert t=={11,15,19}
print(sum(counts),counts)
```

```text
lift and right action OK
2592 [12, 564, 1632, 384]
```
