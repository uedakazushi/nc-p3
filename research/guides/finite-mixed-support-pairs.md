# 支持長二の反対積の対合

[主原稿](../../sections/finite_mixed_support_pairs.tex)。[全点の有限性](finite-cofactor-quadric-exclusion.md)から反対二位置で同時に共線な長さ三を排除する。[一次式の倍空間の不一致](../../sections/finite_veronese_compounds.tex)を二解および無限小変形の排除に使う。対合の構成には点環の被約性を要しない。

Python 3 と SymPy で消滅の恒等式を整数係数で確認し、二十の全整数分割について曲線状の局所環の長さ二の商を数える。出力の第一行は分割数、最大の選択数、対の上界。第二行は共有点での位数評価の検査数で、零の位数を局所長で打ち切る。上界を達成する配置の存在は主張しない。

```python
from sympy import symbols, expand
from itertools import product
from math import comb
l,m,b,d,a,c=symbols('l m b d a c')
e=l*d-m*b
assert expand(c*e-l*(d*c-m*a)+m*(b*c-l*a))==0
assert expand(a*e-d*(l*a-b*c)+b*(m*a-d*c))==0
def partitions(n,maxpart):
    if n==0:yield ()
    for k in range(1,min(maxpart,n)+1):
        for p in partitions(n-k,k):yield (k,)+p
counts=[]
for p in partitions(20,20):
    pairs=comb(len(p),2)+sum(v>=2 for v in p)
    assert pairs<=comb(20,2)
    counts.append(pairs)
print(len(counts),max(counts),max(counts)//2)
checks=0
for n in range(2,21):
    for t in range(1,min(2,n-1)+1):
        for u,v in product(range(1,n+1),repeat=2):
            order=min(n,u+n-t,v+n-t)
            assert n-order<t
            checks+=1
print(checks)
```

```text
627 190 95
5734
```
