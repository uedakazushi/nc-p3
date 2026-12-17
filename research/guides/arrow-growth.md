# 四本の矢の積と変数上界

[証明](../../sections/middle_arrow_four_growth.tex)・[一始点への縮約](cyclic-middle.md)。
以下は Python 3 の整数演算だけで行う。正則かつ有限商の必要条件を検算する。
自由基底の該当剰余類での累計から、七文字と一文字の次元の和が64となる。
最小反例の次元は左右の直交を使って有限範囲に入り、二つの独立な矢を掛けた像の
交叉の評価でさらに絞れる。各次元での矛盾は本文で証明する。
費用の漸化式は一、二、三増分の全ての順列を最後の増分で分けて最大を取る。
四増分は探索次元ごとに許される全回数を列挙する。上界の達成は仮定しない。

```python
from itertools import product
from math import comb, gcd
D=[sum(sum(t)==j for t in product(range(4),repeat=4)) for j in range(13)]
assert D[3]+D[7]==60 and D[1]==4
print('filtered ranks',[sum(D[r:n+1:4]) for n in range(9) for r in [n%4]])
E=[]
for e in range(2,65):
    if 2*e+3>64: continue
    assert 2*(e+3)-5<=62 and gcd(gcd(e,e+3),64)==1
    if 2*e-1<=e+3:E.append(e)
assert E==[2,3,4]
print('possible minimal dimensions before rigidity',E)
assert sum(i+j==6 for i,j in product(range(4),repeat=2))==1
cost=[0]
for n in range(1,41):
    cost.append(max(cost[n-r]+v for r,v in enumerate((0,0,2,10)) if 1<=r<=n))
for s in (3,2,1):
    print('search',s,max(cost[40-4*l]+44*l for l in range(2//s+1)))
```

```
filtered ranks [1, 4, 10, 20, 32, 44, 54, 60, 63]
possible minimal dimensions before rigidity [2, 3, 4]
search 3 130
search 2 164
search 1 190
```
