# 両側中心の七文字の下界

[主原稿](../../sections/endpoint_seven_growth.tex)。下記を Python 3 で実行する。assert を有効にする。k,l は両側の関係の交叉次元で、各端を評価したときの階数下界から2以上4以下である。各挿入の次元が8以下なので j は0以上8以下で足りる。最初の配列は一つの支持を二点以上が共有するときの四文字下界である。以後の出力は長さ、下界、標準値の順である。

内側商の次元が小さいとき、三次元の局所代数で独立な核ベクトルを三本持ち上げる。三文字商の表示で関係数を三つ減らせるので、任意の有限加群をテンソルしても次元は少なくとも七倍となる。左右の積に同じ計算を繰り返す。平坦性を仮定せず、特殊化での階数の向きを逆に使うこともない。

[分岐排除](corridor-direct.md)では、従来の両側中心の自己対応と一次変形を本節の系で置き換えられる。直線ファイバーがあるときの逆支持の上界3には引き続き[孤立中心の命題](../../sections/isolated_branch_blocks.tex)を使う。標準次元による有限検査は両側中心だけを排除し、それだけでAS性を結論しない。

```python
from itertools import product
from math import comb
def check(m,q):
    v=comb(m+3,3)
    assert q>v
    print(m,q,v)
blocks=[a*(4*k-a)-k*(2+k) for a,k in product(range(2,5),repeat=2)]
print(blocks)
check(24,min(blocks)**6)
def pad(k,u):
    slots=2*4*4
    relations=4*(6-k)+12
    lift=4-u
    return slots-relations+lift
assert pad(2,1)==7
for k,l in product(range(2,5),repeat=2):
    for j in range(9):
        b=2*(k+l)-8+j
        if b<=1:assert k==l==2 and j<=1
        else:assert pad(k,1)*pad(l,1)*b**8>=12544
check(39,pad(2,1)**2*2**8)
check(7,3*pad(2,1)**2)
```

```text
[4, 5, 4, 7, 12, 15, 8, 17, 24]
24 4096 2925
39 12544 11480
7 147 120
```
