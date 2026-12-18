# 曲線射影での四つの長さの判定

[主原稿](../../sections/endpoint_eighteen.tex)。下記を Python 3 で実行する。assert を有効にする。a は一次元の支持に入る三次交叉の次元、k,h は二次関係の交叉次元である。逆向きのときは語順を反転する。最初の表では一次元端支持を二点以上が共有する場合の四文字次元を出す。次に k=2, a=1 のときの下界と標準値を出す。三次交叉は四次元、二次関係は六次元なので、この整数範囲で全候補を含む。

[両側中心](endpoint-seven-growth.md)の三つの長さと合わせて端支持の下界と中心の一意性を得る。[分岐排除](corridor-direct.md)のうち自己対応と一次変形は使わない。二直線列では中央支持の制限が二次元であることから二つの三関係空間の直和による矛盾を使う。曲線射影があるときに限り正次元判定の十分性で全次数に移す。

全ての始点で標準値以下かを検査する。四辺有限の場合にはこの議論で全次数AS性は判定できない。曲面を含む拡張には[三直線の分離](endpoint-positive.md)を使う。

```python
from math import comb
from itertools import product
q=comb(21,3)
cases=[(a,k,a*(10+4*k-a)-k*(6+k)) for a,k in product(range(2,5),range(2,4))]
print(cases)
assert min(c[2] for c in cases)==13
assert min(b**4*(6+k) for a,k,b in cases)>q
assert 6**4*7>q
# r is the rank of the projection of the cubic overlap
paths=[]
for h,r in product(range(1,7),range(5)):
    if 6-h>3*r:continue
    b=4*3*2-4*2-3*(6-h)+r
    left=8-(6-h)
    right=48-4*4-3*6+3
    paths.append((left*b**3*right,h,r,b))
print(min(paths),q)
assert min(paths)==(1377,1,2,3)
assert 1377>q
for m in [7,18,24,39]:print(m,comb(m+3,3))
```

```text
[(2, 2, 16), (2, 3, 13), (3, 2, 29), (3, 3, 30), (4, 2, 40), (4, 3, 45)]
(1377, 1, 2, 3) 1330
7 120
18 1330
24 2925
39 11480
```
