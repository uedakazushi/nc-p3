# 共通最大指数と捩れ

[原稿](../../sections/finite_failure_smith.tex)では[グラフの局所係数](finite-failure-volume.md)を
離散付値環上で測る。一般点はAS、特殊点も[三検査](finite-failure-purity.md)を通るとする。
原始四次式の値が単元で、長さ8の第三検査を通るように方向を選ぶ。

* 一始点の長さ12で四元の商を作り、自由部分の原始汎関数を取る。
  巡回で全始点に移し、長さ6同士と長さ7・5の対合のSmith標準形を求める。
  最大の付値は八行列に共通である。
* 最大値を e とすると、一様化元の e 乗が四元商の捩れを全次数で消す。
  長さ13以上では自由部分がない。特殊ファイバーの消滅を意味するのは e が零の場合である。
* 既知の四因子はこの開集合を避ける。正の指数を持つ族があれば新因子を得る。
  次は指数 e の基本因子に対応する部分と矢の作用を調べる。

## 検算

以下を Python 3 で実行する。双対の次数、各しきい値を超えるかの二値の全256組、
後半の余核に寄与する最後の次数と付値上界を整数で確認する。
任意の二整数は全ての整数しきい値で比較できる。どのしきい値でも同じ巡回不等式を使う。

```python
from itertools import product
from math import comb
def d(n):
 return sum((-1)**j*comb(4,j)*comb(n-4*j+3,3) for j in range(n//4+1))
assert [d(i) for i in range(5,9)]==[40,44,40,31]
assert 454==4*165-6*35+4
assert (d(8)-1)*d(6)+d(6)-1==1363
for n in range(8,15):
 assert [12-(n-j) for j in (2,1,0)]==[16-n-i for i in (2,3,4)]
for data in product(range(2),repeat=8):
 if all(data[(i+1)%8]<=data[i] for i in range(8)):
  assert len(set(data))==1
print('dual positions 8..14, threshold cycle 256, upper coefficient',1363)
```

```text
dual positions 8..14, threshold cycle 256, upper coefficient 1363
```
