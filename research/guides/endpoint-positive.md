# 三直線の分離と全正次元辺の四長さ判定

[主原稿](../../sections/endpoint_positive.tex)。下記を Python 3 で実行する。assert を有効にする。共通後点と交わらない二直線の場合の階数、三次交叉、曲面上の Euler 標数と標準次元を整数で照合する。Euler 標数の交代和は高々二次式なので三つの値で確認できる。幾何学的な議論は主原稿による。

[曲線の場合](endpoint-eighteen.md)に加え、次の二箇所を検査する。

- 三中心があれば二つの三空間を対角に同定し、任意の方向で一定階数の鉛筆を得る。逆側に現れる三中心の直線は既に指定されたテンソル分解の他方の族なので、二つの分解で中間文字の同じ基底を使える。
- 面を射影同型で同定した後は、二次錐でも核の反射性によって一つを除くホモロジーが消える。残る有限長余核は Euler 標数で消える。平面外の評価には二次に捻った複体を使う。

[従来の四長さ判定](../../sections/positive_four_lengths.tex)は9、16、41、49を使う。新しい判定は7、18、24、39であり、最大次数は39に下がる。最小の一様上界を主張しない。四辺有限の場合の正則性には別の条件が必要である。

```python
from math import comb
# Allowed ranks of the two images in the kernel at a common successor
common=[(i,j,r) for i in (3,4) for j in (3,4) for r in (3,4)
        if max(i,j)<=6-r]
assert common==[(3,3,3)]
print(common)
skew=[(i,j) for i in (3,4) for j in (3,4) if i+j<=6]
assert skew==[(3,3)]
print(skew,3*3,4)
# Euler characteristics, including the singular quadric
for name,P in [('plane',lambda t:(t+1)*(t+2)//2),('quadric',lambda t:(t+1)**2)]:
    values=[sum((-1)**r*comb(4,r)*P(n-r) for r in range(5)) for n in range(3)]
    assert not any(values)
    print(name,values)
for m in (7,18,24,39):print(m,comb(m+3,3))
```

```text
[(3, 3, 3)]
[(3, 3)] 9 4
plane [0, 0, 0]
quadric [0, 0, 0]
7 120
18 1330
24 2925
39 11480
```
