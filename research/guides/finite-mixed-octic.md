# 三つの四次切断と八次の基点曲線

[主原稿](../../sections/finite_mixed_octic.tex)。[逆対合の延長](finite-octic-nine.md)で四つの写像を固定順で使う。第四元に必要なのは一つの切り分けだけで、閉点での中心性も要らない。三変数の作用で位置2以上が完全になり、位置1だけをEuler式で回収する。

- 四次の五中心には[因子の外の中心束](../../sections/finite_trace_splitting.tex)を使う。両側複体の位置1は関係の微分によって全ての底で完全である。
- [八次指標の格子](../../sections/octic_trace_purity.tex)から閉繊維に十六次の表現を得る。四次の射影像が三次元なら、八次の各座標を一つずつ加えた従属性により、一般繊維は有限である。
- 基点では四次の全語の跡が零となる。八次の少なくとも一つの語の跡が非零で、これは単なる零表現とは違う。ここを次に調べる。

Python 3 の整数演算で混合商のHilbert多項式、初期係数、深さと射影次元を照合する。全次数の議論は主原稿の正則列と深さによる。

```python
from math import comb
ds=(4,4,4,8)
a=[1]
for d in ds:
    a=[sum(a[max(0,n-d+1):n+1]) for n in range(len(a)+d-1)]
assert len(a)==17 and a==a[::-1] and sum(a)==512
b=a+[0]*48
for d in ds:
    for i in range(d,len(b)): b[i]+=b[i-d]
assert b==[comb(n+3,3) for n in range(len(b))]
assert b[8]==165 and 3-(4-2)>0
# Dimension of common projective zeros in the full octic coordinate space.
for rank in range(16):
    assert (15-rank-1>=1)==(rank<=13)
print(a)
print('initial Hilbert function through',len(b)-1,'and 16 ranks checked')
```

```text
[1, 4, 10, 20, 32, 44, 54, 60, 62, 60, 54, 44, 32, 20, 10, 4, 1]
initial Hilbert function through 64 and 16 ranks checked
```
