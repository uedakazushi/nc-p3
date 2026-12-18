# 欠損点での新交叉定理と跡曲線

[主原稿](../../sections/finite_trace_intersection.tex)。[全語の跡](finite-trace-at-infinity.md)の代数を錐の上で局所化する。閉点で一つの頂点が欠ける型を扱う。新交叉定理は外部の標準定理を用い、ここで再証明しない。

- 十六本の経路の跡対合が可逆な隅から階数一の冪等元を取る。残りの隅では矢そのものの特殊化に先立ち、経路の積の跡で三つずつの基底を分離する。
- 正規化とエタール局所化の後、穴での一つの直線束を行列式の四乗根で自明化する。行列を延ばした後も最後の行と列の全ての積は極大イデアルにある。
- 欠損点が基点集合の成分の一般点なら、局所次元が5以上では新交叉定理に反する。一般点が頂点単純を含まない成分の特殊点に対し同じ局所次元の上界を主張していない。孤立した基点を全て禁止する主張でもない。

以下は Python 3 の整数演算。終点ごとの行列式の符号付き指数と次元式の境界を照合する。全次元の結論は主原稿の不等式による。

```python
from math import comb,gcd
coef=[(-1)**i*comb(4,i) for i in range(5)]
for q in range(4):
    mult=[sum(coef[i] for i in range(5) if (j-i)%4==q) for j in range(4)]
    assert mult[(q+1)%4]==-4 and gcd(*mult)==2
    print(q,mult)
for c in range(2,101):
    for t in range(c+5):
        assert (c+3-t<=4)==(t>=c-1)
print('dimension boundary checked')
```

```text
0 [2, -4, 6, -4]
1 [-4, 2, -4, 6]
2 [6, -4, 2, -4]
3 [-4, 6, -4, 2]
dimension boundary checked
```
