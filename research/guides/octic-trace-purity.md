# 八次中心の指標と余次元一への帰着

[主原稿](../../sections/octic_trace_purity.tex)の四段階を確認する。

* 長さ8の中心元の両側ホモトピーには内部次数12で足りる。五つの交代和の鎖は長さ40だが、そこまでの完全性は使わない。
* [薄い単純と格子](../../sections/finite_thin_basepoints.tex)の議論を、八文字までの跡を併用して拡張する。頂点単純を捨てた後の次元をすべて許す。全頂点四次元の一単純だけは[四段積の行列論証](../../sections/index_four_octic_normalization.tex)を使う。
* [隅の跡](../../sections/finite_trace_splitting.tex)を八次まで延ばし、まず一般の中心の射影像の閉包を取る。その特殊点での像と特殊代数の中心全体を同一視しない。
* 長さ14まで完全なら、[逆対合](../../sections/central_homotopy_determinant.tex)の八次版の行列式が余次元2以上だけで消えることはない。

次は Python 3 の任意精度整数で、非薄因子の全次元選択と、八次四元商の予想次元を二通りで確認する。格子の存在と純性の証明は本文による。

```python
from itertools import product
from math import comb
from collections import Counter
h=Counter(map(sum,product(range(8),repeat=4)))
assert h==Counter({28-n:v for n,v in h.items()})
for n in range(15):
    assert h[n]==comb(n+3,3)-4*comb(n-5,3) if n>=8 else h[n]==comb(n+3,3)
print('middle',h[14],comb(17,3)+4*comb(9,3))
for n in range(29):
    assert h[n]==sum((-1)**j*comb(4,j)*comb(n-8*j+3,3) for j in range(n//8+1))
vectors=list(product((2,3,4),repeat=4))
pairs=[(a,b) for a,b in product(vectors,repeat=2) if max(map(sum,zip(a,b)))<=4]
assert pairs==[((2,)*4,(2,)*4)]
cases=Counter()
for v in vectors:
    if min(v)==4:continue
    i=next(i for i in range(4) if v[(i+1)%4]<=3)
    a=v[i]
    if 2*a-1>(a*a-1)//2:
        cases['isotropic']+=1
    else:
        assert a==4
        for r in range(1,4):
            assert (a+r-1)+(a+(a-r)-1)>(a*a-1)//2
        cases['projection']+=1
print(len(vectors),cases,len(pairs))
print('PASS')
```

```text
middle 344 1016
81 Counter({'projection': 44, 'isotropic': 36}) 1
PASS
```
