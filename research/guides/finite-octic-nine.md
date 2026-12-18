# 逆対合と内部次数九での純性

[主原稿](../../sections/finite_octic_nine.tex)。[八次の切断](../../sections/octic_trace_purity.tex)の指標閉包と格子を再利用する。厚い閉繊維や余分な関係がある可能性を残して中心商の捩れを除く。延長した代数の自由性、頂点とのテンソル積での完全性、位置1による関係の回収の順で検証する。

- 中心商の全次数で捩れが消えることを先取りしない。逆対合は[四つのホモトピー](../../sections/central_homotopy_determinant.tex)の交代積で作る。
- 生成元の位置0,1で内部長8,9を使う。位置2で長さ10の最高微分のみ分裂を要し、左外長0の項を先に消すことでソクルの検査は長さ5までとなる。
- 次の検討箇所は位置1での持上げ。長さ8までの自由性だけでは八次の元の中心性の等式が長さ9で延びることも自明ではない。

以下は Python 3 標準ライブラリで実行する。直和射影は有理数の小例、次数は整数の整合検査である。一般の局所環および任意次数の論証は主原稿による。

```python
from math import comb
from itertools import product
from fractions import Fraction as Q
# A split idempotent on three generators with two-dimensional image.
T=[[1,0],[0,1],[1,1]]
I=[[Q(2,3),Q(-1,3),Q(1,3)],[Q(-1,3),Q(2,3),Q(1,3)]]
def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
E=mul(T,I)
assert mul(I,T)==[[1,0],[0,1]] and mul(E,E)==E and mul(E,[[1],[1],[-1]])==[[0],[0],[0]]
assert comb(6+3,3)==84 and 6-1+4==9
for j in range(5):
    assert 8+j-j==8
    if j<=1: assert 8+j<=9
    if j in (2,3): assert 8+j-(j+1)==7
    if j==2: assert 8+j-4==6
for ds in product((4,8,12),repeat=4):
    a=[1]
    for d in ds:
        a=[sum(a[max(0,n-d+1):n+1]) for n in range(len(a)+d-1)]
    assert a==a[::-1] and len(a)-1==sum(ds)-4
    if ds==(8,)*4: print('octic quotient',len(a)-1,sum(a),a[14])
print('checked',3**4,'Hilbert polynomials')
```

```text
octic quotient 28 4096 344
checked 81 Hilbert polynomials
```
