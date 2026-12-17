# 全通常成分のスペクトルとの直積

[主原稿](../../sections/graded_spectral_products.tex)。四位置と一辺の飽和開を使い、通常表示で同じ枠を選ぶ操作の閉性を先に確認する。成分の一般点で四文字の個数と固有値の一致だけを固定する。得られる直積を、固有値の重複が増える点まで延ばす際には、有限射と整閉包を使う。

次の Python 3 と SymPy の検算は異なる固有値とねじれの倍率を独立変数に取った有理関数体上で行う。正の重複度の順序付き分割は八通りである。各固有値で最大の Jordan ブロックを使うと、最小多項式が各ブロック長以下の全ての場合の多項式合同を含む。固有値の差のみ逆にするので、分割内の特殊値にも適用できる。有限性・成分の個数はこの計算から推論せず、本文の定理による。

```python
from itertools import product
from sympy import Matrix, symbols, eye, zeros, prod, expand
count = 0
for jumps in product((0,1), repeat=3):
    block = [0]
    for j in jumps:
        block.append(block[-1]+j)
    m = 1+block[-1]
    a = symbols('a:'+str(m))
    b = symbols('b:'+str(m))
    n = Matrix(4,4,lambda i,j: a[block[i]] if i==j else int(j==i+1 and block[i]==block[j]))
    P = []
    for k in range(m):
        h = eye(4)
        for l in range(m):
            if l!=k:
                h = h*((n-a[l]*eye(4))/(a[k]-a[l]))**block.count(l)
        P.append((eye(4)-(eye(4)-h)**block.count(k)).applyfunc(lambda x:x.cancel()))
    assert sum(P,zeros(4))==eye(4)
    g = sum((b[i]*p for i,p in enumerate(P)),zeros(4))
    assert n*g==g*n
    for i,p in enumerate(P):
        assert g*p==b[i]*p
        assert ((n*g**4-a[i]*b[i]**4*eye(4))**block.count(i))*p==zeros(4)
    count+=1
print('ordered multiplicities',count,'spectral projectors and fourth powers OK')
```

```text
ordered multiplicities 8 spectral projectors and fourth powers OK
```
