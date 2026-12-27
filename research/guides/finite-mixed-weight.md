# 一重消滅の全解と一般の 30節点四次三様体型

[主原稿](../../sections/finite_mixed_weight.tex)。[二つの倍率](finite-weight-cover.md)で広げた後も二つの跡は異なる。核次元6では[四積](../../sections/finite_two_mark_fixed_products.tex)、[二極](../../sections/finite_two_mark_product_lines.tex)、[旗](../../sections/finite_two_mark_flags.tex)、[倍率微分](../../sections/finite_two_mark_radial.tex)の順で底次元22を除く。単位根のある側で両因子が特異な場合には thm:two-mark-one-invertible を先に使う。非零重みの両立を排除する場合には thm:two-mark-equal-unit を使う。

Python 3 と SymPy で二次式の差と次元不等式を検査する。核次元は8以下。二項が従属なら別の上界24を適用する。

```python
from sympy import Matrix,eye,symbols,expand
A=Matrix(2,2,symbols('a:4'))
B=Matrix(2,2,symbols('b:4'))
z=symbols('z')
I=eye(2)
assert expand((I-z*A).det()-(I-z*B).det()-z*(B.trace()-A.trace())-z*z*(A.det()-B.det()))==0
for d,bound in enumerate([0,23,23,23,23,22,21,20,20]):
    if not d:continue
    s=min(7,d)
    print(d,bound,bound+s-2)
    assert bound+s-2<=25
```

```text
1 23 22
2 23 23
3 23 24
4 23 25
5 22 25
6 21 25
7 20 25
8 20 25
```
