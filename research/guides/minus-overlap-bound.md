# 三次重なりを持つ三関係の母数

[証明](../../sections/minus_overlap_bound.tex)では通常関係の次元24を
四変数の通常分類の尽性から独立に導く。最大成分が二つだけかどうかは比例例外が残る。
基底付き通常次元と軌道の代表次元、構成可能なスカラー座標の個数は別の数値である。

Python 3 と SymPy 1.14 で次の一ブロックを実行する。
最初の二つは両端二のうち基底変更込みで十母数に達しうる二表示について、
可換化の次数四の積写像の余核を有理数体上で計算する。
次数四の単項式は15個、生成元と二次単項式の積は18個である。
この特殊化の役割は階数十三以上が空でない開条件であることの確認であり、
残る真閉部分には完全交叉による全域の上界を用いる。
三番目は巡回不変な三次の三つの対角縮約である。
末尾は三次斉次式の空間上で Jordan 型ごとに冪零作用素の核を検算する。
いずれも整数行列の有理階数であり標数零の全ての拡大で保存される。

```python
from sympy import symbols,Matrix,Poly
from itertools import combinations_with_replacement as words
from math import prod
x,y,z=symbols('x y z')
s=2*y+3*z+7*x
def mons(n):return [prod(t) for t in words([x,y,z],n)]
for P in ([x*x+y*z,x*y+y*s,z*x+s*z],[x*z+y*x,y*y+x*s,z*z+s*x],[x*x,y*y,z*z]):
 M=Matrix([[Poly(p*m,x,y,z).coeff_monomial(t) for t in mons(4)] for p in P for m in mons(2)])
 print(15-M.rank())
basis=mons(3)
for op in (lambda t:x*t.diff(y),lambda t:x*t.diff(y)+y*t.diff(z)):
 M=Matrix([[Poly(op(m),x,y,z).coeff_monomial(t) for t in basis] for m in basis])
 print(10-M.rank())

```

```text
2
2
0
4
2
```
