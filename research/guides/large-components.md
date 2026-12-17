# 通常十六成分の剛性と境界

[証明](../../sections/large_order_components.tex)に使う追加検算。
[巡回係数](global-orders.md)の最初の Python ブロックの関数を利用する。リポジトリ直下で
Python 3、python-flint、SymPy で実行する。射影七について各 L に対応する指数が一つは
前の検査に入っている。重複度が残る L=0 で m=0 も加え、四つの指数を同時に検算する。
二つの行列式は文字倍率の重み、指数は最高指標を除いた四乗を表す。変形で一つの平方が
加わる可能性の排除には先の検査の法五の全台不成立も用いる。

```python
from pathlib import Path
from itertools import product,combinations
from sympy import Matrix
text=Path('research/guides/global-orders.md').read_text()
src=text.split('```python\n')[1].split('```')[0]
exec(src.split('for n in range(5,9):')[0])
v=(0,1,2,4)
for L,d,lifts in mults(7,v):
    print(L,d)
    for case in supports(7,v,L,d):
        print('extended',solve(7,v,*case,range(0,28,7)))
for n in [5,7]:
    wt=[(-2,1,1),(1,-2,0),(0,1,-2)] if n==5 else [(1,0,-2),(-2,1,0),(0,-2,1)]
    print(n,abs(Matrix(wt).det()))
    print('frequencies', sorted((4*a-(3 if n==5 else 0))%n for a in
                              ([0,-1,1,3] if n==5 else [1,2,4,0])))
```

出力

```text
27 8
0 (0, 1, 1, 1, 1, 1, 1)
free 7 36 21 11 [0, 7, 14, 21] [(0, 0)]
extended [0, 7, 14, 21]
5 5
frequencies [1, 2, 3, 4]
7 7
frequencies [0, 1, 2, 4]
```
