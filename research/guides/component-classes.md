# 成分群と有限忘却ファイバー

[一辺の証明](../../sections/component_group_classes.tex)の整数評価を検算する。
対角格子の階数6は体積で、他の階数は二組への列配分で評価する。
射影直線の例外群の部分群は最大位数5の元までを考える。
分岐点二個なら指数は等しく、三個なら正のオイラー数を課す。
四次元の全ての分解を通した定数と通常twistの上界を出力する。
有限群論の還元と、関係空間への作用が与える指数の証明は本文にある。
Python 3 標準ライブラリの整数と有理数のみを使う。

```python
from fractions import Fraction
from math import comb
from itertools import combinations_with_replacement
def lattice(s):
    return max(comb(a+b,a) for a in range(s) for b in range(4)
               if a+b<6)
assert (lattice(2),lattice(4),2**6//4)==(4,10,16)
assert 4*lattice(2)==16
def size(e):
    return 2/(2-sum(1-Fraction(1,i) for i in e))
def classes(e):
    return 1+sum(i-1+(i%2==0) for i in e)//2
cases=[e for r in [2,3] for e in combinations_with_replacement(range(2,6),r)
       if sum(1-Fraction(1,i) for i in e)<2 and (r==3 or e[0]==e[1])]
assert max(map(classes,cases))==5
exc=[e for e in cases if e[1:2]==(3,) and len(e)==3]
assert list(map(size,exc))==[12,24,60]
central=[size(e)*(16//max(e)) for e in exc]
assert central==[60,96,180]
pos=max(5*16,2*5*16,8*16,4*25,2*25,4+max(3*16,32,*central))
finite=max(pos,2*4*25,1+767//3,16*5)
assert (pos,finite)==(184,256)
print(int(pos),finite,int(2*pos+1),int(16**3*pos))
```

出力

```text
184 256 369 753664
```
