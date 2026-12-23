# 四窓の鎖双対と任意基底での族の復元

[体上の鎖双対と有限四窓](../../sections/four_window.tex) → [テンソル復元](../../sections/frobenius_tensor.tex) → [任意基底の族](../../sections/indexed_family_duality.tex)の順に確認する。

1. thm:four-window は四移動を指定した群oidである。標準型で四移動を作る前提は prop:indexed-chain-pairing の右解消の双対から得る。右解消で末字、左解消で初字を掛けるため双対文字の順は反転させない。双対微分の位置 j から j+1 へは V_j の基底を使う。
2. thm:canonical-four の跡の比は始点を分子に置く。頂点スカラーは四剰余類ごとに正負の向きへ解く。prop:canonical-matrix は局所中山写像の列を未知数にすると転置した第一対合が第二対合と未知行列の積になる。cor:canonical-slice の結論は体上の同型類についてである。
3. prop:finite-frobenius は双対の次数五から先の消滅を生成性で導く。prop:frobenius-degree-four は次数五の二通りの切断と一因子階数四からその仮定を短縮する。thm:frobenius-tensor-reconstruction では回転した四本が三次と四次の全交叉を生成することを次元で照合する。全次数の正則性は別の証明義務として残す。
4. 族では切断の真の階数と基底変更を確認し、局所分裂で商の各次数が局所自由であることを示す。一次束の同型に現れる比は最上交叉の次の位置を分子に取る。体上で幾何学的同型類を判定するときは消える選択も全自己同型群には残る。

Python 3 と SymPy で、異なる六係数の量子外積の全基底三つ組について結合性を、各相補切断で対合の行列式を整数上で検査する。末尾は独立な記号の加法で表した直線束の比の往復。有限例は非可換な積の順序と添字の検算で、全基底への延長は本文の局所分裂で証明する。

```python
from itertools import combinations, product
from math import prod
import sympy as s
weights=dict(zip(combinations(range(4),2),(-2,-3,-5,-7,-11,-13)))
basis=[list(combinations(range(4),r)) for r in range(5)]
def mult(a,b):
    if set(a)&set(b):return 0,()
    return prod(weights[j,i] for i in a for j in b if i>j),tuple(sorted(a+b))
flat=sum(basis,[])
for a,b,c in product(flat,repeat=3):
    x,ab=mult(a,b)
    y,bc=mult(b,c)
    z,left=mult(ab,c)
    w,right=mult(a,bc)
    assert x*z==y*w and (not x*z or left==right)
for j in range(5):
    P=s.Matrix([[mult(a,b)[0] for b in basis[4-j]] for a in basis[j]])
    assert P.det()!=0
    print(j,P.rows,P.det())
print('triples',len(flat)**3)
m={i:s.Symbol('m%d'%i) for i in range(-12,12)}
a={i:s.Symbol('a%d'%i) for i in range(4)}
for i in range(12):a[i+4]=a[i]+m[i]
for i in range(-1,-13,-1):a[i]=a[i+4]-m[i]
def top(i):return sum(a[j] for j in range(i,i+4))
for i in m:assert s.expand(top(i+1)-top(i)-m[i])==0
print('ratios',len(m))
```

```text
0 1 1
1 4 30030
2 6 -901800900
3 4 30030
4 1 1
triples 4096
ratios 24
```
