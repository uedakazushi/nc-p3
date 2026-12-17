# 反転窓の経路次元による一回の検査

[証明](../../sections/reflection_short_paths.tex)は既知の[両対称窓の幾何条件](../../sections/bisymmetric_finite_path_test.tex)と[二元商のGram表示](../../sections/binary_secant_obstructions.tex)を使う。
両対称化した標準有限 Frobenius 窓で、二通りの始点について一つの長さだけを調べる。

| 仮定 | 長さ | 両始点ともこの次元以下なら合格 | 失敗時の一方の下界 |
| --- | ---: | ---: | ---: |
| 辺の次元は任意 | 13 | 560 | 588 |
| 全ての非零文字で片側評価の階数が左右とも3以上（特に四辺有限） | 11 | 364 | 425 |

合格と全次数の標準 Koszul 左右 AS 正則性は同値。三次交叉を確認していない隣接階数6の両対称 Gram 入力では、経路長3で20以下も仮定する。
四辺有限での計算には[錐の行列検査](../../sections/finite_rank_recognition.tex)も使える。この表は最小打切りの主張を含まない。

評価階数低下のときは両端の三文字で Gram 形式による三本の制約を使い、中央の五文字で交代射の核を使う。
二元商のときは、商で消える文字を離して残す。通常の対角因子と新しい因子を掛けることで、商単独の指数成長を強める。
次の独立検算は有理数上で二つの対角への制限行列を作る。階数23は27次元から二つの対角式の積を因子に持つ4次元を引いても得られる。
四次と二次の単項式の15対に対し連立補間を検査するので、任意の係数、共通因子、重根、零の四次式を含む。
下界の検算では非隣接部分集合を直接列挙して行列積と比較する。窓の無限族に対する証明は本文の直和構成による。

```python
from itertools import product
from math import comb, prod
from sympy import Matrix
# Restrict A(x,y,x') of tridegree (2,2,2) to y=x and y=x'.
def restriction(i,j,k):
    return [int((i+j,k)==u) for u in product(range(5),range(3))]+[
            int((i,j+k)==u) for u in product(range(3),range(5))]
M=Matrix([restriction(*w) for w in product(range(3),repeat=3)]).T
N=Matrix([[int((c,d)==u) for u in product(range(5),range(3))]+
          [int((d,c)==u) for u in product(range(3),range(5))]
          for c,d in product(range(5),range(3))]).T
assert M.rank()==M.row_join(N).rank()==23
b=[]
for m in range(1,7):
    total=0
    for pattern in product(range(2),repeat=m):
        if any(a and h for a,h in zip(pattern,pattern[1:])):continue
        sizes=[3-pattern[0],3-pattern[-1]]
        sizes.extend(2-a-h for a,h in zip(pattern,pattern[1:]))
        total+=prod(sizes)
    v=Matrix([3,2])
    assert total==(v.T*Matrix([[2,1],[1,0]])**(m-1)*v)[0]
    b.append(total)
assert b==[13,30,73,176,425,1026]
ends=4*4-(6*2-3)
core=2**3+2+2
assert ends**2*core==588>comb(16,3)==560
assert b[4]>comb(14,3)==364 and b[5]>560
print('restriction rank 23, all 15 pairs, bounds',b,'rank drop',ends**2*core)
```

```text
restriction rank 23, all 15 pairs, bounds [13, 30, 73, 176, 425, 1026] rank drop 588
```
