# 交代階数4の全通過成分

[非正規値の判別式](edge-quadric-images.md)の零切断について、
[交代階数2](edge-quadric-support.md)の残りを[原稿](../../sections/edge_quadric_four_support.tex)で扱う。
全て二捩れ点付き楕円四次型に入り、二平面の和でだけ二次錐型も通る。特異二種は共鳴表示Bから取り、
滑らかな場合は無限列の対角グラフと四位置のグラフを区別する。
四移動に残る対角符号が30節点四次三様体型への所属を妨げる。
非正規値の範囲での交叉は第一枠を残した像で数える。

## 検算

下を /tmp/four.py に置き、リポジトリのルートで
PYTHONPATH=computations python3 -P /tmp/four.py を実行する。
[共鳴表示Bの式](../../computations/verify_ore_resonant_double_pair.py)を
[全混合表示の代入](../../computations/verify_resonant_mixed_classification.py)から呼び出す。
代入自体に c の逆数は含まれず零にも使える。係数は原始八乗根 a を含む円分体 Q(a)
（a の最小多項式は a の四乗に1を加えたもの）に不定元 c を加えた多項式環で扱う。
標準基底は u,x,y,t の順。右枠の a の逆数は −a の三乗である。
六本の候補に関する座標を行列式1の六行で復元し、残りの行も含めて照合する。
指定六列による同じ行の小行列式は −a なので全ての c で証明が有効である。

```python
from verify_resonant_mixed_classification import mixed,a,sp
from itertools import product
from verify_resonant_period_two import red
c=sp.Symbol('c')
w=mixed(-a*c/2,c,0,sp.Integer(1),0)
assert all(not v.has(sp.Float) for v in w.values())
pairs=list(product(range(4),repeat=2))
g=[1,-a**3,a,1]
def entry(i,j,k,l):
 return red(w.get((i,j,k,l),sp.S.Zero)*g[j])
M=sp.Matrix([[entry(i,j,k,l) for k,l in pairs] for i,j in pairs])
u,x,y,t=range(4)
def word(i,j):return sp.eye(16)[:,pairs.index((i,j))]
def comm(i,j):return word(i,j)-word(j,i)
R=sp.Matrix.hstack(comm(x,t),comm(y,t),comm(y,u),comm(x,u),word(x,y)+word(y,x)-a**3*c*word(t,t),comm(u,t)-a**3*comm(x,y)/2)
rows=[pairs.index(ij) for ij in [(1,3),(2,3),(2,0),(1,0),(1,2),(0,3)]]
cols=[pairs.index(ij) for ij in [(0,2),(0,1),(1,3),(2,3),(0,3),(1,2)]]
B=M.extract(rows,range(16))
assert R.extract(rows,range(6)).det()==1
assert not any(red(v) for v in M-R*R.extract(rows,range(6)).inv()*B)
assert red(B[:,cols].det())==-a
print("PASS 256 entries and minor",-a)
```

```text
PASS 256 entries and minor -a
```
