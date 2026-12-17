# 許容二印を個別に固定する群

[一辺の六式と指標の証明](../../sections/finite_two_simple_marks.tex)を参照。
標数零、全四辺有限。被約二十点なら三次補間で一組を選び、行先を順序付きで動かす。
一移動と通常同型類を区別するには [一辺からの延長](../../sections/universal_edge_extension.tex) を使う。
二印の交換は別の行先になる。位数8は固定群の上界で、等号例の存在はここでは使わない。

可換な場合の指標は二倍率で割った後、二つの二次元表現の指標の間の和、差、
式 (5) と同じ表現内の差に限られる。どの係数が非零でも、実際の式はこのリストの一部である。
独立な二式の行列式の最大絶対値で上から抑える。共有指標が2捩れなら、
その関係でまず係数2を取り、共有指標を除いた二列だけの行列式を使う。
一方だけが符号なら v が −u の場合とそれ以外で分ける。

下を /tmp/pair.py として保存し python3 /tmp/pair.py で検査する。整数演算のみ。
全階数の理由は辺の一径数群による。非可換の場合にはこの計算を使わない。

```python
from itertools import combinations
def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))
def rows(x,y):
    for i in x:
        for j in y:
            yield sub(i,j)
            yield sub(i,sub((0,0),j))
            for k in y:yield sub(i,sub(j,k))
            for k in x:yield sub(j,sub(i,k))
    for i,j in (x,y):yield sub(i,j)
def bound(x,y):
    R=set(rows(x,y))
    return max(abs(i*l-j*k) for (i,j),(k,l) in combinations(R,2))
o=(0,0)
u,v=(1,0),(0,1)
mu,mv=(-1,0),(0,-1)
assert bound((u,mu),(u,v))==4
assert bound((u,v),(u,mv))==5
assert bound((o,u),(o,v))==2
R=set(rows((u,u),(u,v)))
assert max(abs(i-j) for i,j in R)==3
assert max(abs(j) for i,j in R)==1
print('PASS two equalities, lattice bounds 4 5 2, single sign 3 1')
```

```text
PASS two equalities, lattice bounds 4 5 2, single sign 3 1
```
