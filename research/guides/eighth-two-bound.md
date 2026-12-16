# 位数八、二固有値の上界

[三次テンソルの証明](../../sections/eighth_two_bound.tex)で必要な有限の数え上げを検査する。
三文字三次の巡回軌道、二文字二次の二つの先頭語が許す長さ二の道の数、
両端の評価核が同じ直線となるときの共通成分の順である。
体の特殊化はしない。固有値の一致と行列の階数低下を含む次元評価は本文で行う。

~~~bash
python3 - <<'PY'
from itertools import product,combinations
from collections import Counter
def orbit(w):return min(w[i:]+w[:i] for i in range(len(w)))
words=set(product(range(3),repeat=3))
orbits=Counter(map(orbit,words))
assert Counter(orbits.values())=={3:8,1:3}
for j in (1,2):
    # j letters of eigenvalue one, next eigenvalue different
    assert {0,j}==set(orbit((0,0,j)))
    assert 8+j-(j==2)<=9
print(sorted(orbits.values()))
edges=list(product(range(2),repeat=2))
counts=[sum(a[1]==b[0] for a,b in product(e,repeat=2)) for e in combinations(edges,2)]
assert counts==[2]*6
print(counts)
def row(i,j):
    return [(i,j,h) for h in range(2)]+[(h,i,j) for h in range(2)]
a,b,c,d=[row(*v) for v in edges]
assert b[2] in a and c[0] in a
assert set(d)-set(a+b+c)=={(1,1,1)}
assert b[3]==c[1]==(1,0,1)
print(b[3])
PY
~~~

~~~text
[1, 1, 1, 3, 3, 3, 3, 3, 3, 3, 3]
[2, 2, 2, 2, 2, 2]
(1, 0, 1)
~~~

## 成分数と像

[通常二平面の個数](../../sections/graded_eighth_double_planes.tex)の下界では
第一表示に限って通常射影安定群を求める。平方に対応する超平面の消滅条件が
基底変更の三角性を与え、010 と 101 で他方の基底変更が決まる。
001 で剪断が消え、000 で残る比の平方が一になる。
最後の係数が消える点や別の表示にはこの一般点の計算を適用しない。
全添字同型の比較は別の系で既存の全域の鉛筆比較を使う。

最大二成分の証明には位数八の直接上界を使う。
他の位数の定理に付随する累積下界を通じて通常位数八の個数にも参照があるが、
四族の添字像が一致することは用いない。
[出典監査](dihedral-recovery.md)は両経路を含む。
