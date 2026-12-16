# 最大成分で代表を取る体

[証明](../../sections/walsh_representative_fields.tex)では、添字保持類と、
[移動・反転を忘れた類](dihedral-recovery.md)とで底体を分ける。
各位置と各関係の指数はそれぞれ4と2。四位置の共通分裂次数の最大公約数は4で、
標識体に制限しない場合に最小次数が4、8、12、16のどれかは未決定である。
一方、全標識体内では一点を指定する次数20が最小である。
これらはすべて最大成分の一般点についての結論である。

## 有限群の検算

四位置の交換符号を二進二桁の内積で表し、部分群を全生成元の採否で列挙する。
出力の最初の三行は偶位置、奇位置、隣接二位置について全等方部分群が取り得る指数。
不変直線を持つ部分群はその中に限られる。各候補が実現するとの仮定は不要である。
最後に四座標点と自由十六点での符号と、反可換な二生成元が作る群の不変部分集合の濃度を検査する。
入力となる標数零での滑らかさ・点配置・全対称群は主稿の定理を使う。

~~~bash
python3 - <<'PY'
from itertools import product
from math import gcd
V=range(4)
H=set(product(V,repeat=2))
def add(g,h):return (g[0]^h[0],g[1]^h[1])
def pair(g,h,e):
    (x,z),(y,t)=g,h
    return ((z&y).bit_count()+(t&x).bit_count()+e*((x>>1)*(y&1)+(y>>1)*(x&1)))%2
def orders(A):
    S={frozenset({(0,0)})}
    for g in H:
        S.update([s|{add(h,g) for h in s} for s in S])
    return sorted({16//len(s) for s in S if all(not A(g,h) for g,h in product(s,repeat=2))})
for i in range(3):
    R=orders(lambda g,h:pair(g,h,0)^pair(g,h,1) if i==2 else pair(g,h,i))
    print(R)
    assert gcd(*R)==(2 if i==2 else 4)
for g in H:
    moved=(16 if g!=(0,0) else 0)+(4 if g[0] else 0)
    assert moved%4==0
T=set(product([0,1],repeat=2))
assert all(pair((1,0),(0,1),i) for i in (0,1))
sets={frozenset(x^g[0] for g in T) for x in V}|{frozenset(add(x,g) for g in T) for x in H}
D={0}
for s in sets:D|={n+len(s) for n in D}
assert D==set(range(0,21,2))
print(sorted(map(len,sets)),sorted(D))
PY
~~~

~~~text
[4, 8, 16]
[4, 8, 16]
[2, 4, 8, 16]
[2, 2, 4, 4, 4, 4] [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20]
~~~
