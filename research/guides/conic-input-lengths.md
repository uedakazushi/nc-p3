# 相対二次曲線と入力逆像の長さ

[主原稿](../../sections/conic_input_lengths.tex)。[相対完全系](../../sections/sectional_seventeen_common_plane_degree.tex)の三補題から出発する。商直線を取り、相対超平面の二倍から底の二点分を引いた式を使う。平面条件が恒等零なら、退化因子で分母を払った二次式の次数が長さそのものになる。次数五での負の計算値は有限逆像の仮定が成立しないことを示す。

以下は Python 3 と SymPy による有理数係数の恒等式と整数計数の検算。h は局所母数の a 乗。完備化と基点自由性、各分解型の網羅性は原稿で証明する。最初の三行は二重直線数、組合せ数、特異点数の上界、水平縮約がある場合の値の上界。後の五行は平面次数、共通部分外の上界、共通部分の次数。

```python
import sympy as s
from itertools import combinations_with_replacement
t,y,c,B,E,h=s.symbols("t y c B E h")
A=s.Matrix([[-c,-E*h],[h,-c-B*h]])
assert s.expand(A.det()-c**2-B*c*h-E*h**2)==0
assert s.expand((t+y**2/2)**2-y**4/4-t*y**2-t**2)==0
assert s.gcd(t*y**2+t**3, s.diff(t*y**2+t**3,t))==1
# (order of determinant, number of singularities, double line)
types=[(b,int(b>1),0) for b in range(1,5)]+[(1+b,1+int(b==1),1) for b in range(1,4)]
cases=[u for n in range(1,5) for u in combinations_with_replacement(types,n)
       if sum(i[0] for i in u)==4]
for d in range(3):
    counts=[sum(i[1] for i in u) for u in cases if sum(i[2] for i in u)==d]
    print(d,len(counts),max(counts),max(counts)+1-d)
    assert max(counts)<=4 and max(counts)+1-d<=3
for e in range(1,6):
    print(e,min(2*e,5),8-2*e)
```

```text
0 5 2 3
1 4 3 3
2 1 4 3
1 2 6
2 4 4
3 5 2
4 5 0
5 5 -2
```
