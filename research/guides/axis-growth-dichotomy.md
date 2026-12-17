# 軸と三割平面の四因子に共通する検査

[本文](../../sections/axis_growth_dichotomy.tex)の入力は[標準有限Frobenius検査](../../sections/frobenius_tensor.tex)を通った四窓。
対称軸があれば辺の次元は問わない。三割平面の四因子では軸の有無を問わない。
和集合の上で、各始点の長さ18の経路次元が1330以下であることは、多項式増大とも全次数AS性とも同値。
同じ範囲で二次双対の内部次数18だけの被約bar検査でもよい。
[一般の全点判定](../../sections/global_as_orbits.tex)で無軸かつ四因子の外を判定する手順は引き続き必要である。

| 非ASの場合 | 長さ 4m+2 の下界（m は2以上） | 主な入力 |
| --- | ---: | --- |
| 有軸、非零文字による片側評価の階数が2以下 | 6 × 4^m | 交換対称性と積の完全対合 |
| 四辺有限で一辺に二元商 | 25 × 4^(m−1) | [二元乗法の拡張](../../sections/binary_linear_complex.tex) |
| 四辺有限で一軸の階数対が (8,8) | 6 × 4^m | [二組の二元乗法](../../sections/axis_quartic_pencil.tex) |
| 三割平面の四因子 | 25 × 4^(m−1) | [四十二式の核](../../sections/trisecant_four_variables.tex) |

[正次元の判定](../../sections/positive_rank_recognition.tex)では十分性から非ASなら評価の失敗が従う。
有限辺の有軸部分には既に[長さ15の判定](../../sections/trisecant_four_variables.tex)があり、
両対称なら[長さ13または11](reflection-short-paths.md)を使える。新しい有軸の下界は四因子の被覆に依存せず、正次元にも及ぶ。
内部次数18での奇数ホモロジーの下界206は、全始点のうち少なくとも一つで成り立つ。

以下の補助検算では任意の線形写像の24係数を独立変数に取る。九つの双線形恒等式と差分写像の階数を有理数上で検査する。
二通りの端の次元の評価を全て調べ、位置の並びは m が2から31の場合で検算する。
全 m での下界には本文のテンソル積と 3 × 2 > 4 を使う。

```python
from itertools import product
from math import comb
from sympy import Matrix, symbols
# L, P3 -> P5. Increasing powers of t in every homogeneous basis.
s,t=symbols("s t")
L=Matrix(6,4,symbols("l:24"))
l=[sum(s**(5-i)*t**i*L[i,j] for i in range(6)) for j in range(4)]
p=[s*s,s*t,t*t]
M=[s*l[i+1]-t*l[i] for i in range(3)]
for i,j in product(range(3),repeat=2):
    expr=p[j]*s*l[i+1]-p[i]*t*l[j]+p[i]*s*l[j+1]-p[j]*t*l[i]
    assert (p[j]*M[i]+p[i]*M[j]-expr).expand()==0
rows=Matrix([a.expand().coeff(t,i).subs(s,1) for a in M for i in range(7)])
assert rows.jacobian(list(L)).rank()==21
for a,z in product([2,3],range(1,5)):
    f=3*a-2
    assert (4*f-6*a+4-z)*z*f>=28
    assert 4*comb(a+1,2)-a*(2+a)==a*a>=4
assert min(4*max(4,2*j)-8-j for j in range(1,5))==6
assert 3**3*2**2>=6*4**2 and 3*2>4
for m in range(2,32):
    def check(word,cycle):
        assert len(word)==4*m+2 and word==(cycle*(m+1))[:-2]
    check('UTHQ'.replace('H','U')+'UTUQ'*(m-1)+'UT','UTUQ')
    check('UT'+'UQUT'*(m-1)+'UQUT','UTUQ')
    check('Gx'+'CyGx'*m,'GxCy')
    assert 5*4**(m-1)*5>=6*4**m
bar=[1]
for n in range(1,19):
    bar.append(-sum(comb(4,i)*bar[n-i] for i in range(1,min(4,n)+1)))
    assert bar[-1]==(-1)**n*comb(n+3,3)
assert 25*4**3==1600 and 6*4**4-bar[18]==206
print("Hankel differences rank 21, 9 identities, end and middle bounds, Euler",bar[18])
```

```text
Hankel differences rank 21, 9 identities, end and middle bounds, Euler 1330
```
