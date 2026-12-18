# 整二次曲面の次数六上界と中心鉛筆

[主原稿](../../sections/corridor_quadric_bound.tex)。次のコードを /tmp/cone.py に保存し SymPy を用意して `python3 -P /tmp/cone.py` を実行する。assert を有効にする。三行二列の鉛筆は全方向で階数二の標準形で、その列に二項一次式を掛けて二次の各係数を取り出す。得られる六次行列の行列式は整数で -1 である。二次錐の二式とそのパラメータ表示も恒等式として照合する。

整二次曲面上の固定因子の次数が七以上なら一般平面切断で残る空間は高々二次元となる。これを Plücker 直線の幾何によって排除する。計算で確認するのは残る二項式の次元上界と位相の選択であり、全パラメータに対する幾何学的矛盾は主原稿にある。三階差の出力の最後の10は下界である。

この証明で[二次曲線の計算](corridor-contact-rows.md)を使うのは初回直線の三関係から一次鉛筆を取り出す箇所に限る。第二次数二を排除する段階では第三次数を仮定しない。

```python
from sympy import symbols, Matrix, expand
from itertools import product
s,t,a,b=symbols('s t a b')
A=Matrix([[s,0],[t,s],[0,t]])
left=Matrix([[t*t,-s*t,s*s]])
assert left*A==Matrix.zeros(1,2)
W=[x*y for x in [-t,s] for y in [A]]
basis=[s**2,s*t,t**2]
M=Matrix.vstack(*W)
D=Matrix.hstack(*(M.applyfunc(lambda f:expand(f).coeff(c)) for c in basis))
print('span',D.shape,D.det())
assert abs(D.det())==1
Cone=Matrix([[a,b,0],[0,a,b]])
P=Matrix([b**2,-a*b,a**2])
assert Cone*P==Matrix.zeros(2,1) and P[0]*P[2]==P[1]**2
print('cone',P.T)
# Orders of the remaining Pluecker coordinates on the plane conic
for n in [7,8]:
    print('fixed',n,'span at most',9-n)
# Positions after removing F1, F3 and B2, B0
for i,j in product([0,1],repeat=2):
    F={0}|({2} if i else set())
    B={3}|({1} if j else set())
    if len(F)==1 or len(B)==1:
        d=[0,1,3]
        for _ in range(2):d.append(3*d[-1]-3*d[-2]+d[-3])
        print(sorted(F),sorted(B),'single',d[1:])
        assert d[-1]>9
    else:
        print(sorted(F),sorted(B),'cone degrees',4,3)
        assert 4+3>6
```

```text
span (6, 6) -1
cone Matrix([[b**2, -a*b, a**2]])
fixed 7 span at most 2
fixed 8 span at most 1
[0] [3] single [1, 3, 6, 10]
[0] [1, 3] single [1, 3, 6, 10]
[0, 2] [3] single [1, 3, 6, 10]
[0, 2] [1, 3] cone degrees 4 3
```
