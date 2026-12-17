# 巡回三生成商の正則性とHesse族

[主原稿](../../sections/cyclic_ternary_input.tex)。[可換窓の中心拡大](../../sections/polynomial_all_degree_open.tex)で使う十分性を[三係数の定理](../../sections/regularity_inputs.tex)に帰着する。Hesseの公式は[楕円接点](../../sections/elliptic_tangent_windows.tex)でも使う。既知の判定と古典公式に関する検証である。

Python 3 と SymPy で次を実行する。Hesseでは有理数上の多項式と有理関数の恒等式を検査する。分母の h³−1 が零の点と無限遠は偏微分で直接処理する。三係数の例外では p³=q³=1 を法として純積の係数を比較する。A と B はそれぞれ関係の一次結合と積の係数行列である。全次数の証明には本文を用いる。

```python
import sympy as sp
U,V,W,h,p,q=sp.symbols('U V W h p q')
x=(U-h*W+V)/2
y=(U-h*W-V)/2
f=4*(x**3+y**3+W**3-3*h*x*y*W)
a,b,c,d=4*(h**3-1)/3,-3*h**2,2*h,-sp.Rational(1,3)
assert sp.expand(f-3*(U*V**2-a*W**3-b*U*W**2-c*U**2*W-d*U**3))==0
P=sp.factor(a*c-b**2/3)
Q=sp.factor(2*b**3/27-a*b*c/3+a**2*d)
D=sp.factor(4*P**3+27*Q**2)
j=sp.factor(1728*4*P**3/D)
assert sp.cancel(j-27*h**3*(h**3+8)**3/(h**3-1)**3)==0
print(P,Q,D,j)
r=p*q
A=sp.Matrix([[1,q*r,p],[p*r,1,q],[q,p,r]])
B=sp.Matrix([1,p*r,q])*sp.Matrix([[1,q*r,p]])
I=sp.groebner([p**3-1,q**3-1],p,q)
assert all(I.reduce(t)[1]==0 for t in A-B)
print('pure ok')
```

```text
-h*(h + 2)*(h**2 - 2*h + 4)/3 2*(h**2 - 2*h - 2)*(h**4 + 2*h**3 + 6*h**2 - 4*h + 4)/27 -256*(h - 1)**3*(h**2 + h + 1)**3/27 27*h**3*(h + 2)**3*(h**2 - 2*h + 4)**3/((h - 1)**3*(h**2 + h + 1)**3)
pure ok
```
