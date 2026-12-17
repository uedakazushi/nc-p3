# 反対二位置の三割線の一括排除

[主原稿](../../sections/finite_opposite_nonscalar.tex)。[四本](finite-four-trisecant-bound.md)と[行列式比1の反対二本](finite-opposite-pair-bound.md)を合わせて使う。これで、反対位置に重なった後の排除では一般点での九次元下界に依存しない。重なりを導く前の段階は別に検証する。

## 適用する証明の範囲

[反対位置の核](../../sections/finite_two_mark_four_lines.tex)の (3)–(6) と[射影像の二条件](finite-opposite-projection.md)の (7) 以下を使う。跡直交から射影核は必ず二次元となる。三段目の下界との比較は使用しない。行列式比が1でない二本だけの場合はどちらも巡回性を利用できる。三本の場合は二印の順序反転で非零係数を選んでから一方だけを使う。四本の場合に用いた四次元の切断全体を、三本の場合に仮定していない。

Python 3 と SymPy で有理関数の二方向の交換子と跡を検算する。s,t は非零の交差値であり、m,n に非消滅を課さない。

```python
from sympy import symbols,Matrix,eye,expand,cancel
s,t=symbols("s t",nonzero=True)
m,n=symbols("m n")
A,B,C,D=symbols("A B C D")
e,w=eye(2).columnspace()
psi=Matrix([[m,s]])
theta=Matrix([[t,n]])
H=t*w*psi-s*e*theta
comm=lambda x,y:x*y-y*x
X=A*eye(2)+B*w*theta/s
Z=B*eye(2)+A*e*psi/t
Xp=C*eye(2)+D*w*theta/t
Zp=D*eye(2)+C*e*psi/s
for lhs,rhs in [(psi*X,A*psi+B*theta),(theta*Z,A*psi+B*theta),
                (comm(X,Z),A*B*H/(s*t)),(comm(Xp,Zp),C*D*H/(s*t))]:
    assert all(cancel(i)==0 for i in lhs-rhs)
assert H[0,0]==-s*t and H[1,1]==s*t
print("PASS: two square directions without dividing by the eigenvalue gaps")
a,b,c,d,z=symbols("a b c d z")
M=Matrix([[a,b],[c,d]])
u,v,r,l=symbols("u v r l")
K=Matrix([[u,v],[r,l]])
assert expand((M*K).trace().subs(d,1+z-a)-(a*(u-l)+l*(1+z)+b*r+c*v))==0
print("PASS: affine trace condition")
```

```text
PASS: two square directions without dividing by the eigenvalue gaps
PASS: affine trace condition
```
