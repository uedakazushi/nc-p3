# 一辺に支えを持つ解の次元

[主原稿](../../sections/finite_edge_support.tex)。[二重消滅の次元上界](finite-adjacent-proportional-limit.md)のうち三割線がない場合を扱う。四辺、三辺、隣接二辺に対し、[参照網](manuscript-links.md)の gather に thm:four-distinct-total、thm:three-update-global、cor:adjacent-limit-total を与える。一律の九次元下界、従来の零重み定理、三割線の強制はこの三経路では使わない。三割線がある分岐は別に追跡する。

二つの不変直線の同値には行列の階数が一つ落ちることだけを使う。両端に一組解があることを一般点で強制する命題は不要である。単冪二積での行列比の式も底の条件だけに切り分けた。

次の Python 3 と SymPy の検算は孤立した印の族について二段目を多項式で調べ、三段目の射影核の八変数に関する階数を有理関数体と二特殊値で求める。全域での次元は本文の直線条件で判定する。

```python
from sympy import Matrix, eye, symbols, factor
t=symbols('t')
A=C=Matrix([[0,1],[1,0]])
B=Matrix([[t,2],[1,1]])
D=Matrix([[4,3],[0,1]])
f=Matrix([[0,1],[0,0]])
i=eye(2)
H=Matrix([[3,-5+t/2],[-5+t/2,1+3*t/2]])
R=D*C+H*f.T
g=R-C*D
m=-C*g*B
j=-A*D.inv()
lT=-C*f*A
k=-D.inv()*H*B.T
S=Matrix([[4-2*t+t**2/2,t],[2*t-3,1]])
assert (A*B+j*m-S).expand().is_zero_matrix
assert (B*A+k.T*lT-S).expand().is_zero_matrix
print([factor(M.det()) for M in (B,H,g,R,S)])
e=i[:,0]
assert f*e==lT.T*e==0*e
assert (m*B.inv()*i*C*e-(D-4*i)*C*e).applyfunc(factor).is_zero_matrix
q=symbols('q:8')
X,Y=[[e*Matrix(1,2,q[j:j+2]) for j in (b,b+2)] for b in [0,4]]
eq=[]
for x in range(2):
    for y in range(2):
        eq+=list((X[x]*i)[y,:]+(Y[y]*D-D*Y[y])[x,:])
        eq+=list((X[x]*B-B*X[x])[y,:]+(Y[y]*m)[x,:])
N=Matrix(eq).jacobian(q)
print(N.rank(),N.subs(t,0).rank(),N.subs(t,1).rank())
```

```text
[t - 2, -(t**2 - 38*t + 88)/4, -6*(t - 2), -2*(3*t + 4), -(t - 2)*(3*t + 4)/2]
8 7 8
```
