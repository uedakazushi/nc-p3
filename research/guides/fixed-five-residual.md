# 固定長五の相対乗法

[主原稿](../../sections/fixed_five_residual.tex)。[二切断](fixed-five-trace.md)の差を合流因子の式 r で割って全射を取る。1 の持上げの三乗を r で割ると U を得る。孤立点を除くには U の張るイデアルで割る。二直線が合流するときの局所式は r=λ=0 である。

Python 3 と SymPy で三重積と跡零行列の恒等式、V の係数が 1 の射影チャートのイデアルを検算する。L は λ、H は μ。全母数を多項式変数としてイデアルを比較するので、特殊化で分母が消える問題はない。最後の三行は三型の代表値での同チャートの基底であり、チャート外の記述には本文の外積を使う。

```python
from sympy import Matrix, symbols, zeros, eye, groebner, cancel
r,L,H,X,Z,Y,b,a,g,e = symbols("r L H X Z Y b a g e")
z,w,c,V=eye(4).columnspace()
U=r*z+L*c+H*V
def mul(u,v):
    return u[0]*v[0]*U+u[1]*v[1]*V
for i in (z,w,c,V):
    for j in (z,w,c,V):
        for k in (z,w,c,V):
            assert mul(mul(i,j),k)==r*i[0]*j[0]*k[0]*U
A=Matrix([[a/2,0],[g,-a/2]])/(1-2*a)
B=Matrix([b,e])
assert (4*(1-2*a)*A*B-3*(1-2*a)*B-(4*a-3)*B-4*b*Matrix([a,g])).applyfunc(cancel)==zeros(2,1)
D=Z*z+X*w+Y*c+V
eq=[]
for j in (z,w):
    P=mul(j,D)
    eq+=list(P-P[3]*D)
def gb(F):
    return groebner(F,X,Z,Y,r,L,H,order='grevlex')
assert gb(eq)==gb([X**2,X*Y,X*Z,Z*(r-H*Z),Z*(L-H*Y)])
for i,j,h in [(1,0,0),(0,1,0),(0,0,1)]:
    print([p.as_expr() for p in groebner([f.subs({r:i,L:j,H:h}) for f in eq],X,Z,Y).polys])
```

```text
[X**2, X*Y, Z]
[X**2, X*Y, Z]
[X**2, X*Z, X*Y, Z**2, Y*Z]
```
