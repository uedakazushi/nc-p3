# 一つの零重みと四次条件の縮約

[主原稿](../../sections/finite_opposite_trace_span.tex)。[一組の二重消滅](finite-adjacent-proportional-limit.md)の排除と合わせ、未知成分で[倍率で広げた底が20次元以下となる段階](finite-weight-cover.md)から全辺可逆性を得る。一重消滅の議論は四辺のうち第四の階数を指定しない。結論は二次写像の値の線型包に関するものである。

以下は Python 3 と SymPy での記号検算。基底を合わせた固定直線での極化と、一般行列で二つの跡の差が行列式の符号を替えたものに等しいことを確認する。式 (3) の第二行の末項は列と行の積で、右から H に作用させた時だけ b を使う。

```python
from sympy import Matrix, symbols, eye, zeros, expand
x,y,z,r,s,t,u,g=symbols("x y z r s t u g")
P=Matrix([[r,s],[t,u]])
H=eye(2)[:,0]
eta=eye(2)[1,:]
N=Matrix([x,y])*eta
F=N*P-P*N
assert F*H==t*Matrix([x,y])
assert F.subs(t,0)==expand((u-r)*x-s*y)*H*eta
print('evaluation and fixed line OK')
def mat(k):
    return Matrix(2,2,symbols(k+'0:4'))
C,D,f=map(mat,'CDf')
a=Matrix([x,y])
H=Matrix([z,g])
b=f*H
J=C*D-D*C
G=a*b.T-J
assert expand((J*D*C).trace()-J.det())==0
V=G*D*C-H*(C*D*a).T*f
assert expand(V.trace()+G.det())==0
print('trace discrepancy = -det(G)')
```

```text
evaluation and fixed line OK
trace discrepancy = -det(G)
```

## 参照の確認

[参照網](manuscript-links.md)の `gather` で `cor:opposite-span-simultaneous` と `cor:opposite-span-edges` を別々に調べる。前者には `thm:two-mark-nine` からの入力がない。後者では二重消滅の上界を経て同定理に至る参照がある。例えば `lem:four-distinct-planes` は `thm:two-mark-single-block` の証明から二組の式の計算を使う。旧定理の全仮定を要求する参照と部分的な式の利用が混在するため、後者の参照網全体から九次元下界を除いたとはしない。
