# 二辺の射影上界と階数の跳び

[主原稿](../../sections/finite_two_mark_sharp_projection.tex)。[二印の法方向](../../sections/finite_two_simple_marks.tex)の二つの積を使う。[二辺の排除](../../sections/finite_two_mark_two_edges.tex)で一般点の下界と比較する前に、二段目だけで通る上界を独立させた。三割線の両側判定を実際の窓で使うと三本の禁止条件を得る。

次の Python 3 と SymPy のコードを実行する。標準形は有理数係数多項式環で計算し、t が非零の全域に適用する。part の添字 0 が印、1 と 2 が法方向である。三段目の全三十二係数を取り、印をちょうど一つ含む三十二式を用いる。二つの順序で指定された行列式と非零成分が定数倍の単項式であることも確認する。t=1 における四次のイデアルはこの曲線への引き戻しである。

```python
import sympy as s
from itertools import product
from sympy.matrices.normalforms import smith_normal_form
t=s.symbols('t')
I=s.eye(2)
J=I[::-1,:]
H=s.diag(1,0)
r=s.diag(1,t)
A=C=D=J
B=I
g=A
m=-I
j=-H*C
i=A*H
k=-D*r
h=r
l=-A*H*D
f=-(A*l*C).T
R=I+H
S=R*A
def block(a,b,c,d):
    return a.row_join(b).col_join(c.row_join(d))
assert block(C,g,j,A)*block(D,m,i,B)==s.diag(R,S)
assert block(D,h.T,l,A.T)*block(C,k,f.T,B.T)==s.diag(R,S.T)
V=s.symbols('v:32')
def part(n,a,b,c):
    return [s.diag(0,a)]+[block(s.zeros(1),I[q,:]*b,c*I[:,q],
                                s.Matrix(2,2,V[n+4*q:n+4*q+4])) for q in range(2)]
G=part(0,A,g,h)
Q=part(8,C,j,k)
F=part(16,B,f,i)
P=part(24,D,l,m)
def comm(a,b):
    return a*b-b*a
M=s.Matrix([comm(G[a],F[c])[b,d]+comm(Q[b],P[d])[a,c]
            for a,b,c,d in product(range(3),repeat=4)
            if [a,b,c,d].count(0)==1]).jacobian(V)
assert M.shape==(32,32)
L=smith_normal_form(M,domain=s.QQ[t])
d=[s.Poly(u,t).monic().as_expr() if u!=0 else 0 for u in L.diagonal()]
print(d)
assert d==[1]*24+[t-1]*4+[0]*4
def unit(a):
    a=s.factor(a)
    b=s.cancel(a/t**a.as_powers_dict().get(t,0))
    return b.is_Rational and b!=0
for rev in [False,True]:
    assert all(unit(u.det()) for u in [A,B,C,D,g,h,k,m,R,S])
    for L in [f,l,i,j]:
        assert sum(a!=0 for a in L)==1 and any(unit(a) for a in L)
    for U in [A,C,D]:assert U[0,0]==U[1,1]==0
    assert block(C,g,j,A)*block(D,m,i,B)==s.diag(R,S)
    assert block(D,h.T,l,A.T)*block(C,k,f.T,B.T)==s.diag(R,S.T)
    R,S=R.inv(),S.inv()
    A,B,C,D=B*S,A*S,D*R,C*R
    g,h,k,m=m*S,k.T,h.T,g*S
    f,l,i,j=R.T*l.T*S,S.T*f.T*R,j*R,i*R
print('both orders verified')
```

```text
[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, t - 1, t - 1, t - 1, t - 1, 0, 0, 0, 0]
both orders verified
```
