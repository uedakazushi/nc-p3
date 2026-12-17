# 外の二枠の軌道次数の全十五値

[主原稿](../../sections/edge_degree_spectrum.tex)。[平面計算](edge-plane-degrees.md)と[二つの補正](edge-spatial-multiplicity.md)を使う。以下は Python 3 と SymPy による再現手順である。最初に平面商で上の行を一つだけ含む三つの小行列式を全係数の多項式として検算する。残りの小行列式は原稿の列変換による。次に十五値の相異性と多項式窓を除く下限を検査する。

最後の三行は m=0,r=2 の存在証明で用いる。補題 lem:conic-quantum-bridge の三行列で、第一と第二から第一列・第二列、第三から第二列・第三列の関係を選ぶ。指定点で各対は独立で、三組が切断の全六関係を張る。変数の順は x,y,z,v で、平面 z=x+2y+3v に制限した最大小行列式を全て取り、三枚のアフィン開で有理数上の Gröbner 基底を計算する。二つの非空な開は同じ二点を覆う。AS性は主原稿の量子極限と開性による。

```python
from sympy import symbols, Matrix, groebner, QQ
from itertools import combinations
x,y,z,t=symbols('x y z t')
p=Matrix([x,y,z])
a=symbols('a:9')
A=Matrix(3,3,a)
L=Matrix(symbols('l:3'))
M=Matrix.vstack((t*Matrix.eye(3)).row_join(-p),
     (p.hat()*A).row_join(-L))
G=list(p.cross(A*p)-t*L)+[p.dot(L)]
assert (p.dot(Matrix(G[:3]))+t*G[3]).expand()==0
for I in combinations(range(6),4):
    if I[1]==3:
        i=I[0]
        assert (M[list(I),:].det()+t*(A.adjugate()*p)[i]*G[3]).expand()==0
print('one top row')
D=[]
for m,R in enumerate([7,3,1]):
    row=[150752000-6900448*m-1776816*(6*m-m*m+r) for r in range(R+1)]
    print(m,row)
    D+=row
assert len(set(D+[88991296]))==15
assert min(D)==120959760
print('test for r=2')
x,y,z,v=symbols('x y z v')
p=Matrix([x,y,z,v])
e=Matrix.eye(4)
def pair(i,j,sg=-1):
 return p[i]*e[j,:]+sg*p[j]*e[i,:]
def f(i):return pair(3,i,1)
def a(i):return pair(3,i)
C=Matrix.vstack(2*f(0)+pair(1,2),f(0)+a(1),3*f(1)+pair(2,0),f(1)-a(0),f(2)+Matrix([[x,y,0,5*v]]),f(2)-pair(0,1))
F=[C[list(I),:].det().expand().subs(z,x+2*y+3*v) for I in combinations(range(6),4)]
for a in [x,y,v]:
 B=groebner([h.subs(a,1) for h in F],*[i for i in [x,y,v] if i!=a],domain=QQ)
 print(a,[h.as_expr() for h in B.polys])
```

```text
one top row
0 [150752000, 148975184, 147198368, 145421552, 143644736, 141867920, 140091104, 138314288]
1 [134967472, 133190656, 131413840, 129637024]
2 [122736576, 120959760]
test for r=2
x [y**2 + 1, v]
y [x**2 + 1, v]
v [1]
```
