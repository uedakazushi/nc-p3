# 固定長と接次元三の微分例外

[主原稿](../../sections/fixed_spatial_class.tex)。[二次までの判定](fixed-point-jets.md)と合わせ、曲線グラフの純部分上で有限固定部分を調べる。水平三次式の偏微分と四辺の導分の和が六二次式を張れるかを使う。水平代数は標準AS正則、標数は零。

以下は Python 3 と SymPy で、接線型の重み差二の導分条件と長さ五の軌道表の全行を有理数上で検算する。十二行列は原始十二乗根の指数対と置換による全列挙。出力の三つ組は文字の指数、共役類の大きさ、中心化群の文字像の位数。文字が自明な二行でのみ平行移動の商に最後の数を用いる。

```python
import sympy as s
from itertools import product
x,y,z,a,b,c,d,t=s.symbols('x y z a b c d t')
u=s.Matrix([x,y,z])
V=s.Matrix([a*x*z+b*y*y,c*y*z,d*z*z])
f=x**2*z+x*y**2
Q=s.Matrix([f.diff(h) for h in u])
def bracket(g,h):
    return s.Matrix([g.diff(w) for w in u]).cross(s.Matrix([h.diff(w) for w in u])).dot(Q)
def act(g):
    return sum(v*g.diff(w) for v,w in zip(V,u))
coeff=[]
for i in range(3):
    g,h=u[(i+1)%3],u[(i+2)%3]
    err=act(bracket(g,h))-bracket(act(g),h)-bracket(g,act(h))
    assert s.expand(err-act(f).diff(u[i])+V.jacobian(u).trace()*Q[i])==0
    coeff.extend(s.Poly(err,x,y,z).coeffs())
A,_=s.linear_eq_to_matrix(coeff,a,b,c,d)
assert A.rank()==4
print('Poisson equations, rank',A.rank())
roots=[]
for l,m in [(t,t),(t,y),(a*y,t),(a*y,y),(a*y,y+t)]:
    h=4*s.diff(l*m,y)-3*m
    roots.append(s.solve(s.Poly(h,y,t).coeffs(),a,dict=True))
assert roots==[[],[],[{a:s.Rational(3,4)}],[{a:s.Rational(3,8)}],[]]
assert (a/(4*a-1)).subs(roots[2][0])==roots[3][0][a]
print('fixed length five',roots)
# Entries are powers of a primitive twelfth root, first index records permutation.
Gamma=[(w,i,j) for w,i,j in product(range(2),range(12),range(12))
       if (i+j-6*w)%12==0 and (3*i-3*j)%12==0]
def mul(g,h):
    w,i,j=g
    v,p,q=h
    if w:p,q=q,p
    return (w^v,(i+p)%12,(j+q)%12)
def chi(g):
    return 3*g[1]%12
one=(0,0,0)
assert len(Gamma)==12
inv={g:next(h for h in Gamma if mul(g,h)==one) for g in Gamma}
for g,h in product(Gamma,repeat=2):
    assert mul(g,h) in Gamma and chi(mul(g,h))==(chi(g)+chi(h))%12
    assert (g[1]+g[2]-2*chi(g))%12==0
def orbit(g):
    return frozenset(mul(mul(h,g),inv[h]) for h in Gamma)
orbits={orbit(g) for g in Gamma}
summary=sorted((chi(g),len(O),len({chi(h) for h in Gamma if mul(h,g)==mul(g,h)}))
               for O in orbits for g in [min(O)])
assert summary==[(0,1,4),(0,2,2),(3,3,4),(6,1,4),(6,2,2),(9,3,4)]
print('character, conjugacy size, centralizer image',summary)
```

```text
Poisson equations, rank 4
fixed length five [[], [], [{a: 3/4}], [{a: 3/8}], []]
character, conjugacy size, centralizer image [(0, 1, 4), (0, 2, 2), (3, 3, 4), (6, 1, 4), (6, 2, 2), (9, 3, 4)]
```
