# 面値と中山スペクトルの同時指定

[主原稿](../../sections/quantum_spectral_degree.tex)。[量子ファイバー](quantum-fibre-curves.md)の三次元部分と面値を同時に動かす。Python 3 と SymPy で二つの格子写像を全順序対で検算する。指数を法4で共通加算を除いて全列挙し、核の二射影、忠実性と不変元を検査する。最後に有理数体で四つの零次元イデアルの先頭単項式を求め、各変数の純冪の上界の下で全標準単項式を数える。

```python
from itertools import product, permutations, combinations
import sympy as s
V=tuple(range(4))
P=list(permutations(V))
def sign(t):
    return (-1)**sum(i>j for i,j in combinations(t,2))
def canon(x):
    return tuple((t-x[0])%4 for t in x)
K=sorted({canon(t) for t in product(V,repeat=4) if sum(t)%4==0})
assert len(K)==16
for e in [0,1]:
    actions=[tuple(canon([sign(g)**e*t[i] for i in g]) for t in K) for g in P]
    assert len(set(actions))==24
    assert sum(len(set(c))==1 for c in zip(*actions))==1
def edge(u,d):
    return {(i,j):d[i]-d[j]+u[k]-u[l] for i,j,k,l in P if sign((i,j,k,l))==1}
graph=[(u,d) for u,d in product(K,repeat=2) if all(a%4==0 for a in edge(u,d).values())]
assert len(graph)==len(set(dict(graph)))==len(set(dict(graph).values()))==16
u=s.symbols('u:4')
d=s.symbols('d:4')
q=edge(u,d)
for i,j,k,l in P:
    if sign((i,j,k,l))==1:
        assert s.expand(q[j,k]+q[k,l]+q[l,j]-4*u[i]+sum(u))==0
    assert s.expand(q[i,j]+q[i,k]+q[i,l]-4*d[i]+sum(d))==0
print('degrees',16*24,(16*24)**2)
x,y,z=s.symbols('x y z')
X=(x,y,z)
M=[x,y,z,-x-y-z]
def dim(L):
    G=s.groebner(L,*X,order='grevlex',domain=s.QQ)
    assert G.is_zero_dimensional
    lead=[g.LM(order=G.order).exponents for g in G.polys]
    limits=[min(a[j] for a in lead if a[j]==sum(a)) for j in range(3)]
    return sum(not any(all(i>=j for i,j in zip(t,a)) for a in lead)
               for t in product(*map(range,limits)))
alt=[s.symmetric_poly(j,*M) for j in range(2,5)]
disc=s.prod(a-b for a,b in combinations(M,2))
sq=[t**2 for t in X]
e,f,g=[s.symmetric_poly(j,*sq) for j in range(1,4)]
J=x*y*z*s.prod(a-b for a,b in combinations(sq,2))
lengths=[dim(F) for F in [alt+[disc],[e,f,g,J],[e**2,f,g],[e**2,f,g,J]]]
assert lengths==[23,47,96,91]
print('local lengths',lengths)
```

```text
degrees 384 147456
local lengths [23, 47, 96, 91]
```
