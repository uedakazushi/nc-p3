# 一固定点の微分による成分判定

[主原稿](../../sections/fixed_point_detector.tex)。[接平面の四行列](../../sections/fixed_tangent_monodromy.tex)と[固定長](../../sections/four_shift_fixed_length.tex)を使う。判定点は純部分上に取る。平面三次部分曲線があるときは制限階数を確認する。

リポジトリ直下で PYTHONPATH=computations とし Python 3 と SymPy で実行する。六次については Q(i)(V) 上で四辺の両軸の全縮約、極と四積を検査する。定義域 V(V⁴−1)≠0 で割る因子は消えず、指定した縮約自身が全域で非零である。最後の平面積の長さは有理数上の例による検算で、一般の積公式は本文の局所環の議論による。

```python
from itertools import product
import sympy as s
from verify_split_simple_surface import surface, V, EXTRA, D0, multiply, reconstruct
f=(V**2-1)/(2*V)
E=s.eye(2)
Z=s.diag(1,-1)
P=s.Matrix([[0,1],[1,0]])
J=s.Matrix([[0,-1],[1,0]])
W=reconstruct(surface(s.I,V),multiply(EXTRA,D0))
def zero(A):
    assert all(s.cancel(u)==0 for u in A)
for u in W.values():
    den=s.fraction(s.cancel(u))[1]
    while s.degree(den,V)>0:
        q=s.gcd(den,V*(V**4-1),V,extension=s.I)
        assert s.degree(q,V)>0
        den=s.cancel(den/q)
for r,cs,marks,sgn in [(0,[-Z,E,-f*E,E],[11,10,11,10],1),
                       (2,[-f*P,E,J,E],[0,0,0,0],-1)]:
    H=E
    for j,(C,mark) in enumerate(zip(cs,marks)):
        entry=next(k for k,a in enumerate(C) if a!=0)
        for h in range(16):
            def get(a,b):
                word=(a+r,b+r)+divmod(h,4)
                return W.get(word[-j:]+word[:-j],0)
            M=s.Matrix(2,2,get)
            zero(C[entry]*M-M[entry]*C)
            if h==mark:zero(M-C)
        H=J*C.T*H
    zero(H-sgn*f*Z)
    print('axis',r//2,'64 pure contractions, product sign',sgn)
# Independent plane products and lengths in a truncated polynomial ring
x,y=s.symbols('x y')
for k in (1,2,3,4):
    h=x**k+y**k
    J0=(x,y)
    for g in (1,y):
        G=s.groebner([a*b for a,b in product((h,g),J0)],x,y)
        assert all(G.reduce(z)[1]==0 for z in (x**(k+1),y**(k+1)))
        basis=[x**a*y**b for a,b in product(range(k+1),repeat=2)
               if G.reduce(x**a*y**b)[1]==x**a*y**b]
        assert len(basis)==(1 if g==1 else k+2)
    print('multiplicity',k,'fixed lengths',1,len(basis))
```

```text
axis 0 64 pure contractions, product sign 1
axis 1 64 pure contractions, product sign -1
multiplicity 1 fixed lengths 1 3
multiplicity 2 fixed lengths 1 4
multiplicity 3 fixed lengths 1 5
multiplicity 4 fixed lengths 1 6
```
