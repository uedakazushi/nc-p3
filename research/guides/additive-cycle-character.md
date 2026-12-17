# 被約な四次完全交叉の不変微分

[主原稿](../../sections/additive_cycle_character.tex)。[節点型](nodal-cycle-shift.md)以外では一次係数で貼合せを記述する。倍率が一でなければ偏極が一致する。四直線の共点では射影した二次曲線への接方向を使う。

Python 3 と SymPy で接線付き三次曲線 L と二直線を保つ平面三枝 A を検算する。全256語を重みで分け、最終辺の Smith 因子、指定座標の独立性と多項式性、各辺の評価小行列式の公約因子、二切断の行列式または余因子の公約因子、対称化後の階数を順に調べる。r は非零。三乗根では最小多項式で剰余を取る。

```python
import sympy as s
from itertools import product
from sympy.polys.matrices import DomainMatrix
r=s.Symbol('r')
models={
 'L':([0,1,2,3],[(1,1,1,1),(1,1,0,0)]),
 'A':([0,1,1,2],[(1,1,0,0),(1,0,1,0),(1,1,1,1)])}
words=list(product(range(4),repeat=4))
def blocks(name):
    wt,curves=models[name]
    for degree in range(4*max(wt)+1):
        W=[j for j in words if sum(wt[a] for a in j)==degree]
        rows={}
        for col,w in enumerate(W):
            for i in range(4):
                a,b,c,d=w[i:]+w[:i]
                for m,v in enumerate(curves):
                    h=v[a]*v[b]
                    if h:
                        rows.setdefault((i,c,d,m),{})[col]=h
        R=[m for k,m in rows.items() if k[0]!=3]
        N=DomainMatrix(dict(enumerate(R)),(len(R),len(W)),s.ZZ).nullspace().to_Matrix().T
        if N.cols==0:continue
        D=s.Matrix([[m.get(j,0)*r**wt[w[0]] for j,w in enumerate(W)] for k,m in rows.items() if k[0]==3])
        yield degree,W,N,D*N
def kern(name,value):
    L=[]
    for deg,W,N,G in blocks(name):
        for b in G.subs(r,value).nullspace():
            v=s.zeros(16,16)
            for w,k in zip(W,N*b):
                a,b,c,d=w
                v[4*a+b,4*c+d]=s.factor(k)
            L.append(v)
    x=s.symbols('a:'+str(len(L)))
    return sum((a*b for a,b in zip(x,L)),s.zeros(16,16)),x
from sympy.matrices.normalforms import smith_normal_form
from itertools import combinations
for deg,W,N,G in blocks("L"):
    H=smith_normal_form(G,domain=s.QQ.poly_ring(r))
    print(deg,N.cols-H.rank(),[s.factor(d) for d in H.diagonal()
           if d!=0 and len(s.expand(d).as_ordered_terms())>1])
J=list(product(range(4),repeat=2))
for n,t,indices in [('L',r,[108,156,173]),('L',-1,[138,135,54,110]),
                    ('A',-1,[45,30,119,221])]:
    P,x=kern(n,t)
    E=s.Matrix([[P[j].diff(a) for a in x] for j in indices])
    P=P.subs(dict(zip(x,E.inv()*s.Matrix(x))), simultaneous=True).applyfunc(s.cancel)
    assert [P[j] for j in indices]==list(x)
    if t==r:
        assert all(z.is_polynomial(r) for z in P)
    R=s.Matrix([[P[4*d+a,4*b+c] for c,d in J] for a,b in J])
    for i in range(4):
        def val(w):
            u=w[4-i:]+w[:4-i]
            return P[4*u[0]+u[1],4*u[2]+u[3]]
        M=s.Matrix([[val((0,a,b,c)) for b,c in J] for a in range(1,4)])
        print(s.factor(s.gcd_list([M[:,k].det() for k in combinations(range(16),3)])))
    ix=[1,2,3,6,7,9]+([10,11] if n=='L' else [11,13])
    for T in [P[ix,ix],R[ix,ix]]:
        if t==r:print(s.factor(T.det(method='domain-ge')))
        else:print(s.factor(s.gcd_list([T.minor(i,j,method='domain-ge')
                                       for i,j in product(range(8),repeat=2)])))
    a,b,c=x[:3]
    if t==r: Z=P.subs({b:-r*a,c:0}).applyfunc(lambda f:s.rem(f,r*r+r+1,r))
    elif n=='L':Z=P.subs({a:2*c,b:-c})
    else:Z=P.subs({c:0,x[3]:0})
    S=s.Matrix([[Z[4*i+j,k]+Z[4*j+i,k] for k in range(16)] for i,j in J])
    print("symmetric rank",S.rank())
```

```text
4 0 []
5 0 []
6 2 [r + 1]
7 0 [r**2*(r - 1)]
8 1 []
9 0 []
a0*a1*r**4
a0*a1
a0*a1*r
a0*a1
a0**3*a1**3*a2*r**4*(r + 1)*(a0*r**2 + a0 + a1*r**2 + a1*r)
a0**3*a1**3*a2*(r + 1)*(a0*r + a0 + a1*r**2 + a1)
symmetric rank 1
a0 - a2
a1
a2
a0 + a1
a1*a2*(a0 + a1)*(a0 - 2*a2)*(a0 - a2)
a1*a2*(a0 + a1)*(a0 + 2*a1)*(a0 - a2)
symmetric rank 1
a0*a1
a0*a1
a0*a1
a0*a1
a0**2*a1**2*(a2 + a3)
a0**2*a1**2*(a2 - a3)
symmetric rank 1
```
