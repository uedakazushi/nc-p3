# 交わる二重二直線の全表示

[主原稿](../../sections/doubled_pair_windows.tex)。[不変微分](nonreduced-cycle-character.md)を使って局所平面の非被約型を絞る。以下は二重二直線が交わり四移動が非恒等の場合。位置ごとに点座標を A,X,Y,H の順で取り、隣接する二点に δ を使う。

Python 3 と SymPy で重み別に全256語の四辺の式を作る。Smith 標準形の各行は重み、列数、一般核の次元、非定数因子。r=−1 での核の座標を規格化し、両切断の小行列式、四位置での六列の枠を確認する。q=v/u。末尾で t を含めた四重なりも検算する。t=0 は本文の表示。全次数への移行、点グラフと同型は主原稿で確認する。

```python
import sympy as s
from itertools import product
from sympy.polys.matrices import DomainMatrix
r=s.Symbol('r')
def blocks():
    xy=[(0,0),(1,0),(0,1),(1,1)]
    for degree in range(-4,5):
        W=[w for w in product(range(4),repeat=4) if sum((0,1,-1,0)[a] for a in w)==degree]
        rows={}
        for j,w in enumerate(W):
            for i in range(4):
                a,b,c,d=w[i:]+w[:i]
                u,v=map(sum,zip(xy[a],xy[b]))
                sign=-1 if i==3 and b in (1,2) else 1
                for t,h in enumerate([1,[0,1,r,0][b]]):
                    if min(u,v)+t>=2 or h==0:continue
                    rows.setdefault((i,c,d,u+t,v+t),{})[j]=sign*h
        yield degree,W,s.Matrix([[m.get(j,0) for j in range(len(W))] for m in rows.values()])
from sympy.matrices.normalforms import smith_normal_form
for n,W,M in blocks():
    B=smith_normal_form(M,domain=s.QQ.poly_ring(r))
    print(n,len(W),len(W)-B.rank(),[s.factor(q) for q in B.diagonal() if q.has(r)],flush=True)
_,W,M=list(blocks())[4]
def kernel(t,index):
    K=s.Matrix.hstack(*M.subs(r,t).nullspace())
    J=[W.index(tuple((n//(4**j))%4 for j in [3,2,1,0])) for n in index]
    return (K*K[J,:].inv()).applyfunc(s.cancel)
K=kernel(r,[123,207,255])
assert all(z.is_polynomial(r) for z in K)
assert all(not any(K.row(i)) for i,w in enumerate(W) if w[0]==0 and w[1]==1)
K=kernel(-1,[237,111,159,207,255])
u,v,a,d,e,t=s.symbols('u v a d e t')
P=s.zeros(16)
for (i,j,k,l),h in zip(W,K*s.Matrix([a,a-u,v-a,d,e])):
    P[4*i+j,4*k+l]=s.expand(h)
R=s.Matrix(16,16,lambda i,j:P[4*(j%4)+i//4,4*(i%4)+j//4])
print(P.row(1),P.row(2))
for B in [P,R]:
    for I,J in [([1,7],[2,11]),([2,11],[1,7]),([3,6,9],[3,6,15]),([3,6,15],[9,12,15])]:
        print(s.factor(B[I,J].det()))
par={e:(u-v)*t,d:(u-v-t*(u+v))/2,a:(u+v+t*(u-v))/2}
I=[1,2,3,6,7,11]
S=s.diag(*([1,-1,-1,1]*4))
def frame(p):
    Z=s.zeros(16,6)
    Z[I[0],0]=Z[I[1],1]=Z[I[2],2]=Z[I[3],3]=Z[I[4],4]=Z[I[5],5]=1
    Z[4,0]=Z[8,1]=Z[13,0]=Z[13,4]=Z[14,5]=-1
    Z[14,1]=1
    Z[9,2],Z[9,3]=p-1,p
    Z[12,2],Z[12,3]=-p,-1-p
    Z[15,2],Z[15,3]=(1+t)*(1-p)/2,(1-p-t*(1+p))/2
    return Z
for B,p in [(P,v/u),(R,u/v),(P.T,v/u),(S*R.T,u/v)]:
    B=B.subs(par)
    print(s.factor(B[I,I].det()))
    assert (B-frame(p)*B[I,:]).applyfunc(s.cancel).is_zero_matrix
q,t=s.symbols('q t',nonzero=True)
def rule(p):
    return {'AX':{'XA':1,'HX':1},'AY':{'YA':1,'HY':-1},'XH':{'HX':1},'YH':{'HY':1},'AH':{'YX':1-p,'HA':p,'HH':-(1+t)*(1-p)/2},'XY':{'YX':-p,'HA':1+p,'HH':(t*(1+p)+p-1)/2}}
def red(w,j=None):
    for i,r in enumerate([rule(q),rule(1/q)]):
        if j!=None and j!=i:continue
        if w[i:i+2] in r:
            z={}
            for m,a in r[w[i:i+2]].items():
                for k,c in red(w[:i]+m+w[i+2:]).items():z[k]=z.get(k,0)+a*c
            return z
    return {w:1}
for w in ['AXY','AXH','AYH','XYH']:
    a,b=red(w,0),red(w,1)
    print(w,[(k,s.factor(a.get(k,0)-b.get(k,0))) for k in a.keys()|b.keys() if s.factor(a.get(k,0)-b.get(k,0))!=0])
```

```text
-4 1 0 []
-3 8 0 []
-2 28 0 []
-1 56 0 []
0 70 3 [r + 1, 4*(r + 1)]
1 56 0 []
2 28 0 []
3 8 0 []
4 1 0 []
Matrix([[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -v, 0, 0, v, 0]]) Matrix([[0, 0, 0, 0, 0, 0, 0, -u, 0, 0, 0, 0, 0, u, 0, 0]])
u*v
u*v
-u*(-a*u - a*v - d*u + d*v + u**2 + v**2)
-u*(-a*u + a*v + d*u - d*v + e*u + u*v - v**2)
-u*v
-u*v
v*(-a*u - a*v - d*u + d*v + u**2 + v**2)
-v*(-a*u + a*v - d*u + d*v - e*v + u**2 - u*v)
-u**4*v**2
u**2*v**4
-u**4*v**2
-u**2*v**4
AXY []
AXH []
AYH []
XYH []
```
