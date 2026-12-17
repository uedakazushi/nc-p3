# 二重の中央直線を持つ鎖の全表示

[主原稿](../../sections/doubled_chain_windows.tex)。[交わる二重二直線](doubled-pair-windows.md)と異なり、鎖では両端を交換する。中央の二重直線だけでなく、両端の分母に現れる係数も残して四辺を解く。二つの孤立点の一方が消える母数では接次元三の点が生じる。

Python 3 と SymPy で全256語を用いる。四辺の消滅は各末端の二変数と中央の冪零方向で課す。主元は有理数の非零定数だけを使う。残る二行、例外値での四座標、八次小行列式、加算変換、回転、同時交換と符号、六関係の枠、全重なりを検算する。全次数への移行と固定点の局所計算は主原稿による。

```python
import sympy as s
from itertools import product
from sympy.polys.matrices import DomainMatrix
r=s.Symbol("r")
W=list(product(range(4),repeat=4))
def basis():
    rows={}
    for j,w in enumerate(W):
        for i in range(4):
            a,b,c,d=w[i:]+w[:i]
            if i==3:b=b^1
            pair=tuple(sorted([a,b]))
            for h,S in enumerate([[0,3],[1,2]]):
                if a in S and b in S:
                    rows.setdefault((i,c,d,h,pair),{})[j]=1
                    if b>=2:
                        pair2=tuple(sorted([a,3-b]))
                        rows.setdefault((i,c,d,h,pair2),{})[j]=r
            p=[(1,1,-1),(0,1,1),(0,0,1),(1,0,1)]
            u,v,h=p[a]
            l,m,n=p[b]
            if v+m<2:rows.setdefault((i,c,d,2,u+l,v+m),{})[j]=h*n
            if b==3 and v==0:rows.setdefault((i,c,d,2,u+1,1),{})[j]=h
    return s.MutableSparseMatrix(len(rows),256,{(i,j):k for i,row in enumerate(rows.values()) for j,k in row.items()})
M=basis()
def pivot(M):
    X={}
    for (i,j),v in M.todok().items():X.setdefault(i,{})[j]=v
    B={}
    while True:
        candidates=[(len(row),i,j) for i,row in X.items() for j,v in row.items() if not v.has(r)]
        if not candidates:break
        _,i,j=min(candidates)
        row=X.pop(i)
        p=row.pop(j)
        V={l:s.expand(v/p) for l,v in row.items()}
        for L in [X,B]:
            for line in L.values():
                if j in line:
                    a=line.pop(j)
                    for k,x in V.items():
                        y=s.expand(line.get(k,0)-a*x)
                        if y:line[k]=y
                        else:line.pop(k,None)
        B[j]=V
    return B,{i:d for i,d in X.items() if d}
B,X=pivot(M)
print(len(B),len(X),[B.get(j) for j in range(176,192)])
print(list(X.values())[:6])
L=sorted(set(range(256))-set(B))
print(L)
a,b,c,d,h=s.symbols('a b c d h')
K=s.Matrix.hstack(*M.subs(r,s.S(1)/2).nullspace())
P=(K*K[L,:].inv()*s.Matrix([a,b,c,d])).reshape(16,16)
R=s.Matrix(16,16,lambda i,j:P[4*(j%4)+i//4,4*(i%4)+j//4])
I=[0,1,2,4,5,7,8,11]
print(P.row(11),R.row(11),s.factor(P[I,I].det(method='domain-ge')))
Z=P.subs({a:-b*c,d:1})
U=s.eye(4)
U[2,1]=U[3,0]=h
D=s.kronecker_product(U,U)
H=D.T*Z*D
print([s.factor(H[i]) for i in L])
Z=Z.subs(b,0)
T=s.Matrix(16,16,lambda i,j:Z[4*((j%4)^1)+i//4,4*(i%4)+j//4])
assert T==Z.subs(c,1/c)*c
assert all(Z[i^85]==Z[i] for i in range(256))
assert all((-1)**sum(((i//4**j)%4 in (0,3)) for j in range(4))*Z[i]==Z[i].subs(c,-c) for i in range(256))
J=[0,1,2,4,7,8]
I=[11,8,9,12,13,4]
print(s.factor(Z[I,J].det()))
F=(Z[:,J]*Z[I,J].inv()).applyfunc(s.factor)
assert (Z-F*Z[I,:]).applyfunc(s.cancel).is_zero_matrix
print(F)
def rule(t):
    p=1/t
    return {'zt':{'tz':1,'yt':s.S(1)/2,'xz':-s.S(1)/2},
            'zx':{'yt':-1},'ty':{'xz':-1},'yx':{'xy':1},
            'zy':{'yz':1,'yy':-s.S(1)/2,'xz':-p,'yt':-p,'xy':-p/2},
            'tx':{'xt':1,'xx':-s.S(1)/2,'xz':-p,'yt':-p,'xy':-p/2}}
def red(w,j=None):
    for i,r in enumerate([rule(c),rule(1/c)]):
        if j!=None and j!=i:continue
        if w[i:i+2] in r:
            z={}
            for m,a in r[w[i:i+2]].items():
                for k,o in red(w[:i]+m+w[i+2:]).items():z[k]=z.get(k,0)+a*o
            return z
    return {w:1}
for w in ['ztx','zty','zyx','tyx']:
    a,b=red(w,0),red(w,1)
    print(w,[(k,s.factor(a.get(k,0)-b.get(k,0))) for k in a.keys()|b.keys() if s.factor(a.get(k,0)-b.get(k,0))!=0])
```

```text
252 2 [{}, {228: -1}, {}, {}, {228: 1}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}]
[{228: 4 - 8*r}, {220: 8*r - 4}]
[196, 209, 220, 228]
Matrix([[0, d, 0, 0, -d, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]) Matrix([[c, 0, 0, 0, 0, -c, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]) c**2*d**2*(a*d + b*c)**2/4
[-c*(b - 2*h), b - 2*h, c, 1]
-c**3/8
Matrix([[0, 0, 0, 1/2, 0, 0], [0, 0, 1/(2*c), 1/(2*c), 0, -1], [1/2, 0, 1/c, 1/c, 1, 0], [0, 0, 0, -1, 0, 0], [0, 0, 0, 0, 0, 1], [0, 0, 1/2, 0, 0, 0], [0, 0, -1, 0, 0, 0], [-1/2, 1, 1/c, 1/c, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0], [-1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0]])
ztx []
zty []
zyx []
tyx []
```
