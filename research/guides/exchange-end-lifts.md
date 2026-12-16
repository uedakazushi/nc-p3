# 負交換の両端の一移動

[主原稿](../../sections/exchange_end_lifts.tex) の式を確認する。以下を /tmp/qc22.py に保存して
ルートから PYTHONPATH=computations python3 -P /tmp/qc22.py で実行する。

係数は有理関数体に i と X を添加したもの。恒等式は X² の代入後に分子を比較する。
非零が必要なのは D と X で、位置と文字は 0 から数える。総ビット和零の64語は各置換と
回転で保たれ、それ以外の係数は零。各一移動の最高倍率は test の末尾の引数である。
行列積での射影比較は X を可逆な不定元として行う。軸の検査 axis は重み非零の全語を扱う。
加法核は頂点を含む語が頂点を一個しか含まないことから一次で尽き、
[枠の計算](../../computations/verify_zero_exchange_projective_flags.py) の定数行の階数3で余分な方向を排除する。
安定群全体の決定には原稿で引用した枠復元と置換の尽くし方も使う。

最後に40語の周辺和、24語の面、指数行列と旗の重み零成分を検算する。

~~~python
from itertools import product
from verify_negative_shift_planes import (
    A,B,J,X,Y,a,b,d,z,s,K,words,coefficients,lift,degree_zero,axis)
from verify_negative_component_quotient import c
from sympy.matrices.normalforms import smith_normal_form

I=[s.eye(4)]*4
R=[s.diag(1,-1,1,-1)]*4
H=[J]*4
T=degree_zero([m.subs({Y:X,z:-1}) for m in B],A)
U=lift([0,1,0,1],[[1,1,1,-1],[1]*4,[1,1,-1,1],[1,1,-1,-1]])
F=lift([1,1,0,0],[[1,s.I,1,s.I],[1,s.I,-1,-s.I],
                  [1,s.I,1,s.I],[1,-s.I,1,-s.I]])
M=[s.eye(4)[:,[i^(i>>1)^j for i in K]]*s.diag(1,(-1)**l,X,-(-1)**l*X)
   for l,j in enumerate([3,2,2,3])]
P=degree_zero(F,A)
Q=degree_zero(M,A)
def mul(G,L):return [g*l for g,l in zip(G,L)]
def ad(G,L,h=0):return [(g*l*g.inv()).applyfunc(s.factor) for g,l in
                         zip(G[-h:]+G[:-h],L[-h:]+L[:-h])]
def eq(G,L):
    for g,l in zip(G,L):
        m=(g*l.inv()).applyfunc(s.cancel)
        assert m==s.eye(4)*m[0,0] and m[0,0]!=0
def test(v,Z,g,h,sq,mu):
    W=coefficients(s.Matrix(2,2,v),s.Integer(Z))
    for w in words:
        u=[next(i for i in K if g[j][i,w[j]]) for j in K]
        y=tuple(u[-h:]+u[:-h])
        assert y in W
        f=s.prod(g[j][u[j],w[j]] for j in K)
        assert s.factor((W[w]*f-mu*W[y]).expand().subs(X**2,sq))==0
test([a,b,b,-a],-1,U,0,-(a*a+b*b)/(-2),-1)
test([a,d,-a,d],-1,F,1,-a*d,1)
test([a,-(a+d)/2,0,d],0,M,1,-a*d,X**2)
test([a,b,-a-d,d],0,A,1,-a*d-b*(a+d),X**2)
test([a,b,b-a-d,d],-1,A,1,(b*(b-a-d)-a*d)/2,X**2)
print('Five Laurent identities on 64 words each: PASS')
eq(mul(T,T),H)
eq(mul(U,U),I)
eq(ad(U,T),mul(H,T))
eq(ad(A,U,1),mul(mul(H,T),U))
eq(ad(A,T,1),T)
eq(mul(P,P),mul(H,R))
eq(ad(A,P,1),mul(R,P))
eq(mul(Q,Q),I)
eq(ad(A,Q,1),Q)
eq(ad(Q,R),mul(H,R))
for g in (A,T,U,P,M):
    eq(ad(g,H,int(g is A or g is M)),H)
    eq(ad(g,R,int(g is A or g is M)),mul(H,R) if g is M else R)
axis()
L=[s.Matrix([[0,1,0,0],[1,0,0,0],[0]*4,[0]*4]),
   s.Matrix([[0]*4,[0]*4,[0,0,0,-1],[0,0,-1,0]])]*2
for g in (U,T):assert ad(g,L)==L
N=[-s.eye(4)[:,2]*s.eye(4)[3,:],s.eye(4)[:,0]*s.eye(4)[1,:]]*2
N[3]=N[3].T
for g in (A,M):assert ad(g,N,1)==N
assert ad(H,N)==N and ad(R,N)==[-v for v in N]
W=coefficients(s.Matrix([[a,b],[0,d]]),s.S.Zero)
tags=[w for w,f in W.items() if f and (not f.free_symbols or f==a)]
E=s.Matrix([[int(w[j]==i) for j in K for i in K] for w in tags])
di=[abs(t) for t in smith_normal_form(E,domain=s.ZZ).diagonal() if t]
assert di==[1]*11+[2,2]
print('Projective relations, torus, additive kernel and Smith factors: PASS')
from verify_negative_component_quotient import D
W=coefficients(s.Matrix([[a,b],[c,d]]),s.S.Zero)
C={w for w,f in W.items() if f and not f.free_symbols}
B0={w for w,f in W.items() if f in (c,-c,c/D,-c/D)}
extra={(2,0,2,0),(2,0,3,1),(2,1,2,1),(3,0,2,1)}
assert len(C)==36 and len(B0)==4 and extra<=C
def weight(w):return 4 if w in B0 else 1+int(w in extra)
assert all(sum(weight(w) for w in C|B0 if w[j]==l)==14 for j in K for l in K)
E=s.Matrix([[int(w[j]==i) for j in K for i in K] for w in C|B0])
assert E.rank()==13
V=(3,1,3,0)
P0=(2,0,2,1)
def wt(w):return sum(-4 if i==v else 1+int(i==p) for i,v,p in zip(w,V,P0))
edge={w:f.subs(c,0) for w,f in W.items() if f.subs(c,0)}
assert all(wt(w)>=0 for w in edge) and wt((0,0,2,2))>0
face=[w for w in edge if wt(w)==0]
assert len(face)==24
assert all(sum(w[j]==i for w in face)==6 for j in K for i in K)
E=s.Matrix([[int(w[j]==i) for j in K for i in K] for w in face])
ex=s.Matrix([[edge[w].as_powers_dict().get(p,0) for p in (a,d)] for w in face])
assert E.rank()==E.row_join(ex).rank()==11
for w in face:
    assert s.cancel(edge[w]/(a**edge[w].as_powers_dict().get(a,0)*
                              d**edge[w].as_powers_dict().get(d,0))) in (1,-1)
print('Balanced 40 words and common closed face of 24 words: PASS')
def degree(w):
    return sum(int(i==p)-int(i==v) for i,p,v in zip(w,P0,V))
assert all(degree(w)>=0 for w in edge)
for i,j in product(range(2),repeat=2):
    assert edge.get((i,0,j,0),0)==(a if i==j==0 else -d if i==j else 0)
    for l,m in product(range(2),repeat=2):
        assert edge.get((i,l+2,j,m+2),0)==int((i^j^l^m)==0)
print('Intrinsic flag and two middle tensors: PASS')
~~~

~~~text
Five Laurent identities on 64 words each: PASS
Projective relations, torus, additive kernel and Smith factors: PASS
Balanced 40 words and common closed face of 24 words: PASS
Intrinsic flag and two middle tensors: PASS
~~~
