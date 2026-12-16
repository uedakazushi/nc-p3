# 有限安定群の極値と二十点の置換

[最大位数と等号](../../sections/sharp_finite_stabilizer.tex)は、一辺の延長、固定点での三文字表現と点グラフの幾何を使う。
射影安定群が有限という仮定を置く。無限群の中の有限部分群には対角格子の議論をそのまま使えない。
[Walsh例の二つの積](walsh-inverse-check.md)と[通常表示の全ファイバー](walsh-fiber-check.md)で例外点の存在と群を独立に検算する。

## 有限計算

下では法四での指標、整数格子のSmith標準形、六式の三次交差、全二十点と射影変換の置換を検算する。
複素近似を使わず、四乗根はガウス整数の対で与える。
五組の偶置換から得る部分群を、点の対応で共役しても射影的に実現できる部分群と照合する。
最後に一移動の全剰余類を取り、同じ点集合を二つの位置で独立に動かせると仮定せず、全共役類を求める。
二つの240元軌道も巡回型で分かれる。この判定を他の安定群に拡張する主張は含まない。

~~~sh
python3 - <<'PY'
from itertools import product
from sympy import eye, zeros, Matrix, kronecker_product, ZZ
from sympy.matrices.normalforms import smith_normal_form
E=eye(6)
L=zeros(16,6)
weights=[]
for i in range(3):
    j=(i-1)%3
    weights.extend([E[i,:]-E[j,:]-E[3+j,:],E[3+i,:]-E[i,:]-E[3+j,:]])
    L[4*(i+1),i]=L[i+1,i+3]=1
    L[(j+1)*5,i]=L[4*(i+1)+j+1,3+i]=-1
M=Matrix.vstack(*weights)
assert sorted(abs(z) for z in smith_normal_form(M,domain=ZZ).diagonal())==[1,1,1,1,4,4]
assert [n for n in range(13,17) if any((1+r+r*r)%n==0 for r in (3,-3))]==[13]
assert 20%13>4 and all(6*a+10*b+12*c+15*d!=19 for a,b,c,d in product(range(4),repeat=4))
assert Matrix.hstack(kronecker_product(L,eye(4)),kronecker_product(eye(4),L)).rank()==48
print('Lattice and cubic overlap verified')
I=range(4)
zero=(0,0)
def add(v):return tuple(map(sum,zip(*v)))
def times(a,b):
    x,y=a; u,v=b
    return x*u-y*v,x*v+y*u
roots=[(1,0),(0,1),(-1,0),(0,-1)]
def pt(i,j):return (roots[0],roots[i%4],roots[j%4],roots[(-i-j)%4])
points=[tuple((int(i==j),0) for i in I) for j in I]+[pt(i,j) for i,j in product(I,repeat=2)]
def index(v):
    h=next(i for i in I if v[i]!=zero)
    return next(i for i,p in enumerate(points) if tuple(times(v[h],z) for z in p)==v)
T=(0,2,3,1)+tuple(index(pt(j-i,-i-2*j)) for i,j in product(I,repeat=2))
assert len(set(T))==20
for p,t in zip(points,T):
    q=points[t]
    for i in range(3):
        a=i+1; b=(i-1)%3+1
        assert times(p[a],q[0])==times(p[b],q[b])
        assert times(p[0],q[a])==times(p[a],q[b])
def mul(g,h):return tuple(g[i] for i in h)
def inv(g):return tuple(g.index(i) for i in range(len(g)))
def transform(p):
    signs=((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))
    return tuple(add([times((s,0),v) for s,v in zip(row,p)]) for row in signs)
gen=[tuple(index(transform(p)) for p in points)]
for d in [pt(1,0),pt(0,1)]:
    gen.append(tuple(index(tuple(map(times,p,d))) for p in points))
for g in [(1,2,3,0),(0,1,3,2)]:
    gen.append(tuple(index(mul(p,g)) for p in points))
queue=[tuple(range(20))]
G=set(queue)
for g in queue:
    for h in gen:
        y=mul(g,h)
        if y not in G:
            G.add(y);queue.append(y)
blocks=sorted(set(tuple(sorted(g[:4])) for g in G))
assert len(G)==1920 and len(blocks)==5 and len(set(sum(blocks,())))==20
def act(g):
    return tuple(blocks.index(tuple(sorted(g[i] for i in b))) for b in blocks)
def even(v):return sum(x>y for j,x in enumerate(v) for y in v[j+1:])%2==0
assert len(set(map(act,G)))==120
K=[g for g in G if act(g)==tuple(range(5))]
assert len(K)==16 and all(mul(g,g)==queue[0] for g in K)
H={g for g in G if even(act(g))}
assert len(H)==960 and H=={g for g in G if mul(T,mul(g,inv(T))) in G}
def cycles(g):
    S=set(range(len(g))); out=[]
    while S:
        i=min(S); n=0
        while i in S:
            S.remove(i);i=g[i];n+=1
        out.append(n)
    return tuple(sorted(out))
C={mul(inv(s),T) for s in G-H}
check=[]
while C:
    g=min(C)
    D={mul(h,mul(g,inv(h))) for h in H}
    assert D<=C
    C-=D
    check.append((len(D),cycles(g)))
assert sorted(check)==[(40,(2,2,2,2,4,4,4)),(120,(1,1,1,1,2,2,4,4,4)),
    (240,(1,1,2,4,4,4,4)),(240,(4,8,8)),(320,(2,6,12))]
print('1920 projective maps, 960 extensions and five cycle types verified')
PY
~~~
