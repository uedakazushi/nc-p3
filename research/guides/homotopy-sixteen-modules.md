# 五つのホモトピーからの十六表示

[主原稿](../../sections/homotopy_sixteen_modules.tex)の量子例を独立に組み立てる。[乗法規約](../../sections/walsh_center_six.tex)は $x^a x^b=i^{m(a,b)}x^{a+b}$ とし、他方の原始四乗根では共役する。四始点では同じ積を使う。最高基底の単元倍は余核次元を変えない。

1. 通常の可換Koszul複体で、語の一字を抜き外積の先頭に入れ、前後を左右に掛ける操作を全切断で足す。微分との交換子は隣接項の相殺で左右の差となる。多重次数 $u$ の中心語について、入力総次数 $v$ でこの操作に $i^{m(u,v)}$ を掛けると、積を上記の規約に変えた複体上で両側線型となる。これは $m(u,a)=m(a,u)\bmod 4$ と双線型性による。テンソルの各対の位相を掛けて可換の場合のベクトル空間に移せば、隣接積が通常の積になるので微分の式は保たれる。
2. 交代積の位相は各対から来る $i^e$ で、外積の符号を入れると全順序が同じ寄与をする。四乗の一つを省くとき、積の語をその場所に移す符号と省略符号の積は負になる。左右指数 $a,b$、最高外積の指数 $w$ からテンソルに戻す際に指数から $m(a,w)+m(a+w,b)$ を引く。剰余0の外積商では重複する基底の片方を落とす。
3. 各成分で行と列の重みの和を調べる。行列式の多重次数は $(64,64,64,64)$ である。整数の二倍サイズの行列の行列式は元の行列式と係数共役の積に等しい。従ってその各単項式の指数は $4n_j+n_4=128$（$0\le j<4$）を満たし、$(1,1,1,t,1)$ への制限で相異なる次数0から32となる。33点の検算から積は $F^{32}$、従って既約性と一意分解により元の行列式は単元倍を除き $F^{16}$ である。階数は二倍サイズでの値の半分である。全点の余核次元の証明には本文の単項式基底を使う。

Python 3 と python-flint 0.9.0 で次を実行する。整数以外への丸めは用いない。

```python
from itertools import product
from math import comb
from collections import defaultdict
from flint import fmpz_mat
w=(1,1,1,1)
words=[(i,)*4 for i in range(4)]+[(0,1,2,3)]
def count(word):return tuple(word.count(i) for i in range(4))
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def m(a,b):return -a[2]*b[1]+a[3]*b[1]-a[3]*b[2]
def basis(d):return {v:i for i,v in enumerate(a for a in product(range(d+1),repeat=4) if sum(a)==d)}
V=list(map(count,words))
U=[(1,0),(0,1),(-1,0),(0,-1)]
def C(n):
    coeff=defaultdict(int)
    for i in range(5):
        rows=[words[j if i!=j else 4] for j in range(4)]
        e=sum(m(count(a),count(b)) for t,a in enumerate(rows) for b in rows[:t])
        for cuts in product(range(4),repeat=4):
            if sum(cuts)!=n or any(row[c]!=j for j,(row,c) in enumerate(zip(rows,cuts))):continue
            a=count(sum((row[:c] for row,c in zip(rows,cuts)),()))
            b=count(sum((row[c+1:] for row,c in zip(rows,cuts)),()))
            exponent=e-m(a,w)-m(add(a,w),b)
            coeff[i,a,b,exponent%4]+=1 if i==4 else -1
    return coeff
for j in range(-4,13):
    diff=defaultdict(int)
    for (i,a,b,e),c in C(j).items():
        r=(e+m(V[i],a))%4
        diff[add(a,V[i]),b,r%2]+=c*(-1)**(r//2)
    for (i,a,b,e),c in C(j+4).items():
        r=(e+m(b,V[i]))%4
        diff[a,add(b,V[i]),r%2]-=c*(-1)**(r//2)
    assert not any(diff.values())
print('17 bidegree identities')
for r in range(4):
    n=4+r
    E,L,F,K=map(basis,[r,n,4-r,8-r])
    J=[(i,b) for i in range(5) for b in F if r or b not in V or i<=V.index(b)]
    Q=[b for b in F if r or b not in V]
    q0=len(K)+5*len(E)
    N=len(L)+len(J)+len(E)
    assert N==q0+len(Q)+(r==0)
    gens=[len(E),len(L),len(J),0,0]
    rel=[0,5*len(E),len(K),len(Q),int(r==0)]
    for t in range(18):
        assert sum((a-b)*comb(t-j+4,4) for j,(a,b) in enumerate(zip(gens,rel)) if j<=t)==comb(4*t+r+3,3)
    rows=[sub((2,)*4,a) for a in L]+[sub(add(V[i],b),(2,)*4) for i,b in J]+[sub((2,)*4,a) for a in E]
    cols=[sub((2,)*4,b) for b in K]+[sub(add(V[i],a),(2,)*4) for i in range(5) for a in E]+[sub((2,)*4,b) for b in Q]+([(2,)*4] if not r else [])
    assert tuple(map(sum,zip(*(rows+cols))))==(64,)*4
    entries=[]
    def entry(y,x,c,*idx):
        assert add(rows[y],cols[x])==tuple(sum(V[i][j] for i in idx) for j in range(4))
        entries.append((y,x,c[0],c[1],idx))
    for (i,a,b,e),c in C(n).items():entry(L[a],K[b],tuple(c*z for z in U[e]),i)
    for i in range(5):
        for a,t in E.items():
            col=len(K)+i*len(E)+t
            entry(L[add(a,V[i])],col,U[m(V[i],a)%4])
            entry(N-len(E)+t,col,U[0],i)
    for t,(i,b) in enumerate(J):
        row=len(L)+t
        entry(row,K[add(b,V[i])],U[m(V[i],b)%4])
        if b in Q:entry(row,q0+Q.index(b),U[0],i)
        else:entry(row,N-1,U[0],i,V.index(b))
    def realification(s):
        B=fmpz_mat(2*N,2*N)
        for y,x,a,b,idx in entries:
            c=1
            for i in idx:c*=s[i]
            B[y,x]+=c*a;B[y+N,x+N]+=c*a
            B[y,x+N]-=c*b;B[y+N,x]+=c*b
        return B
    for t in range(-16,17):
        A=realification([1,1,1,t,1])
        assert A.det()==(1+t)**32,(r,t,A.det())
    ranks=[]
    for s in [[1,1,1,-1,1],[1,1,1,0,0],[1,1,0,0,0],[1,0,0,0,0]]:
        B=realification(s)
        assert B.rank()%2==0
        ranks.append(N-B.rank()//2)
    assert ranks==[16,16,28,37]
    print(r,N,ranks,flush=True)
print('PASS')
```

```text
17 bidegree identities
0 201 [16, 16, 28, 37]
1 160 [16, 16, 28, 37]
2 144 [16, 16, 28, 37]
3 160 [16, 16, 28, 37]
PASS
```
