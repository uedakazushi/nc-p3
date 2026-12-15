# 中山の共鳴面と一次元方向

[面の分類](../../sections/graded_spectrum_surfaces.tex)、[全経路の指標](../../sections/equivariant_path_characters.tex)、[方向の表](../../sections/graded_spectrum_directions.tex)を参照。仮定は標数零の代数閉体、標準四窓。次は有理関数体で巡回を展開し、二切断、二文字の両交換グラフ、単冪変形を確認する。分母は使う開条件で可逆。Jordan族の原点とスカラー部分への閉包包含は本文で別に示す。表は35個の文字数から二つを取る全595対の整数小行列式を使い、原始方向ごとに全語を巡回隣接和で検査する。各出力行は四重み、残る文字数の有理階数、文字数一覧、総重み零から除いた個数を示す。これは候補の検査でありAS判定を代替しない。

```sh
python3 - <<'PY'
from sympy import symbols,Matrix,eye,zeros,cancel,diag,prod
from itertools import product,combinations
A,B,C,D,E,F,p,r,t=symbols('A B C D E F p r t')
def cycle(data,L):
    v={}
    for w,c in data.items():
        for j in range(4):
            assert w not in v or v[w]==c
            v[w]=c
            c=-L[int(w[0])]*c
            w=w[1:]+w[0]
        assert v[w]==c
    return lambda u,z:Matrix([[v.get(i+j,0) for j in z] for i in u])
def eq(X,Y):
    assert (X-Y).applyfunc(cancel)==zeros(*X.shape)
W=cycle(dict(zip("0123 0132 0213 0231 0312 0321 0101 2323 0001".split(),[A,B,C,D,E,F,p,r,t])),[1]*4)
for u,v,Q in [('02 20','13 31',[[C,D],[-B,-E]]),('03 30','12 21',[[E,F],[-A,-C]])]:
    eq(W(u.split(),v.split()),Matrix(Q))
    eq(W(v.split(),u.split()),Matrix(Q).T)
q='01 10 23 32 00'.split()
eq(W(q,q),Matrix([[p,0,A,B,t],[0,-p,-D,-F,-t],[A,-D,r,0,0],[B,-F,0,-r,0],[t,-t,0,0,0]]))
print('six permutations and three cyclic corrections')
a,b,c,d,m,n,s=symbols('a b c d m n s')
for U,M,k in [(Matrix([[0,a],[b,0]]),diag(m,n),1),(diag(a,b),diag(m,-m),1),
              (diag(a,b),diag(m,m),-1),(diag(a,b),diag(m,-m),-1),
              (Matrix([[0,a+s*b],[-a+s*b,b]]),m*Matrix([[1+s,1],[0,1-s]]),1)]:
    L=diag(1,k)
    g=M.det() if U[0,0]==0 else m*m
    eq(M.T*U*M,g*U)
    words={prefix.format(i,j):Q[i,j] for prefix,Q in [('23{}{}',U),('2{}{}3',g*U),('2{}3{}',U*M)]
           for i,j in product(range(2),repeat=2) if Q[i,j]!=0}
    W=cycle(words,[1,k,1,1])
    Z=L*U.T*U.inv()*M.T/g
    T=-g*M.T.inv()
    eq(Z*T,T*Z)
    eq(Z*U*Z.T,U/g)
    eq(T*U*T.T,g*U)
    for z,w,X in [('2','3',Z),('3','2',T)]:
        front=[z+i for i in '01'];back=[i+z for i in '01']
        col=[w+i for i in '01']+[i+w for i in '01']
        eq(W(back,col),-X*W(front,col))
        assert W(front,col).rank()==2
    eq(W(['32'],['00','01','10','11']),-g*W(['23'],['00','01','10','11']))
print('two invertible graph relations, all binary cases including the Jordan family')
N=Matrix([[s,1],[0,-s]])
U=Matrix([[a,c-s*a],[-c-s*a,0]])
P=eye(2)+N
M=m*eye(2)+n*N.T
eq(N*U+U*N.T,zeros(2))
eq(P*U*P.T,(1-s*s)*U)
eq(P*U*M*P.T,(1-s*s)*U*M)
eq(M.T*U*M,M.det()*U)
print("unipotent specialization")
from itertools import combinations,product,permutations
from math import gcd
from sympy import Matrix
words=[a for a in product(range(5),repeat=4) if sum(a)==4]
slopes=set()
for a,b in combinations(words,2):
    m=Matrix([[1]*4,a,b])
    w=[int((-1)**i*m[:,[j for j in range(4) if j!=i]].det()) for i in range(4)]
    if not any(w):continue
    slopes.add(min(tuple(sorted(e*x//gcd(*w) for x in w)) for e in [-1,1]))
for w in sorted(slopes):
    pairs={x+y for x,y in combinations(w,2)}
    def valid(a):
        ls=sum(([i]*j for i,j in enumerate(a)),[])
        return any(all(w[u[i]]+w[u[i-1]] in pairs for i in range(4)) for u in permutations(ls))
    active=[a for a in words if sum(i*j for i,j in zip(a,w))==0]
    allowed=[a for a in active if valid(a)]
    print(*w,Matrix(allowed).rank(),*(''.join(map(str,a)) for a in allowed), 'lost',len(active)-len(allowed))
W=cycle(dict(zip('0123 0132 0213 0231 0312 0321 1112 2220'.split(),[A,B,C,D,E,F,p,r])),[1]*4)
for x,y,Q in [('01 10','23 32',[[A,B],[-D,-F]]),('03 30 11','12 21',[[E,F],[-A,-C],[p,-p]]),
              ('02 20','13 31 22',[[C,D,-r],[-B,-E,r]])]:
    eq(W(x.split(),y.split()),Matrix(Q))
    eq(W(y.split(),x.split()),Matrix(Q).T)
print('two triple corrections')
PY
```

```text
six permutations and three cyclic corrections
two invertible graph relations, all binary cases including the Jordan family
unipotent specialization
-9 -1 3 7 3 0310 1030 1111 lost 0
-5 -1 3 3 3 0301 0310 1102 1111 1120 lost 0
-3 -1 1 3 3 0220 0301 1030 1111 2002 lost 0
-3 0 1 2 2 1030 1111 lost 1
-3 1 1 1 3 1003 1012 1021 1030 1102 1111 1120 1201 1210 1300 lost 0
-2 0 1 1 2 1102 1111 1120 lost 1
-1 -1 1 1 3 0202 0211 0220 1102 1111 1120 2002 2011 2020 lost 0
-1 0 0 1 3 0040 0130 0220 0310 0400 1021 1111 1201 2002 lost 0
two triple corrections
```
