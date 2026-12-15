# 三乗補正、等差数列と三重みが等しい方向

[二文字形式の補正](../../sections/graded_binary_correction.tex)と[等差数列](../../sections/graded_progression_spectrum.tex)では、有理関数体上の二符号の巡回、階数比較に使う行列、同時Jordan変形を検査する。順序付き全パラメーターの開条件、基底変換と特殊化は各節の証明を使う。

[三次テンソルの組](../../sections/graded_ternary_spectrum.tex)では、同時対角かつ文字数の階数三の領域を全列挙する。三つの独立な文字数を選ぶ全ての方法で両行列の行列式を求め、指数の分母をその絶対値に制限する。三乗語には巡回一回の条件を使う。各々の解に全ての追加共鳴を戻し、同時置換と全体倍率で重複を除く。三文字全部が同じ語と、巡回軌道の長さ三の語を区別する。三つの異なる文字を使うときは二軌道がある。単冪部分と文字数の階数が低い場合は本文で別途扱う。

最初の一行に続く出力の各行は、行番号、巡回行列の三指数、規格化した自己同型の二指数と最高倍率の指数、評価の係数行列と微分作用の二つの証明用行列式、最後に配置と倍率を含めた次元である。行列式は辞書順で独立な行を順に採り、整数で計算して433で割った剰余を取る。原始72乗根の像は有限体の最小正原始元の六乗である。非零値は標数零での最大階数を証明する。零はその方法で階数を証明していないことを表し、除外には本文の別証明を使う。一般族の存在に使う一例から全点の正則性を推定しない。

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
u,v,l=symbols('u v l')
for e in [1,-1]:
 W=cycle(dict(zip("0123 0132 0213 0231 0312 0321 1113 2220 1122 1212 0303".split(),[A,B,C,D,E,F,p,r,l,(e+1)*u/2,(e+1)*v/2])),[e,1,e,1])
 for x,y,H in [('01 10','23 32',[[A,B],[-D,-F]]),
               ('02 20 11','13 31 22',[[C,D,-e*r],[-e*B,-e*E,r],[p,-p,l]]),
               ('03 30 12 21','03 30 12 21',
                [[v,0,E,F],[0,-v,-A,-C],[e*E,-e*A,u,-l],[e*F,-e*C,-e*l,-u]])]:
    X=Matrix(H)
    if e<0:X=X.subs({u:0,v:0})
    eq(W(x.split(),y.split()),X)
 a,b,c,d,m,n,s=symbols('a b c d m n s')
 L=diag(1,e)
 T=Matrix([[a,b],[c,d]]) if e>0 else diag(a,d)
 M=Matrix([[m,n],[s,t]]) if e>0 else diag(m,t)
 U=Matrix([p,r if e>0 else 0])
 words={prefix.format(i,j):Q[i-2,j-2] for prefix,Q in [('01{}{}',T),('0{}{}1',l*T),('0{}1{}',T*M)]
        for i in range(2,4) for j in range(2,4) if Q[i-2,j-2]!=0}
 words.update({'1112':U[0],'1113':U[1]})
 W=cycle(words,[1,1,1,e])
 eq(W('02 03 20 30 11'.split(),'12 13 21 31'.split()),
    Matrix.vstack((T*M).row_join(l*T),(-L*T.T).row_join(-L*(T*M).T),U.T.row_join(-U.T)))
N=Matrix([[s,1],[0,-s]])
T=Matrix([[a,d-s*a],[-d-s*a,0]])
M=(-1+n*s)*eye(2)+n*N.T
U=Matrix([p,0])
eq(M.T*T*M,(1-2*n*s)*T)
eq(M.T*U,-(1-2*n*s)*U)
eq((eye(2)+N)*T*(eye(2)+N.T),(1-s*s)*T)
eq((eye(2)+N)*U,(1+s)*U)
print('Both signs checked, including the Jordan family')
from itertools import combinations,product,permutations
from itertools import combinations_with_replacement
from sympy import Matrix
W=[a for a in product(range(4),repeat=3) if sum(a)==3]
def possible(R,kind):
 Q=Matrix([tuple(int(j!=0) for j in a) if kind=='N' and 3 in a else a for a in R])
 if kind=='M':Q=Matrix([[a[0],a[1],-1] for a in R])
 d=abs(int(Q.det()))
 assert d and 72%d==0
 return {tuple((x% d)*(72//d)%72 for x in u) for u in product(range(d),repeat=3) if all(sum(i*j for i,j in zip(a,u))%d==0 for a in Q.tolist())}
L={}
for S in combinations(W,3):
 if not Matrix(S).det():continue
 for N in possible(S,'N'):
    for M in possible(S,'M'):
        g,h,k=M
        R=[a for a in W if sum(i*j for i,j in zip(a,N))%72==0 and all(q!=3 or n==0 for q,n in zip(a,N)) and (a[0]*g+a[1]*h-k)%72==0]
        if any(len({u[1:] for a in R for u in permutations(sum(([j]*a[j] for j in range(3)),[])) if u[0]==i})<2 for i in range(3)):continue
        def orb(p):
            a,b,c=[(g,h,0)[i] for i in p]
            return tuple(N[i] for i in p),((a-c)%72,(b-c)%72,(k-3*c)%72)
        if (N,M)!=min(map(orb,permutations(range(3)))):continue
        L[N,M]=R
import sympy as sp
P=433
assert sp.isprime(P)
z=pow(int(sp.primitive_root(P)),6,P)
x=sp.symbols('x:3')
def cert(A):
    pivots=[]
    basis={}
    for j,row in enumerate(A):
        v=[int(a)%P for a in row]
        for i in range(len(v)):
            if not v[i]:continue
            if i in basis:
                v=[(a-v[i]*b)%P for a,b in zip(v,basis[i])]
            else:
                basis[i]=[(a*pow(v[i],-1,P))%P for a in v]
                pivots.append(j)
                break
    if len(basis)!=len(A[0]):return 0
    det=int(Matrix([A[j] for j in pivots]).det())%P
    assert det
    return det
def examine(N,M,R):
    m=M[:2]+(0,)
    support=[]
    for a in R:
        t=sum(([j]*a[j] for j in range(3)),[])
        support.append(tuple(t))
        if a==(1,1,1):support.append((0,2,1))
    f={}
    for i,t in enumerate(support):
        val=(1+5*i+i*i)%P
        for j in range(3):
            f[t]=val
            val=val*pow(z,-N[t[0]],P)%P
            t=t[1:]+t[:1]
    ev=Matrix(3,3,lambda i,j:sum(x[k]*f.get((k,i,j),0) for k in range(3)))
    minors=[ev.extract(i,j).det() for i in combinations(range(3),2) for j in combinations(range(3),2)]
    Q=[[sp.Poly(a,*x).coeff_monomial(u*v) for u,v in combinations_with_replacement(x,2)] for a in minors]
    units=[(i,j) for i,j in product(range(3),repeat=2) if N[i]==N[j] and m[i]==m[j]]
    A=[]
    for t in product(range(3),repeat=3):
        A.append([sum(f.get(t[:l]+(j,)+t[l+1:],0) for l in range(3) if t[l]==i) for i,j in units])
    return cert(Q),cert(A),len(support)+15-len(units)
assert len(L)==43
for j,((N,M),R) in enumerate(sorted(L.items()),1):
    q,a,n=examine(N,M,R)
    assert (q==0)==(j in (7,8,36,37,42,43))
    assert (a==0)==(j in (3,19,21,29,30,34,35,38,39,40,41))
    print(j,*N,*M,q,a,n)
PY
```

```text
Both signs checked, including the Jordan family
1 0 0 0 0 0 0 13 304 17
2 0 0 0 0 36 0 354 239 16
3 0 0 0 0 36 36 92 0 15
4 0 0 0 18 36 0 261 394 15
5 0 0 0 18 36 36 261 394 15
6 0 0 0 24 48 0 110 108 17
7 0 0 0 24 48 24 0 354 15
8 0 0 0 24 48 48 0 79 15
9 0 0 36 0 0 0 77 414 16
10 0 0 36 0 36 0 306 394 15
11 0 0 36 0 36 36 127 394 15
12 0 0 36 18 54 18 388 39 15
13 0 0 36 18 54 54 217 394 15
14 0 0 36 36 36 36 77 414 16
15 0 18 36 0 0 0 217 39 15
16 0 18 36 0 36 0 217 39 15
17 0 18 36 36 18 36 217 39 15
18 0 18 36 36 54 36 217 39 15
19 0 36 36 0 0 0 189 0 15
20 0 36 36 0 36 0 306 394 15
21 0 36 36 36 0 36 189 0 15
22 0 36 54 0 0 0 306 394 15
23 0 36 54 18 54 54 306 394 15
24 0 36 54 36 36 36 306 394 15
25 0 36 54 54 18 18 306 394 15
26 8 32 56 0 0 0 253 79 15
27 8 32 56 24 48 48 253 79 15
28 8 32 56 48 24 24 253 79 15
29 12 48 48 0 0 0 2 0 14
30 12 48 48 36 0 0 2 0 14
31 16 40 64 0 0 0 282 354 15
32 16 40 64 24 48 24 282 354 15
33 16 40 64 48 24 48 282 354 15
34 24 24 24 0 0 0 232 0 14
35 24 24 24 0 36 0 257 0 14
36 24 24 24 24 48 24 0 354 15
37 24 24 24 24 48 48 0 79 15
38 24 24 60 0 0 0 37 0 14
39 24 24 60 36 36 36 37 0 14
40 48 48 48 0 0 0 168 0 14
41 48 48 48 0 36 0 334 0 14
42 48 48 48 24 48 24 0 354 15
43 48 48 48 24 48 48 0 79 15
```
