# 中央二重の方向と中山特性多項式が一定の成分

[中央二重の全次数判定](../../sections/graded_middle_regularity.tex)、[動く成分の全数](../../sections/graded_middle_components.tex)、[一定の場合の候補](../../sections/graded_stationary_spectra.tex)を参照。最初は有理関数体で二文字行列の移送と巡回条件を検査する。単元条件、次数三の関係空間の一致、歪Laurent環への埋込み、線型複体の完全性は本文の証明を使う。

続いて整数Hermite形、Smith形と円分体の根の指数で計算する。35行の全ての四元部分集合を列置換で縮約し、純四乗と二語反復の巡回条件、各和の関係次元と評価階数を使う。24次までの群環検査は `computations/verify_nakayama_support_bound.py` の positive と同じ必要条件だけを使う。一般に固有値が重なるときは単冪を戻す可能性があるため、共鳴語に等号の行も足して階数を計算する。

単純スペクトルについては巡回軌道の全ての非空部分集合をマスクで列挙する。出力は位数、四固有値の指数、斜線の後に関係の逆指標対の三指数、台と評価階数の検査に残る個数、単項式及び二項式の消去後の個数。項の個数は行列式展開で相殺する前に数える。三項以上を無視する場合は上界に限る。位数7,14,20,28については各残存支持で三項以上の式がないことも確認し、正重み、原始根の取り替えで得る多重集合数、Smith因子積、六つの置換語以外の巡回代表を出力する。最後の remaining 行はこの段階で残る32候補の全入力である。単純スペクトルは[次の検査](simple-stationary.md)で尽くす。原始根を固定して全ての成分を数えるときは単元倍の異なる多重集合を全て戻す。

```sh
python3 - <<'PY'
from sympy import Matrix,eye,symbols,cancel,zeros
from itertools import product
def eq(X,Y):
    assert (X-Y).applyfunc(cancel)==zeros(*X.shape)
B=Matrix(2,2,symbols('b:4'))
M=Matrix(2,2,symbols('m:4'))
K=Matrix(2,2,symbols('k:4'))
A=M.T*B*M
C=B*M
phi=K*C.T*B.inv()
psi=-M.T.inv()
eq(phi*C,K*A.T)
eq(psi*A*psi.T,B)
eq(phi*B*phi.T,K*A*K.T)
eq(C*psi.T,-B)
eq(phi*psi*A,-K*A.T)
J=Matrix([[0,1],[-1,0]])
H=Matrix(2,2,symbols('h:4'))
H=H+H.T
for i,j,k,l in product(range(2),repeat=4):
    def val(a,b,c,d):
        return J[a,b]*H[c,d]+H[a,b]*J[c,d]
    assert (val(i,j,k,l)+val(j,k,l,i)).expand()==0
print('two graph relations, both transfers, alternating factor')
from itertools import combinations,product,permutations,combinations_with_replacement
from flint import fmpz_mat
from math import gcd
from collections import Counter
W=[a for a in product(range(5),repeat=4) if sum(a)==4]
U=list(permutations(range(4)))
def canon(n,x):
 return n,min(tuple(sorted(u*i%n for i in x)) for u in range(1,n+1) if gcd(u,n)==1)
def spectral():
 seen=set()
 bins=set()
 nonsing=0
 for C in combinations(W,4):
    if C in seen:continue
    for p in U:seen.add(tuple(sorted(tuple(a[i] for i in p) for a in C)))
    H=fmpz_mat(C).hnf()
    if H[3,3]==0:continue
    nonsing+=1
    ds=[int(H[i,i]) for i in range(4)]
    assert all(not H[i,j] for i in range(4) for j in range(i))
    n=abs(int(H.det()))
    vecs=[()]
    for i in range(3,-1,-1):
        step=n//ds[i]
        assert all(sum(int(H[i,j])*v[j-i-1] for j in range(i+1,4))%ds[i]==0 for v in vecs)
        vecs=[((-sum(int(H[i,j])*v[j-i-1] for j in range(i+1,4))//ds[i])%step+a*step,)+v for v in vecs for a in range(ds[i])]
    for x in vecs:
        if any(4 in a and (2*x[a.index(4)]!=n) for a in C):continue
        w=gcd(n,*x)
        bins.add((n//w,tuple(sorted(i//w for i in x))))
 print('bases',len(seen),nonsing,len(bins))
 return sorted(set(canon(n,x) for n,x in bins))
L=spectral()
print(len(L),Counter(n for n,x in L))
def positive(n, x, relations):
    history = [[1]+[0]*(n-1)]
    steps = [x, relations, [-a for a in x], [0]]
    for degree in range(1, 25):
        result = [0]*n
        for j, chars in enumerate(steps[:degree], 1):
            for i, m in enumerate(history[-j]):
                for a in chars:
                    result[(i+a) % n] += m if j % 2 else -m
        if min(result) < 0:
            return False
        history.append(result)
    return True
def tryone(n,x):
    vals=[[(x[i]+x[j])%n for j in range(4)] for i in range(4)]
    avail=Counter(i for row in vals for i in row)
    possible=[i for i in range(n//2+1) if i in avail and -i%n in avail]
    V=[]
    for w in product(range(4),repeat=4):
        if sum(x[i] for i in w)%n:continue
        if w[0]==w[1]==w[2]==w[3] and 2*x[w[0]]!=n:continue
        if w[:2]==w[2:] and vals[w[0]][w[1]]:continue
        V.append(w)
    for b in combinations_with_replacement(possible,3):
        R=tuple(i for j in b for i in (j,-j%n))
        mult=Counter(R)
        if any(mult[i]>=avail[i] for i in mult):continue
        if not positive(n,x,R):continue
        words=[w for w in V if all(vals[w[i-1]][w[i]] in mult for i in range(4))]
        if not words:continue
        support=set(tuple(w.count(i) for i in range(4)) for w in words)
        eq=[[int(i==a)-int(i==b) for i in range(4)] for a,b in combinations(range(4),2) if x[a]==x[b]]
        if fmpz_mat(list(support)+eq).rank()<4:continue
        pairs={w[:2] for w in words}
        if any(sum(min(c,sum(vals[i][j]==s and (i,j) in pairs for j in range(4))) for s,c in mult.items())<3 for i in range(4)):continue
        if any(c>=sum(vals[i][j]==s for i,j in pairs) for s,c in mult.items()):continue
        yield b
ok={}
for n,x in L:
    passed=list(tryone(n,x))
    if passed:ok[n,x]=passed
print(len(ok),Counter(n for n,x in ok))
for (n,x),bs in ok.items():print(n,x,bs)

def charts(n,x,b):
    R=Counter(i for j in b for i in (j,-j%n))
    P={s:[(i,j) for i,j in product(range(4),repeat=2) if (x[i]+x[j])%n==s] for s in R}
    V=[];index={}; wt=[]
    for w in product(range(4),repeat=4):
        if w>min(w[i:]+w[:i] for i in range(4)):continue
        if sum(x[i] for i in w)%n:continue
        z=[(x[w[i-1]]+x[w[i]])%n for i in range(4)]
        if any(j not in R for j in z):continue
        if len(set(w))==1 and 2*x[w[0]]!=n:continue
        if w[:2]==w[2:] and z[0]:continue
        e=0
        for j in range(4):
            assert index.get(w,(len(V),e))==(len(V),e)
            index[w]=len(V),e
            e=(e+n-2*x[w[0]])%(2*n)
            w=w[1:]+w[:1]
        V.append(''.join(map(str,w)));wt.append(tuple(w.count(i) for i in range(4)))
    masks={w:1<<i for w,(i,e) in index.items()}
    rows={s:[sum(set(masks.get(u+v,0) for v in P[-s%n])) for u in P[s]] for s in R}
    def valid(M):
        for s,r in R.items():
            A=[i & M for i in rows[s] if i & M]
            if len(A)<=r:return False
            if r==1:
                for first,m in zip(P[s],rows[s]):
                    if not m&M:continue
                    if any(not M&masks.get(first+v,0) for v,i in zip(P[-s%n],rows[-s%n]) if M&i):return False
            if r>1:
                for first,m in zip(P[s],rows[s]):
                    if m&M and sum(bool(M&masks.get(first+v,0)) for v in P[-s%n])<2:return False
        for i in range(4):
            if sum(min(r,sum(u[0]==i and (q&M)!=0 for u,q in zip(P[s],rows[s]))) for s,r in R.items())<3:return False
        return True
    S=[]
    for M in range(1,1<<len(V)):
        if not valid(M):continue
        t=[i for i in range(len(V)) if M>>i&1]
        if fmpz_mat([wt[i] for i in t]).rank()==4:S.append(t)
    return V,wt,index,P,R,S


def equations(n,x,b,I,P,R,t):
    eq=[]; higher=[]
    for s,h in R.items():
        if s>(-s)%n:continue
        for ar in combinations(P[s],h+1):
            for ac in combinations(P[-s%n],h+1):
                terms=[]
                for p in permutations(range(h+1)):
                    fact=[I.get(ar[i]+ac[p[i]],(-1,0)) for i in range(h+1)]
                    if any(k not in t for k,z in fact):continue
                    sign=sum(p[i]>p[j] for i in range(h+1) for j in range(i+1,h+1))
                    terms.append(([k for k,z in fact],(sum(z for k,z in fact)+n*sign)%(2*n)))
                if len(terms)==1:return None
                if len(terms)==2:
                    (a,u),(b1,v)=terms
                    eq.append([a.count(j)-b1.count(j) for j in t]+[(v-u+n)%(2*n)])
                if len(terms)>2:higher.append(terms)
    eq.append([0]*len(t)+[2*n])
    return eq,higher

def filter_chart(n,x,b,I,P,R,t):
    ans=equations(n,x,b,I,P,R,t)
    if ans is None:return None
    eq,higher=ans
    multi=len(higher)
    H=fmpz_mat(eq).hnf()
    if any(r[-1]%(2*n) and not any(r[:-1]) for r in H.tolist()):return None
    import math
    D=fmpz_mat([q[:-1] for q in eq]).snf()
    return len(t)-H.rank()+1,multi,math.prod(int(D[i,i]) for i in range(D.rank()))

count=0
survive={a:v for a,v in ok.items() if len(set(a[1]))<4}
for (n,x),bs in ok.items():
 if len(set(x))<4:continue
 for b in bs:
    v,w,I,P,R,S=charts(n,x,b)
    good=[(t,r) for t in S if (r:=filter_chart(n,x,b,I,P,R,t))]
    print(n,*x,'/',*b,len(S),len(good))
    if good:survive.setdefault((n,x),[]).append(b)
    if n not in [7,14,20,28]:continue
    orbit={tuple(sorted(a*j%n for j in x)) for a in range(n) if gcd(a,n)==1}
    for t,r in good:
        assert r[:2]==(4,0)
        assert all(a in [v[i] for i in t] for a in ['0123','0132','0213','0231','0312','0321'])
        eq=[w[i] for i in t if w[i]!=(1,1,1,1)]
        co=next(u for u in product(range(4),repeat=4) if all(sum(i*j for i,j in zip(a,u))>sum(u) for a in eq))
        print(' ',co,len(orbit),r[2],*[v[i] for i in t if w[i]!=(1,1,1,1)])
        count+=len(orbit)*r[2]
print('total',count)

assert count==16 and len(survive)==36
for (n,x),bs in sorted(survive.items()):
    if n not in [7,14,20,28]:print('remaining',n,x,*bs)
PY
```

```text
two graph relations, both transfers, alternating factor
bases 52360 1892 1782
288 Counter({10: 28, 6: 27, 12: 24, 18: 23, 8: 22, 24: 19, 14: 14, 16: 13, 20: 13, 4: 12, 28: 9, 9: 8, 30: 8, 36: 8, 5: 6, 7: 6, 2: 4, 3: 4, 15: 4, 22: 4, 32: 4, 48: 4, 60: 4, 40: 3, 11: 2, 26: 2, 44: 2, 1: 1, 13: 1, 21: 1, 38: 1, 42: 1, 52: 1, 54: 1, 56: 1, 72: 1, 80: 1, 84: 1})
42 Counter({4: 8, 8: 6, 2: 4, 6: 4, 16: 4, 12: 3, 24: 3, 3: 2, 1: 1, 5: 1, 7: 1, 10: 1, 14: 1, 20: 1, 28: 1, 32: 1})
1 (0, 0, 0, 0) [(0, 0, 0)]
2 (0, 0, 0, 1) [(0, 0, 1)]
2 (0, 0, 1, 1) [(0, 0, 1), (0, 1, 1)]
2 (0, 1, 1, 1) [(0, 0, 1)]
2 (1, 1, 1, 1) [(0, 0, 0)]
3 (0, 0, 1, 2) [(0, 1, 1)]
3 (0, 1, 1, 2) [(0, 1, 1)]
4 (0, 0, 1, 2) [(0, 1, 2)]
4 (0, 1, 1, 3) [(0, 1, 2)]
4 (0, 1, 2, 2) [(0, 1, 2)]
4 (0, 1, 2, 3) [(0, 1, 1), (0, 1, 2)]
4 (1, 1, 1, 1) [(2, 2, 2)]
4 (1, 1, 1, 3) [(0, 2, 2)]
4 (1, 1, 2, 3) [(0, 1, 2)]
4 (1, 1, 3, 3) [(0, 0, 2), (0, 2, 2)]
5 (1, 2, 3, 4) [(0, 1, 2)]
6 (0, 1, 3, 5) [(0, 1, 2)]
6 (0, 2, 3, 4) [(0, 1, 2)]
6 (1, 1, 3, 5) [(0, 2, 2)]
6 (1, 3, 3, 5) [(0, 2, 2)]
7 (0, 1, 2, 4) [(1, 2, 3)]
8 (1, 1, 1, 5) [(2, 2, 2)]
8 (1, 1, 3, 5) [(2, 2, 4)]
8 (1, 1, 3, 7) [(0, 2, 4)]
8 (1, 1, 5, 5) [(2, 2, 2)]
8 (1, 1, 5, 7) [(0, 2, 2)]
8 (1, 3, 5, 7) [(0, 2, 2), (0, 2, 4), (2, 2, 4)]
10 (1, 3, 7, 9) [(0, 2, 4)]
12 (1, 1, 5, 9) [(2, 2, 6)]
12 (1, 3, 5, 9) [(2, 4, 6)]
12 (1, 5, 9, 9) [(2, 2, 6)]
14 (1, 7, 9, 11) [(2, 4, 6)]
16 (1, 1, 5, 9) [(2, 6, 6)]
16 (1, 1, 5, 13) [(2, 2, 6)]
16 (1, 1, 9, 13) [(2, 2, 6)]
16 (1, 5, 9, 13) [(2, 2, 6), (2, 6, 6)]
20 (1, 9, 13, 17) [(2, 6, 10)]
24 (1, 5, 9, 17) [(2, 6, 10)]
24 (1, 5, 9, 21) [(2, 6, 10)]
24 (1, 9, 17, 21) [(2, 6, 10)]
28 (1, 9, 21, 25) [(2, 6, 10)]
32 (1, 5, 21, 29) [(2, 6, 10)]
4 0 1 2 3 / 0 1 1 22 0
4 0 1 2 3 / 0 1 2 23 0
5 1 2 3 4 / 0 1 2 32 23
6 0 1 3 5 / 0 1 2 10 1
6 0 2 3 4 / 0 1 2 10 2
7 0 1 2 4 / 1 2 3 1 1
  (0, 1, 1, 1) 2 1 1113 1222 2333
8 1 3 5 7 / 0 2 2 12 1
8 1 3 5 7 / 0 2 4 52 4
8 1 3 5 7 / 2 2 4 1 1
10 1 3 7 9 / 0 2 4 32 15
12 1 3 5 9 / 2 4 6 1 0
14 1 7 9 11 / 2 4 6 1 1
  (1, 0, 1, 1) 2 1 0003 0222 2333
16 1 5 9 13 / 2 2 6 62 2
16 1 5 9 13 / 2 6 6 62 2
20 1 9 13 17 / 2 6 10 5 4
  (3, 2, 2, 0) 2 1 0003 0011 0222 1112
  (2, 3, 0, 2) 2 1 0003 0011 1112 1333
  (2, 0, 2, 3) 2 1 0003 0222 1333 2233
  (0, 2, 3, 2) 2 1 0222 1112 1333 2233
24 1 5 9 17 / 2 6 10 1 0
24 1 5 9 21 / 2 6 10 4 0
24 1 9 17 21 / 2 6 10 6 0
28 1 9 21 25 / 2 6 10 1 1
  (1, 1, 0, 1) 4 1 0003 0111 1333
32 1 5 21 29 / 2 6 10 1 0
total 16
remaining 1 (0, 0, 0, 0) (0, 0, 0)
remaining 2 (0, 0, 0, 1) (0, 0, 1)
remaining 2 (0, 0, 1, 1) (0, 0, 1) (0, 1, 1)
remaining 2 (0, 1, 1, 1) (0, 0, 1)
remaining 2 (1, 1, 1, 1) (0, 0, 0)
remaining 3 (0, 0, 1, 2) (0, 1, 1)
remaining 3 (0, 1, 1, 2) (0, 1, 1)
remaining 4 (0, 0, 1, 2) (0, 1, 2)
remaining 4 (0, 1, 1, 3) (0, 1, 2)
remaining 4 (0, 1, 2, 2) (0, 1, 2)
remaining 4 (1, 1, 1, 1) (2, 2, 2)
remaining 4 (1, 1, 1, 3) (0, 2, 2)
remaining 4 (1, 1, 2, 3) (0, 1, 2)
remaining 4 (1, 1, 3, 3) (0, 0, 2) (0, 2, 2)
remaining 5 (1, 2, 3, 4) (0, 1, 2)
remaining 6 (0, 1, 3, 5) (0, 1, 2)
remaining 6 (0, 2, 3, 4) (0, 1, 2)
remaining 6 (1, 1, 3, 5) (0, 2, 2)
remaining 6 (1, 3, 3, 5) (0, 2, 2)
remaining 8 (1, 1, 1, 5) (2, 2, 2)
remaining 8 (1, 1, 3, 5) (2, 2, 4)
remaining 8 (1, 1, 3, 7) (0, 2, 4)
remaining 8 (1, 1, 5, 5) (2, 2, 2)
remaining 8 (1, 1, 5, 7) (0, 2, 2)
remaining 8 (1, 3, 5, 7) (0, 2, 2) (0, 2, 4) (2, 2, 4)
remaining 10 (1, 3, 7, 9) (0, 2, 4)
remaining 12 (1, 1, 5, 9) (2, 2, 6)
remaining 12 (1, 5, 9, 9) (2, 2, 6)
remaining 16 (1, 1, 5, 9) (2, 6, 6)
remaining 16 (1, 1, 5, 13) (2, 2, 6)
remaining 16 (1, 1, 9, 13) (2, 2, 6)
remaining 16 (1, 5, 9, 13) (2, 2, 6) (2, 6, 6)
```
