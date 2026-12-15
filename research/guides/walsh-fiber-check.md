# Walsh 表示の通常 graded ファイバー

[全母数と証明](../../sections/walsh_ordinary_fibers.tex)の表を再現する。リポジトリの Python と SymPy で以下を実行する。量子点では [巡回積](../../sections/quantum_indexed.tex)を直接使う。

* 単項変換は各位置の文字0の倍率を1にして、入力文字番号順に出力先と位相を整数へ符号化する。位相指数は法16である。変換係数比の計算では、同時置換または転置と同時置換で等しい平方の根を消去した。交点と B− の係数の選び方は本文を参照する。Smith 分解の右変換を戻して列挙する。自由成分は正規化を一度行ってから、乗法群の全点を本文の作用で割る。
* 交点での群は入力行列空間での作用で記録する。指数は法4であり、16本の行列の直線を区別する。全960個を二つの形式から列挙する。中山の計算では共役行列をガウス有理数体上で復元して、四位置テンソルに戻す。行列単位による平均の選択は線型持上げの倍率にしか影響しない。
* 各有限行の出力は番号、軌道長、中心化群位数、一回の右 twist の全行先、中山特性多項式の順である。eps は連結な対角部分への共役の指数であり、正符号での作用は指数と乗法定数の対である。後者の指数8は定数 −1 を指す。負符号では連結部分だけで一軌道になる。deck の行は根の変更と逆数の作用を示す。
* 全点への適用は台と係数比の証明による。数値標本やパラメーターの有限部分集合を代用していない。表と照合する出力を末尾に置く。

```sh
python3 - <<'PY'
from itertools import product
from sympy import Matrix,ZZ
from sympy.matrices.normalforms import smith_normal_decomp
E=range(4)
A=(0,1,3,2)
def perm(p,i,s,c):return (A[i]^(p&1) if s else i)^c
def phase(w,exc):
    i,j,k,l=w
    flag=((j^i,k^j)==(2,1)) if exc else -((i^k).bit_count()%2)
    return (2*(i>>1)*((i^k)&1)+flag)%4
def find(Z,s,c=0,changes=()):
    W=[(i,i^b,i^b^e,i^e) for i,b,e in product(E,range(3),range(3)) if (b,e) not in Z]
    M=Matrix([[int(w[p]==j) for p,j in product(E,(1,2,3))] for w in W])
    diff=[]
    for w in W:
        u=[perm(p,i,s,c) for p,i in enumerate(w)]
        v=tuple(u[-s:]+u[:-s])
        assert v in W
        diff.append(8*int((w[0]^w[1],w[1]^w[2]) in changes)+4*(phase(v,len(Z)==3)-phase(w,len(Z)==3)))
    D,B,C=smith_normal_decomp(M-Matrix.ones(M.rows,1)*M[0,:],domain=ZZ)
    assert changes or diff[0]%16==0
    a=B*Matrix([i-diff[0] for i in diff])
    assert all(x%16==0 for x in a[12:])
    for pre in product(*[[j for j in range(16) if (D[i,i]*j-a[i])%16==0] for i in range(12)]):
        x=list(map(int,C*Matrix(pre)%16))
        assert all((v-diff[i]+diff[0])%16==0 for i,v in enumerate(M*Matrix(x)))
        yield tuple((p+s)%4*4+perm(p,i,s,c)+16*(x[3*p+i-1] if i else 0) for p,i in product(E,E))
def compose(g,h):
    r=[g[j%16]+16*(j//16) for j in h]
    return tuple((j-16*(r[i//4*4]//16))%256 for i,j in enumerate(r))
def inv(g):
    r=[0]*16
    for i,j in enumerate(g):r[j%16]=i-16*(j//16)
    return compose(tuple(range(16)),r)
def order(g):
    r=g
    for n in range(1,65):
        if r==tuple(range(16)):return n
        r=compose(r,g)
    assert False

from sympy import I,zeros,symbols,factor,expand
X=symbols('X')
tables={}
def study(name,H,s,comp,inv,nu):
    T={comp(h,s) for h in H}
    assert len(T)==len(H)
    reps=[]; index={}
    while T:
        a=min(T)
        O={comp(comp(h,a),inv(h)) for h in H}
        assert O<=T
        T-=O
        reps.append((a,len(O)))
        for v in O:index[v]=len(reps)
    tables[name]=(reps,index)
    print(name)
    for j,(a,n) in enumerate(reps,1):
        C=[h for h in H if comp(h,a)==comp(a,h)]
        assert len(C)*n==len(H)
        targets=sorted({index[comp(h,a)] for h in C})
        K=nu(a).applyfunc(expand)
        print(j,n,len(C),targets,factor(K.charpoly(X).as_expr(),extension=I))
def mon_nu(a):
    N=zeros(4)
    for i in E:
        j=i; p=8
        for _ in E:
            q=a[j]
            j=q%16
            p+=q//16
        assert j<4 and p%4==0
        N[j,i]=I**(p//4)
    return N
for Z in [{(1,2),(2,0)},{(0,1)}]:
    s=min(find(Z,1))
    H={h for c in E for h in find(Z,0,c)}
    assert len(H)==(32 if len(Z)==2 else 16)
    study('L' if len(Z)==2 else 'M',H,s,compose,inv,mon_nu)
shift=(4,5,71,70,9,8,10,11,12,13,207,206,1,0,2,3)
assert shift in find({(1,2),(2,0),(0,1)},1)
assert order(shift)==4
S=[zeros(4) for _ in E]
for p,i in product(E,E):
    v=shift[4*p+i]
    assert (v//16)%4==0
    S[p][v%4,i]=I**(v//64)
from itertools import permutations
E=range(4)
V=range(16)
F=[[0,0,0,0],[0,0,1,3],[0,1,0,3],[0,3,3,2]]
L=[0,2,3,1]
A=[0,1,3,2]
def f(x,i):return (F[x%4][i]+2*((x>>2)&i).bit_count())%4
def g(x,i):
    h=x%4
    return ([0,2,2,3][h]+2*(i>>1)*(h&1)+f(x,i^L[h]))%4
def pauli(h,row):
    return next(x+16*row[0] for x in V if x%4==h and all((f(x,i)+row[0]-row[i])%4==0 for i in E))
def delta(x):
    h=x%4
    r=[0]*4
    for i in E:
        r[A[i]^3]=(g(x,i^h)-(i>>1)+((i^h)>>1))%4
    return pauli(A[h],r)
D=tuple(map(delta,V))

def mul(q,x,y):return (q(x,0)+q(y,x%4)-q(x^y,0))%4
M={(x,y):mul(f,x,y) for x,y in product(V,repeat=2)}
def pair(x,y):return ((M[x,y]-M[y,x])%4,(mul(g,x,y)-M[x,y])%4)
B=[1,2,4,8]
H=set()
for b in permutations(range(1,16),4):
    if not all(pair(i,j)==pair(k,l) for i,k in zip(B,b) for j,l in zip(B,b)):continue
    for a in product(*[[z for z in E if (2*z+M[k,k]-M[i,i])%4==0] for i,k in zip(B,b)]):
        p=[0]
        for i,k,u in zip(B,b,a):
            p+=[(k^(v%16))+16*((u+v//16+M[v%16,k]-M[j,i])%4) for j,v in enumerate(p)]
        assert len(set(t%16 for t in p))==16
        H.add(tuple(p))
assert len(H)==960
def comp(g,h):return tuple((g[x%16]+16*(x//16))%64 for x in h)
def inverse_action(g):
    r=[0]*16
    for i,j in enumerate(g):r[j%16]=(i-16*(j//16))%64
    return tuple(r)
def power(g,n):
    a=tuple(V)
    for k in range(n):a=comp(g,a)
    return a
assert power(D,4)==tuple(V)
assert all(comp(comp(D,h),inverse_action(D)) in H for h in H)

def basis(q,x):
    W=zeros(4)
    for i in E:W[i,i^(x%4)]=I**q(x,i)
    return W
J=zeros(4)
for i in E:J[i^3,i]=1
Y=J*S[0].inv().T
for x in V:
    v=D[x]
    assert Y*basis(g,x).T*Y.inv()==I**(v//16)*basis(f,v%16)
def lift(q,h):
    for a,b in product(E,repeat=2):
        R=zeros(4)
        R[a,b]=1
        U=zeros(4)
        for x,v in enumerate(h):
            U+=I**(v//16)*basis(q,v%16)*R*basis(q,x).inv()
        if U!=zeros(4):break
    assert U.det()!=0
    for x,v in enumerate(h):
        assert U*basis(q,x)==I**(v//16)*basis(q,v%16)*U
    return U
def special_nu(a):
    h=comp(a,inverse_action(D))
    P=lift(f,h)
    Q=lift(g,h)
    W=[Q,J*P.inv().T*J,Q.inv().T,J*P*J]
    # Independent check of the two pairs of lifts on all entries.
    Wstar=zeros(16)
    for i,b,e in product(E,range(3),range(3)):
        j,k,l=i^b,i^b^e,i^e
        Wstar[4*i+k,4*j+l]=(-1)**((i>>1)*((b^e)&1))*Matrix([[1,0,1],[1,1,0],[0,I,1]])[b,e]
    from sympy import kronecker_product as kron
    assert (kron(W[0],W[2])*Wstar*kron(W[1],W[3]).T-Wstar).applyfunc(expand)==zeros(16)
    return -W[0]*S[3]*W[3]*S[2]*W[2]*S[1]*W[1]*S[0]
study('intersection',H,D,comp,inverse_action,special_nu)

for name,Z,flips in [
 ('L',{(1,2),(2,0)},[[(0,0),(1,1),(1,0)],[(0,1)]]),
 ('M',{(0,1)},[[(0,0),(1,1),(2,1),(0,2)],[(1,2),(2,0)],[(2,2)]])]:
    reps,index=tables[name]
    for change in flips:
        b=next(find(Z,0,changes=change))
        print(name,change,[index[compose(compose(b,a),inv(b))] for a,n in reps])
    dest=[]
    for a,n in reps:
        h=compose(a,inv(shift))
        Q=zeros(4)
        for j in E:
            v=h[4+j]
            assert (v//16)%4==0 and v%16 in range(4,8)
            Q[v%4,j]=I**(v//64)
        U=J*Q.inv().T*J
        P={tuple(I**z*basis(f,x)):x+16*z for z,x in product(E,V)}
        b=tuple(P[tuple(U*basis(f,x)*U.inv())] for x in V)
        assert b in H
        dest.append(tables['intersection'][1][comp(b,D)])
    print(name,'specializations',dest)

def solve(mode,s,f,c):
    Z={(0,1),(2,2)} if mode=='14' else {(0,1),(1,0)}
    if mode=='8-':Z.add((2,2))
    W=[(i,i^b,i^b^e,i^e) for i,b,e in product(E,range(3),range(3)) if (b,e) not in Z]
    M=Matrix([[int(w[p]==j) for p,j in product(E,(1,2,3))] for w in W])
    def tr(p,i):return (A[i]^(p&1) if f else i)^c
    def ph(w):
        i,j,k,l=w
        b,e=i^j,j^k
        flag=0 if mode!='8-' or 0 not in [b,e] else 1
        return (phase(w,False)+flag)%4
    diff=[]
    for w in W:
        u=[tr(p,i) for p,i in enumerate(w)]
        v=tuple(u[-s:]+u[:-s])
        assert v in W
        diff.append(4*(ph(v)-ph(w)))
    D,B,C=smith_normal_decomp(M-Matrix.ones(M.rows,1)*M[0,:],domain=ZZ)
    a=B*Matrix([i-diff[0] for i in diff])
    r=D.rank()
    assert all(x%16==0 for x in a[r:])
    if r<12:
        assert r==11 and C[:,11].T.tolist()[0] in [[v*(-1)**p*(i>>1) for p,i in product(E,(1,2,3))] for v in (1,-1)]
    if not (s or f or c):print(mode,D.diagonal())
    for pre in product(*[[j for j in range(16) if (D[i,i]*j-a[i])%16==0] if i<r else [0] for i in range(12)]):
        x=list(map(int,C*Matrix(pre)%16))
        yield tuple((p+s)%4*4+tr(p,i)+16*(x[3*p+i-1] if i else 0) for p,i in product(E,E))
def tor(a):return tuple(p*4+i+16*((a*(-1)**p*(i>>1))%16) for p,i in product(E,E))
def normalize(g):
    k=(g[2]//16-g[0]//16)%16
    return compose(g,tor(-k))
for mode in ('14','8-','8+','8'):
    def allshift(s):
        for f in ([0,1] if mode in ['8-','8+'] else [s] if mode=='14' else [0]):
            for c in E:yield from solve(mode,s,f,c)
    H=set(allshift(0));T=set(allshift(1))
    print(len(H),len(T))
    if mode in ['8+','8']:
        study(mode,H,min(T),compose,inv,mon_nu)
        continue
    H={normalize(g) for g in H}
    T={normalize(g) for g in T}
    while T:
        a=min(T)
        O=set()
        actions=set()
        op=lambda b:compose(compose(b,tor(1)),inv(b))
        eps=lambda b:1 if op(b)==tor(1) else -1 if op(b)==tor(-1) else 0
        for h in H:
            b=compose(compose(h,a),inv(h))
            O.add(normalize(b))
            if normalize(b)==a:actions.add((eps(h),b[2]//16))
        assert O<=T and eps(a) and all(x[0] for x in actions)
        T-=O
        print('eps,orbit,actions',eps(a),len(O),sorted(actions))

for name in ('8','M'):
    reps=tables[name][0]
    print(name,'to 8+',[tables['8+'][1][a] for a,n in reps])
reps,index=tables['8']
swap=next(solve('8+',0,1,0))
for b in [next(find({(0,1),(1,0)},0,changes=c)) for c in
          [[(0,0),(0,2),(2,0)],[(2,2)]]]+[swap]:
    print("8 deck",[index[compose(compose(b,a),inv(b))] for a,n in reps])
PY
```

## 照合用出力

```text
L
1 4 8 [1, 2, 3] (X + 1)**4
2 4 8 [1, 2, 4] (X + 1)**4
3 4 8 [1, 3, 4] (X + 1)**4
4 4 8 [2, 3, 4] (X + 1)**4
5 8 4 [5] (X + 1)**4
6 8 4 [6] (X + 1)**4
M
1 8 2 [1] (X - 1)**2*(X + 1)**2
2 8 2 [2] (X + 1)**4
intersection
1 120 8 [1, 3] (X + 1)**4
2 240 4 [2] (X + 1)**4
3 40 24 [1, 3, 4] (X + 1)**4
4 320 3 [3, 4] (X + 1)**2*(X**2 - X + 1)
5 240 4 [5] (X - 1)**2*(X + 1)**2
L [(0, 0), (1, 1), (1, 0)] [2, 1, 4, 3, 6, 5]
L [(0, 1)] [2, 1, 4, 3, 6, 5]
L specializations [3, 3, 1, 1, 2, 2]
M [(0, 0), (1, 1), (2, 1), (0, 2)] [1, 2]
M [(1, 2), (2, 0)] [1, 2]
M [(2, 2)] [1, 2]
M specializations [5, 1]
14 Matrix([[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 0]])
8 8
eps,orbit,actions -1 4 [(1, 0), (1, 8)]
eps,orbit,actions 1 4 [(1, 0), (1, 8)]
8- Matrix([[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 0]])
32 32
eps,orbit,actions -1 8 [(1, 0), (1, 8)]
eps,orbit,actions -1 4 [(-1, 0), (1, 0)]
eps,orbit,actions -1 4 [(-1, 0), (-1, 8), (1, 0), (1, 8)]
eps,orbit,actions 1 4 [(1, 0), (1, 8)]
eps,orbit,actions 1 4 [(1, 0), (1, 8)]
eps,orbit,actions 1 4 [(-1, 0), (1, 0)]
eps,orbit,actions 1 4 [(-1, 0), (-1, 8), (1, 0), (1, 8)]
8+ Matrix([[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2]])
64 64
8+
1 4 16 [1, 4, 5, 6, 8] (X + 1)**4
2 8 8 [2, 5, 6] (X + 1)**4
3 16 4 [3] (X - 1)**2*(X + 1)**2
4 4 16 [1, 4, 5, 6, 8] (X + 1)**4
5 4 16 [1, 2, 4, 5, 6] (X + 1)**4
6 4 16 [1, 2, 4, 5, 6] (X + 1)**4
7 16 4 [7] (X + 1)**4
8 8 8 [1, 4, 8] (X + 1)**4
8 Matrix([[1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2]])
32 32
8
1 2 16 [1, 3, 5, 6, 8, 9, 11] (X + 1)**4
2 4 8 [2, 8, 9] (X + 1)**4
3 2 16 [1, 3, 5, 6, 8, 9, 11] (X + 1)**4
4 4 8 [4, 7, 10] (X + 1)**4
5 2 16 [1, 3, 5, 6, 7, 10, 12] (X + 1)**4
6 2 16 [1, 3, 5, 6, 7, 10, 12] (X + 1)**4
7 2 16 [4, 5, 6, 7, 8, 9, 10] (X + 1)**4
8 2 16 [1, 2, 3, 7, 8, 9, 10] (X + 1)**4
9 2 16 [1, 2, 3, 7, 8, 9, 10] (X + 1)**4
10 2 16 [4, 5, 6, 7, 8, 9, 10] (X + 1)**4
11 4 8 [1, 3, 11] (X + 1)**4
12 4 8 [5, 6, 12] (X + 1)**4
8 to 8+ [1, 2, 4, 2, 4, 1, 5, 6, 5, 6, 8, 8]
M to 8+ [3, 7]
8 deck [3, 2, 1, 4, 5, 6, 7, 8, 9, 10, 11, 12]
8 deck [3, 2, 1, 4, 6, 5, 7, 8, 9, 10, 11, 12]
8 deck [6, 4, 5, 2, 3, 1, 9, 10, 7, 8, 12, 11]
```
