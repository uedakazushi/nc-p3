# 単一の二元障害での七次超過

[主原稿](../../sections/axis_binary_seven.tex)。位置は Q,U,Q,S の順であり、始点2から長さ七の経路を調べる。前半は [線型複体の標本](../../computations/verify_binary_linear_complex.py) を使う。後半の検査は [反転二元窓の検算](binary-seven-overlap.md) の四位置版である。二本の Q の同定のみを使い、U と S を同定しない。下記を /tmp/axis-seven.py に保存し、SymPy と python-flint を用意してリポジトリ直下で `PYTHONPATH=computations python3 -P /tmp/axis-seven.py` を実行する。assert は有効にする。

素数65521で六つの交代積と四本の零化形式の階数を確認し、隣接切断と各一因子の行簡約を行う。出力は左端の追加文字の乗法階数、始点、内部長、三微分の階数、最後にサイクルの第二微分の階数と第三微分にサイクルを加えた階数である。数値の一般点への移行には本文の偶数性と定階数の議論を要する。

```python
from itertools import product
import sympy as sy
from flint import nmod, nmod_mat
import finite_rank_recognition as fr


p=65521
def example(tensor, p):
    T=sy.Matrix(tensor)
    den=sy.ilcm(*(int(x.q) for x in T))
    assert den%p
    T=den*T
    fr.ONE=nmod(1,p)
    def reduce(rows,size):
        rows=list(rows)
        M=nmod_mat(len(rows),size,p)
        for j,r in enumerate(rows):
            for h,x in r.items():M[j,h]=x
        H,d=M.rref()
        piv=[next(k for k in range(size) if H[j,k]) for j in range(d)]
        free=[k for k in range(size) if k not in piv]
        out={k:{j:fr.ONE} for j,k in enumerate(free)}
        for j,k in enumerate(piv):
            out[k]={a:-H[j,h] for a,h in enumerate(free) if H[j,h]}
        return free,out
    fr.reduction=reduce
    edges=[]
    for i in range(4):
        if T.rank()!=6:return None
        data=[int(x)%p for x in T]
        if nmod_mat(4,64,data,p).rank()!=4:return None
        H,d=nmod_mat(16,16,data,p).transpose().rref()
        if d!=6:return None
        edges.append([{b:H[j,b] for b in range(16) if H[j,b]} for j in range(d)])
        T=sy.Matrix(16,16,[T[64*(j%4)+j//4] for j in range(256)])
    def swap(R):
        return {4*(a%4)+a//4:c for a,c in R.items()}
    for i in [0,2]:
        assert nmod_mat([[r.get(i0,0) for i0 in range(16)] for r in
                         edges[i]+list(map(swap,edges[i+1]))],p).rank()==6
    return fr.Paths(edges)
from itertools import combinations
import sympy as sp

lift = sp.Matrix(6,4,[
    sp.Rational(808,243),sp.Rational(22111,729),sp.Rational(5344,729),sp.Rational(10933,729),
    sp.Rational(-4613,243),-1,-9,5,sp.Rational(-1543,81),-10,6,0,
    sp.Rational(-50,27),-4,4,5,sp.Rational(23,9),7,1,9,
    sp.Rational(-5,3),-6,7,-2])
pairs = list(combinations(range(4),2))
plucker = sp.zeros(9,6)
for k,(i,j) in enumerate(pairs):
    for h in range(6):
        plucker[h+i,k] += lift[h,j]
        plucker[h+j,k] -= lift[h,i]
omega = sp.Matrix([1,2,-3,1,2,1])
assert plucker*omega == sp.zeros(9,1) and plucker.rank()==5
assert omega[0]*omega[5]-omega[1]*omega[4]+omega[2]*omega[3] != 0
octavics = sp.Matrix.hstack(*plucker.T.nullspace())
hankels = [sp.Matrix(6,4,lambda i,j:octavics[i+j,h]) for h in range(4)]
maps = [sp.Matrix(6,4,lambda i,j:int(i==j+k)) for k in range(3)] + [lift]
w = sp.Matrix(16,16,lambda u,v:(maps[u%4][:,u//4].T*hankels[v%4][:,v//4])[0])
assert sp.isprime(p)
def red(A):
    return nmod_mat(A.rows,A.cols,[int(x.p)*pow(int(x.q),-1,p)%p for x in A],p)
assert red(octavics).rank()==4 and red(plucker).rank()==5
P=example(w,p)
for i,size in enumerate([4,10,20,35,56,84],1):
    assert P.check(i,size)
def vec(start,word):
    r=[0]*len(P.bases[start][len(word)])
    for i,v in P.image(start,word).items():r[i]=v
    return r
v=P.bases[2][3]
M=nmod_mat([vec(1,(3,)+w) for w in v],p)
k,n=M.transpose().nullspace()
r=k.transpose().tolist()[0]
assert n==1
print('z',M.rank())
def lincomb(terms,dim):
    row=[0]*dim
    for coef,a in terms:
        if coef:
            for j,v0 in a.items():row[j]+=coef*v0
    return row
def first(start,terms):
    terms=list(terms)
    d=len(P.bases[(start+1)%4][len(terms[0][1])-1])
    return sum([lincomb(((x,P.image((start+1)%4,w[1:])) for x,w in terms if w[0]==a),d) for a in range(4)],[])
def rels(start):
    return [[(x,divmod(w,4)) for w,x in R.items()] for R in P.edges[start]]
def d2(start,l):
    return [first(start,((x,w+t) for x,w in R)) for R in rels(start) for t in P.bases[(start+2)%4][l-2]]
def ker(A):
    N,n=A.transpose().nullspace()
    return N.transpose().tolist()[:n]
def d3(start,l):
    W=ker(nmod_mat(d2(start,3),p))
    return [sum([lincomb(((a[4*i+j],P.image((start+2)%4,(j,)+w)) for j in range(4)),len(P.bases[(start+2)%4][l-2])) for i in range(6)],[]) for a in W for w in P.bases[(start+3)%4][l-3]]
for j in range(4):
    for l in range(3,8):
        a=nmod_mat(d2(j,l),p).rank()
        b=nmod_mat(d3(j,l),p).rank()
        c=0
        if l>=4:
            c=nmod_mat([sum([vec((j+3)%4,(t,)+w) for t in range(4)],[])
                        for w in P.bases[j][l-4]],p).rank()
        print(j,l,a,b,c)
        assert c==[0,1,4,10,20][l-3] and b==[4,15,36,70,120][l-3]
        assert a==[20,45,84,140,216-int(j==2)][l-3]
target=first(2,((x,w[::-1]+(3,)) for x,w in zip(r,v)))
h=next(a for a in ker(nmod_mat(d2(2,4)+[target],p)) if a[-1])
cyc=sum([lincomb(((h[10*i+j]*x,P.image(0,w+t)) for j,w in enumerate(P.bases[0][2]) for x,t in zip(r,v)),56) for i in range(6)],[])
assert (nmod_mat([cyc],p)*nmod_mat(d2(2,7),p)).rank()==0
assert nmod_mat(d3(2,7)+[cyc],p).rank()==121
print('cycle',0,121)
```

```text
z 19
0 3 20 4 0
0 4 45 15 1
0 5 84 36 4
0 6 140 70 10
0 7 216 120 20
1 3 20 4 0
1 4 45 15 1
1 5 84 36 4
1 6 140 70 10
1 7 216 120 20
2 3 20 4 0
2 4 45 15 1
2 5 84 36 4
2 6 140 70 10
2 7 215 120 20
3 3 20 4 0
3 4 45 15 1
3 5 84 36 4
3 6 140 70 10
3 7 216 120 20
cycle 0 121
```
