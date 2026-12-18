# 両対称有限辺における最適な七次判定

[主原稿](../../sections/binary_seven_overlap.tex)。三次の経路 r と逆順の経路の間に一文字 u を挟んだ重なりを使う。検査は本文の全パラメーターの証明中で階数の下界に使う。特殊ファイバーの経路次元の大きさだけでは一般点の下界にならない。

SymPy と python-flint を用意し、以下を一つのファイル /tmp/seven.py に保存し、リポジトリ直下から `PYTHONPATH=computations python3 -P /tmp/seven.py` を実行する。実行は独立のプロセスで行い、Python の assert を有効にする。素数65521の素体で行簡約し、各始点で前の語基底に一文字を付けて最後の関係を全挿入する。位置0から U、位置1から Q の交互列であり、U の最後の文字が u である。例の二つのモーメント列は [標本コード](../../computations/verify_finite_rank_recognition.py) の binary_sample(False) を使う。

各微分の像を行で並べる。長さ3の第二微分の左核を三次交叉として用い、第四微分の階数は全四文字を前に付ける四写像の同時階数で計算する。最後に長さ4の第二微分に目標行を加え、最後の係数が非零の左核ベクトルから h を非零倍まで求める。七次のサイクルを追加した第三微分の階数を印字する。本文で三次経路の存在を一般点で先に保証していることが、局所環上での持上げに必要である。

```python
from itertools import product
import sympy as sy
from flint import nmod, nmod_mat
import finite_rank_recognition as fr
from verify_finite_rank_recognition import binary_sample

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
    assert edges[:2]==edges[2:]
    assert nmod_mat([[r.get(i,0) for i in range(16)]
                     for r in edges[0]+list(map(swap,edges[1]))],p).rank()==6
    return fr.Paths(edges)

P=example(binary_sample(False),p)
for i,size in enumerate([4,10,20,35,56,84],1):
    assert P.check(i,size)
def vec(start,word):
    r=[0]*len(P.bases[start][len(word)])
    for i,v in P.image(start,word).items():r[i]=v
    return r
v=P.bases[1][3]
M=nmod_mat([vec(0,(3,)+w) for w in v],p)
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
    d=len(P.bases[1-start][len(terms[0][1])-1])
    return sum([lincomb(((x,P.image(1-start,w[1:])) for x,w in terms if w[0]==a),d) for a in range(4)],[])
def rels(start):
    return [[(x,divmod(w,4)) for w,x in R.items()] for R in P.edges[start]]
def d2(start,l):
    return [first(start,((x,w+t) for x,w in R)) for R in rels(start) for t in P.bases[start][l-2]]
def ker(A):
    N,n=A.transpose().nullspace()
    return N.transpose().tolist()[:n]
def d3(start,l):
    W=ker(nmod_mat(d2(start,3),p))
    return [sum([lincomb(((a[4*i+j],P.image(start,(j,)+w)) for j in range(4)),len(P.bases[start][l-2])) for i in range(6)],[]) for a in W for w in P.bases[1-start][l-3]]
for j in [0,1]:
    for l in range(3,8):
        a=nmod_mat(d2(j,l),p).rank()
        b=nmod_mat(d3(j,l),p).rank()
        c=0
        if l>=4:
            c=nmod_mat([sum([vec(1-j,(t,)+w) for t in range(4)],[])
                        for w in P.bases[j][l-4]],p).rank()
        print(j,l,a,b,c)
        assert c==[0,1,4,10,20][l-3] and b==[4,15,36,70,120][l-3]
        assert a==[20,45,84,140,216-j][l-3]
target=first(1,((x,w[::-1]+(3,)) for x,w in zip(r,v)))
h=next(a for a in ker(nmod_mat(d2(1,4)+[target],p)) if a[-1])
cyc=sum([lincomb(((h[10*i+j]*x,P.image(1,w+t)) for j,w in enumerate(P.bases[1][2]) for x,t in zip(r,v)),56) for i in range(6)],[])
assert (nmod_mat([cyc],p)*nmod_mat(d2(1,7),p)).rank()==0
assert nmod_mat(d3(1,7)+[cyc],p).rank()==121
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
1 7 215 120 20
cycle 0 121
```
