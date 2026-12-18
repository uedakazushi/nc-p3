# 有限対称軸の七次と十三次の判定

[主原稿](../../sections/axis_quartic_thirteen.tex)。[二鉛筆の標本](../../computations/verify_axis_quartic_pencil.py) に対し、位置を U,Q,U,T として [七次の検査](axis-binary-seven.md) と同じ四位置の微分を構成する。下記を /tmp/quartic.py に保存し、SymPy と python-flint を用意してリポジトリ直下で `PYTHONPATH=computations python3 -P /tmp/quartic.py` を実行する。assert は有効にする。

出力は始点、内部長、第二から第四微分の階数である。最後は長さ四の列を始点2で計算する。J は終端の三次式の添字を一つずらした二通りの制限の和、K は位置3からの三文字の交叉である。D は始点2の一文字を K の前に置き、二文字の経路空間に写した行列である。最後に標本を局所環へ移す基底の独立性も検査する。

十次では経路次元が剰余体で288となる。標数零での下界の証明は別に必要である。次の入力には J が七次元、K が六次元となる同じ末端の列を使う。長さ六で二次式終端を許す空間は対角式による延長で二十四次元以上となる一方、三、七、六、二を係数とする線型複体の交代和は二十三となる。この差から十次のサイクルが構成できるかは未確認。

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
from verify_axis_quartic_pencil import quartic_sample
assert sy.isprime(p)
P=example(quartic_sample()[0],p)
for i in range(1,10):
    assert P.check(i,int(sy.binomial(i+3,3)))
def vec(start,word):
    r=[0]*len(P.bases[start][len(word)])
    for i,v in P.image(start,word).items():r[i]=v
    return r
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
    for l in range(3,11):
        a=nmod_mat(d2(j,l),p).rank()
        b=nmod_mat(d3(j,l),p).rank()
        c=0
        if l>=4:
            c=nmod_mat([sum([vec((j+3)%4,(t,)+w) for t in range(4)],[])
                        for w in P.bases[j][l-4]],p).rank()
        print(j,l,a,b,c)
        assert c==sy.binomial(l-1,3)
        assert b+c==4*sy.binomial(l,3)
        assert a+b==6*sy.binomial(l+1,3)-2*(l==10)
def span(rows):
    M,n=nmod_mat(rows,p).rref()
    return M.tolist()[:n]
J=span([[r.get(4*i+j+h,0) for i in range(4) for j in range(3)]
        for r in P.edges[0] for h in [0,1]])
assert len(J)==7
X=nmod_mat([sum([lincomb(((r[3*b+c],P.image(3,(a,b))) for b in range(4)),10)
                 for c in range(3)],[]) for a in range(4) for r in J],p)
K=ker(X)
assert len(K)==6
D=nmod_mat([sum([lincomb(((k[7*b+c],P.image(2,(a,b))) for b in range(4)),10)
                 for c in range(7)],[]) for a in range(4) for k in K],p)
print('end',len(J),len(K),D.rank())
assert D.rank()==22
from verify_axis_quartic_pencil import mul
_,D,W=quartic_sample()
def rankmod(cols):
    A=sy.Matrix.hstack(*cols)
    return nmod_mat(A.rows,A.cols,[int(x.p)*pow(int(x.q),-1,p)%p for x in A],p).rank()
assert rankmod(D)==4 and rankmod([mul(d,w) for d in D for w in W])==8
Z=sy.Matrix.hstack(*(mul(d,w) for w in W for d in D)).T.nullspace()
assert rankmod(Z)==4
```

```text
0 3 20 4 0
0 4 45 15 1
0 5 84 36 4
0 6 140 70 10
0 7 216 120 20
0 8 315 189 35
0 9 440 280 56
0 10 592 396 84
1 3 20 4 0
1 4 45 15 1
1 5 84 36 4
1 6 140 70 10
1 7 216 120 20
1 8 315 189 35
1 9 440 280 56
1 10 592 396 84
2 3 20 4 0
2 4 45 15 1
2 5 84 36 4
2 6 140 70 10
2 7 216 120 20
2 8 315 189 35
2 9 440 280 56
2 10 592 396 84
3 3 20 4 0
3 4 45 15 1
3 5 84 36 4
3 6 140 70 10
3 7 216 120 20
3 8 315 189 35
3 9 440 280 56
3 10 592 396 84
end 7 6 22
```
