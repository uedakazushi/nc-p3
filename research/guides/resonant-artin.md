# 共鳴量子背景の二切断スキーム

[全方程式と商の証明](../../sections/resonant_complete_scheme.tex)を読む前に、
[被約芽の四枝](../../sections/resonant_formal_intersections.tex)と
[二次初項の検査](resonant-schemes.md)を使う。下の一つのコードブロックが
混合加群、余核の全重み、四つの試験環写像を検算する。
係数は有理数と $\mathbb Q[a]/(a^4+1)$、SymPy 1.14.0。親環境で Python の最適化を切る。

- 二次多項式の積の五係数を全て使う。消滅を調べるのは
  片方の次数が3で他方が正の部分であり、二次と二次の積は残る。
  微小変数六個の二重次数を各々2までに制限した試験環では、正の純次数も含めて29単項式が残る。
- 余核の13文字を両切断で調べる。十一次元の二次障害に入らないのは外側二文字の各四乗である。
- 両基点で定数行列の階数と一次式を使う。各々二つの根の比で計算する。
  最後にSchur補の再帰から離れ、元の行列と十本の核を直接掛け、全29係数と定数項を検査する。
  核の余行は単位行列である。
- 語ごとの重み検査は背景への一径数変換で負冪が出ないこと、等号の一次項が
  指定したものになることの確認である。四入力だけで全形式近傍が決まる理由は、
  本文での混合加群と二つの二次元空間の補間にある。

リポジトリのルートで実行する。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from verify_quantum_resonant_cone import (sp, A_ROOT, PIVOT, WORDS, ExactCut, adjoint,
    field_expression,field_scalar,resonant_background,resonant_corrections,background,
    defaultdict,product,linear_block,EXTRA,PAIRS,weight)
from verify_ore_resonant_double_pair import FIELD,cut,DomainMatrix
from itertools import combinations_with_replacement as multi
from functools import lru_cache
from collections import Counter
F=FIELD
a=A_ROOT
@lru_cache(maxsize=None)
def cf(z):
    return field_scalar(sp.sympify(z))
def sparse(rows,n):
    return DomainMatrix({i:{j:cf(x) for j,x in enumerate(v) if x!=0} for i,v in enumerate(rows)},(len(rows),n),F)
def dm(M):return sparse(M.tolist(),M.cols)
def pack(xs):
    return sparse([[v.get(w,0) for v in xs] for w in WORDS],len(xs))
def lin(cuts):
    return sparse([[r.left[u,cut(w,r.side)[0]]*r.right[cut(w,r.side)[1],v] for w in WORDS]
           for r in cuts for u,v in product(range(10),repeat=2)],256)
def base_data():
    base=resonant_background()
    cuts=[ExactCut(base,s) for s in range(2)]
    L=lin(cuts)
    by_weight=defaultdict(list)
    for w in WORDS:by_weight[weight(w)].append(w)
    targets={weight(PAIRS[i]+PAIRS[j]) for i,j in product(EXTRA,repeat=2)}
    counts=Counter()
    for ch in set(by_weight)|targets:
        keys,M=linear_block(cuts,by_weight[ch],ch)
        if len(keys)>M.rank():counts[ch]=len(keys)-M.rank()
    expected=[(-1,0,0,1),(0,0,0,0),(1,0,0,-1)]
    expected+=[(j-1,-1,-1,3-j) for j in range(5)]
    expected+=[(-1,j-1,3-j,-1) for j in range(5)]
    assert counts==Counter(expected)
    # The extra two weights belong to the pure outer fourth powers.
    T=L.transpose()
    I=T.rref()[1]
    assert len(I)==187
    der={w:field_expression(field_scalar(v.diff(a))) for w,v in background(a).items()}
    C=T.extract(range(256),I).applyfunc(lambda x:cf(field_expression(x).subs(a,1/a)))
    return C.hstack(pack([der]))
v=sp.symbols('v0:3')
f=sp.symbols('f0:3')
V=v+f
G=sp.groebner([sum(v[i]*f[j] for i,j in product(range(3),repeat=2) if i+j==t)
                for t in range(5)],*V,order='grevlex')
@lru_cache(None)
def reduce_key(key):
    # Exponents are stored as sorted lists of variable indices.
    r=G.reduce(sp.prod(V[j] for j in key))[1]
    return [(tuple(j for j,c in enumerate(m) for _ in range(c)),cf(c)) for m,c in sp.Poly(r,*V).terms() if c]
def blocks():
    return {(d,k):[m for m in multi(range(6),d+k) if sum(j<3 for j in m)==d and
                     reduce_key(m)==[(m,F.one)]]
            for n in range(1,5) for d in range(3) for k in [n-d] if 0<=k<=2}
B=blocks()
def profile():
    lead=[u.LM(order=G.order).exponents for u in G.polys]
    for d,k in product(range(1,4),repeat=2):
        w=Counter()
        for i in multi(range(3),d):
            for j in multi(range(3,6),k):
                ex=tuple((i+j).count(b) for b in range(6))
                if not any(all(x>=y for x,y in zip(ex,p)) for p in lead):
                    w[ex[0]-ex[2]+ex[3]-ex[5]]+=1
        expected=[] if max(d,k)==3 else ([0] if min(d,k)==2 else [-1,0,1]+[0]*(d==k))
        assert w==Counter(expected)
    b=2*v[0]*f[2]+2*v[2]*f[0]-v[1]*f[1]
    assert G.reduce(b**2)[1]==18*f[2]**2*v[0]**2
    delta=lambda u:u[1]**2-4*u[0]*u[2]
    assert G.reduce(delta(v)*delta(f))[1]==-6*f[2]**2*v[0]**2
def prepare(g,C):
    base=resonant_background()
    p,q,A,H,D,*gs=resonant_corrections()
    for c,b in zip(g,gs):
        for w,t in b.items():base[w]=base.get(w,0)+c*t
    cuts=[ExactCut(base,s) for s in range(2)]
    L=lin(cuts)
    # Use the same 188 columns at both base points.
    J=L.matmul(C)
    I=J.transpose().rref()[1]
    assert len(I)==188 and L.rank()==188
    inverse=C.matmul(J.extract(I,range(188)).to_dense().inv().to_sparse())
    for r in cuts:
        assert dm(r.right).extract(EXTRA,range(10))==DomainMatrix.eye(10,F)
    return base,L,I,inverse,[(dm(r.left),dm(r.right),dm(r.inverse)) for r in cuts]
def verify(g,r,data):
    p,q,A,H,D,*_=resonant_corrections()
    linroot={w:r*p.get(w,0)+q.get(w,0) for w in set(p)|set(q)}
    lo,mid,hi=adjoint(linroot)
    seed=pack([hi,mid,{w:2*c for w,c in lo.items()},A,H,D])
    base,L,I,inverse,cuts=data
    words={():[cf(base.get(w,0)) for w in WORDS]}
    seed_rows=seed.to_list()
    # At each order store L W[:,P], W[P,P] and T for both cuts.
    past={}
    for (d,k),keys in B.items():
        pairs=defaultdict(list)
        for i,j in product(past,repeat=2):
            if len(i)+len(j)!=d+k or sum(t<3 for t in i+j)!=d:continue
            for key,c in reduce_key(tuple(sorted(i+j))):
                pairs[key].append((i,j,c))
        U=seed.extract(range(256),[i[0] for i in keys]) if d+k==1 else DomainMatrix.zeros((256,len(keys)),F)
        def rhs(key,s,part):
            ans=DomainMatrix.zeros((10 if part==0 else 6,10),F)
            for i,j,c in pairs[key]:
                term=past[i][s][part].matmul(past[j][s][2])
                ans=ans.add(term.scalarmul(c))
            return ans
        def vector(key):return [z for s in range(2) for row in rhs(key,s,0).to_list() for z in row]
        W=DomainMatrix.from_list_flat([x for key in keys for x in vector(key)],(len(keys),200),F).transpose().to_sparse()
        S=W.sub(L.matmul(U))
        R=U.add(inverse.matmul(S.extract(I,range(len(keys)))))
        defect=L.matmul(R).sub(W)
        if defect.nnz():
            print('obstruction',g,r,d,k,defect.nnz(),flush=True)
            return False
        for key,col in zip(keys,R.transpose().to_list()):
            words[key]=col
            for j,w in enumerate(WORDS):
                if col[j]:
                    n=w.count(0)+w.count(3)
                    assert n%2==0 and n<=2+2*k
                if len(key)==1 and w.count(0)+w.count(3)==2+2*k:
                    assert col[j]==seed_rows[j][key[0]]
            past[key]=[]
            for s,(l,b,inv) in enumerate(cuts):
                entries=[F.zero]*256
                for w,x in zip(WORDS,col):
                    i,j=cut(w,s)
                    entries[16*i+j]=x
                M=DomainMatrix.from_list_flat(entries,(16,16),F).to_sparse()
                left=M.extract(range(16),PIVOT)
                core=left.extract(PIVOT,range(6))
                src=M.extract(PIVOT,range(16)).matmul(b).sub(rhs(key,s,1))
                past[key].append((l.matmul(left),core,inv.matmul(src)))
    assert len(past)==29
    check_kernels(words,past,cuts)
    print('OK',g,r,len(past),flush=True)
    return True
def check_kernels(words,past,cuts):
    # Multiply the original 16 x 16 matrices by ten independent kernel
    # columns. Accumulate the products before reducing by the five equations.
    for s in (0,1):
        kernels={():cuts[s][1]}
        for key,entries in past.items():
            mat=[[F.zero]*10 for _ in range(16)]
            for i,row in zip(PIVOT,entries[s][2].to_list()):mat[i]=[-c for c in row]
            kernels[key]=DomainMatrix.from_list_flat(sum(mat,[]),(16,10),F).to_sparse()
        raw={}
        for i,col in words.items():
            arr=[F.zero]*256
            for w,c in zip(WORDS,col):
                j,l=cut(w,s)
                arr[j*16+l]=c
            mat=DomainMatrix.from_list_flat(arr,(16,16),F).to_sparse()
            for j,N in kernels.items():
                b=tuple(sorted(i+j))
                if sum(u<3 for u in b)>2 or sum(u>=3 for u in b)>2:continue
                term=mat.matmul(N)
                raw[b]=term if b not in raw else raw[b].add(term)
        normal={}
        for b,term in raw.items():
            if not term.nnz():continue
            assert b
            for m,c in reduce_key(b):
                z=term.scalarmul(c)
                normal[m]=z if m not in normal else normal[m].add(z)
        assert all(not term.nnz() for term in normal.values())
if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions are required")
    profile()
    print({k:len(c) for k,c in B.items()},flush=True)
    C=base_data()
    for g in [(1,1,1),(1,1,2)]:
        data=prepare(g,C)
        for r in [0,1]:assert verify(g,r,data)
PY
```

正常終了時の全出力は次の通りである。

```text
{(0, 1): 3, (1, 0): 3, (0, 2): 6, (1, 1): 4, (2, 0): 6, (1, 2): 3, (2, 1): 3, (2, 2): 1}
OK (1, 1, 1) 0 29
OK (1, 1, 1) 1 29
OK (1, 1, 2) 0 29
OK (1, 1, 2) 1 29
```

商点への引戻しと、引戻し前の二切断スキームの被約化は交換しない。
引戻し前の完備横断芽の冪零指数は3、商の完備局所環では2、
全ファイバーでは4となる。二捩れ点付き楕円四次型の被約構造だけを引き戻した場合も4になる。
