# 全方向での中央対合と五中心のファイバー

[退化解、濾過と局所分解](../../sections/middle_socle_recognition.tex)
・[中央方程式](../../sections/middle_relation_test.tex)
・[五中心上の表示](../../sections/five_central_presentation.tex)。

標数零の証明と別に、次の三例で中央方程式を圧縮前の全行から検査する。
順に量子多項式の非中心正規四乗、長さ八まで標準次元になる可換な無限商、
Walshの有理数例の四中心商を取る。いずれも長さ六までの左右ソクル、
第三ホモロジーと中央の関係挿入の余核の検査を通る。
可換例だけ対合の解空間が12次元である。各例とも有限性の判定と元の環のAS性は区別する。

repo直下、既存の計算環境で実行する。四始点の低次数計算と中央方程式は
有理数上で行う。Walshの全9600行には、文字を二進二桁とした排他的論理和の
四ブロックを使う。各行が一ブロックに入ることを実際に検査する。
素数1000003は独立な行と列の選択に用いる。階数下界が最大のブロックは
このまま確定する。余次元一の下界からは有理数上で正規化して解き直し、
全行に代入し、対合の階数も有理数上で確認する。
分母や主元に問題があれば検算は停止する。下の数値判定は三例のみに使う。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product,combinations
from math import comb
from finite_rank_recognition import I, Paths, ONE, reduction, add, sparse, sp, fmpq_mat
from verify_finite_rank_recognition import walsh_sample

def left(D,p,i,n,j):
    w=D.bases[(p+1)%4][n][j]
    return D.image(p,(i,)+w)

def null(cols):
    rows={}
    for j,col in enumerate(cols):
        for a,c in col.items():
            rows.setdefault(a,{})[j]=c
    free,express=reduction(rows.values(),len(cols))
    return [{j:row[i] for j,row in express.items() if i in row} for i in range(len(free))]

def test_low(D):
    dims=[1,4,10,20,31,40,44]
    if not all(D.check(n,dims[n]) for n in range(1,7)): return 'size'
    if not D.top_socle(6): return 'right'
    for p,n in product(I,range(6)):
        if null([{(i,h):c for i in I for h,c in left(D,p,i,n,j).items()}
                 for j in range(dims[n])]): return 'left'
    for p in I:
        # W_3 = kernel of R tensor V -> V tensor D_2
        cols=[]
        for r,i in product(D.edges[p],I):
            col={}
            for k,c in r.items():
                a,b=divmod(k,4)
                add(col,{(a,h):x for h,x in D.image((p+1)%4,(b,i)).items()},c)
            cols.append(col)
        W=null(cols)
        assert len(W)==4
        for n in range(3,9):
            cols=[]
            for w,j in product(W,range(dims[n-3])):
                col={}
                for k,c in w.items():
                    r,i=divmod(k,4)
                    add(col,{(r,h):x for h,x in left(D,(p+2)%4,i,n-3,j).items()},c)
                cols.append(col)
            if len(null(cols))!=(dims[n-4] if n>=4 else 0): return 'H3'
        # Only the quadratic rows, no seventh path basis.
        quadratic=[]
        for j,r in product(range(40),D.edges[(p+5)%4]):
            row={}
            for k,c in r.items():
                a,b=divmod(k,4)
                add(row,{4*h+b:x for h,x in D.steps[p][6][4*j+a].items()},c)
            quadratic.append(row)
        if len(reduction(quadratic,176)[0])!=40: return 'cokernel'
    return 'ok'

def walsh_forms(D,p,rows):
    from flint import nmod_mat
    from functools import reduce
    def grade(v):
        return reduce(int.__xor__,v,0)
    blocks=[[] for _ in I]
    for i,x in enumerate(D.bases[p][6]):
        for j,y in enumerate(D.bases[(p+6)%4][6]):
            blocks[grade(x)^grade(y)].append(44*i+j)
    pending=[[] for _ in I]
    ix={c:g for g in I for c in blocks[g]}
    for row in rows:
        g,={ix[c] for c in row}
        pending[g].append(row)
    solutions=[]
    for cols,eq in zip(blocks,pending):
        pos={c:i for i,c in enumerate(cols)}
        q=1000003
        M=nmod_mat(len(cols),len(eq),q)
        for j,row in enumerate(eq):
            for c,x in row.items():
                M[pos[c],j]=int(x.p)*pow(int(x.q),-1,q)%q
        E,r=M.rref()
        if r==len(cols): continue
        assert r+1==len(cols)
        ind=[next(j for j in range(len(eq)) if E[i,j]) for i in range(r)]
        # Choose a coordinate row completing the square system.
        T=nmod_mat([[M[i,j] for i in range(r+1)] for j in ind],q)
        U,s=T.rref()
        piv={next(j for j in range(r+1) if U[i,j]) for i in range(s)}
        a,=set(range(r+1))-piv
        A=fmpq_mat(r+1,r+1)
        for i,j in enumerate(ind):
            for c,x in eq[j].items(): A[i,pos[c]]=x
        A[r,a]=1
        b=fmpq_mat(r+1,1)
        b[r,0]=1
        v=A.solve(b,algorithm='dixon')
        assert all(sum(x*v[pos[c],0] for c,x in row.items())==0 for row in eq)
        solutions.append(dict(zip(cols,list(v))))
    form,=solutions
    return 1,fmpq_mat(44,44,[form.get(i,0) for i in range(44**2)]).rank()

def forms(D,p,walsh=False):
    right=D.steps[p][6]
    L={(i,j):left(D,(p+6)%4,i,5,j) for i,j in product(I,range(40))}
    def equations():
        for r in D.edges[(p+5)%4]:
            for j,k in product(range(40),repeat=2):
                eq={}
                for ab,c in r.items():
                    a,b=divmod(ab,4)
                    for h,x in right[4*j+a].items():
                        add(eq,{44*h+m:y for m,y in L[b,k].items()},x*c)
                if eq: yield eq
    if walsh: return walsh_forms(D,p,equations())
    free,expr=reduction(equations(),44**2)
    if len(free)!=1: return (len(free),None)
    A=fmpq_mat(44,44)
    for h,row in expr.items(): A[h//44,h%44]=row.get(0,0)
    return (1,A.rank())

def example(q,bad=False):
    edges=[[{4*j+i:ONE,4*i+j:-q*ONE} for i,j in combinations(I,2)] for p in I]
    cuts=[[{(i,)*4:ONE} for i in I] for p in I]
    if bad:
        assert q==1
        for c in cuts: c[3]={(i,3,3,3):ONE for i in range(3)}
    return Paths(edges,cuts)

def sample():
    w=walsh_sample()
    edges=[]
    for _ in I:
        edges.append([sparse(c) for c in w.columnspace()])
        w=sp.Matrix(16,16,[w[64*(i%4)+i//4] for i in range(256)])
    P=Paths(edges)
    assert all(P.check(n,comb(n+3,3)) for n in range(1,6))
    C=P.center()
    return Paths(edges,[[c[p] for c in C[1:]] for p in I])

if __name__=='__main__':
    assert sp.isprime(1000003)
    for i,D in enumerate([example(2),example(1,True),sample()]):
        assert test_low(D)=='ok'
        values=[forms(D,p,i==2) for p in I]
        print(i,values,flush=True)
        assert values==[(12,None) if i==1 else (1,44)]*4
    D=example(1,True)
    for n in range(1,17):
        h=sum(sum(x)==n for x in product(I,repeat=4))
        correction=sum(c for j,c in enumerate([1,2,3,4,2]) if j>12-n)
        assert D.check(n,h+correction)
    print('PASS: middle forms over QQ')
PY
~~~
