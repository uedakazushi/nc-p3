# 二関係の消去と比例例外の排除

[証明](../../sections/minus_proportional_exclusion.tex) の有限計算を再現する。
係数は有理数、実行は Python 3 と SymPy 1.14 で以下の一ファイルを使う。
三文字を u,v,w の順に置き、辞書式最小の回転語を各一列とする。
二つの関係をそれぞれ先頭に挿入し、後続の九語と合わせて18行24列を作る。
example は有理数体で核の標準基底を取り、最初から順に 1,4,…,49 を掛けて足す。
切断の階数七は階数六条件が真閉であることに使う。

elim では非零定数と指定した単元の積だけをピボットに使う。
残りが m 列のとき、核次元が f より大きいなら m−f 次の全小行列式が消える。
minor はその必要条件のもとで表示した例外多項式が全て消えるかを確認する。
分子と単元条件を表す一式からなるイデアルに、それぞれの多項式が
含まれると確認した時点で打ち切る。例外なしの場合は 1 の所属を確認する。
従って全小行列式の一部だけで終了してよく、例外上で核の正確な次元を仮定しない。
各判定は有理数体での多項式恒等式で、指定単元以外の特殊化を妨げない。
二直線の q=0 の計算では c を、最初の鉛筆の p=0 では b を単元としている。

出力 all は全域上界、exception はそれを超えるための必要条件である。
最後の Jordan の行は残った列数だけで足りる。下位の二表示での一般性確認も含める。
これは三変数の制限に関する必要条件であり、個別に AS 性を主張する計算ではない。

```python
from itertools import product,combinations
from sympy import Matrix,zeros,eye,Mul,symbols,factor,cancel,groebner,QQ
a,b,c,d,e=symbols('a b c d e')
u,v,w=eye(3).columnspace()
def t(x,y):return x*y.T
words=list(product(range(3),repeat=4))
def rep(z):return min(z[i:]+z[:i] for i in range(4))
cols=sorted(set(map(rep,words)))
assert len(cols)==24
def mat(K):
    A=zeros(18,24)
    for i,U in enumerate(K):
        for r,s,j,k in words:
            A[9*i+3*j+k,cols.index(rep((r,s,j,k)))]+=U[r,s]
    return A
def example(K):
    A=mat(K)
    R=Matrix.hstack(*A.nullspace())
    assert R.cols==7
    q=R*Matrix([i*i for i in range(1,8)])
    W=Matrix(9,9,lambda i,j:q[cols.index(rep((i//3,i%3,j//3,j%3)))])
    assert W.rank()==7
    print("open",A.rank(),W.rank())
def elim(K,units=()):
    A=mat(K)
    while A.rows*A.cols:
        ij=next(((i,j) for (i,j),z in A.todok().items()
                 if all(x.is_number or x in units for x in Mul.make_args(factor(z)))),None)
        if not ij:break
        i,j=ij
        A=(A-A[:,j]*A[i,:]/A[i,j]).applyfunc(cancel)
        A.row_del(i);A.col_del(j)
    return A[[i for i in range(A.rows) if A[i,:]!=zeros(1,A.cols)],:]
def minor(M,unit,f,tests=()):
    n=M.cols-f
    assert n>0
    pols=[e*unit-1]
    def check(pols):
        return groebner(pols,e,d,c,b,a,order='grevlex',domain=QQ)
    def done(g):
        return all(g.reduce(z)[1]==0 for z in (tests or (a*0+1,)))
    for J in combinations(range(M.cols),n):
        for I in combinations(range(M.rows),n):
            num=factor(M[list(I),list(J)].det(method='domain-ge')).as_numer_denom()[0]
            if num==0:continue
            g=check(pols+[num])
            if done(g):
                print(M.shape,n,f,'exception' if tests else 'all',tests)
                return
            pols=g.exprs
    raise AssertionError((M.shape,n,pols))
def pen(i,j):
    return [t(u,i)+t(v,j),t(v,i)+t(w,j)]
example(pen(u+2*w,3*u+7*w))
for h in (w,v):
    for p,q in [(1,a),(0,1)]:
        M=elim(pen(p*u+q*h,b*u+c*h),() if p else (b,))
        minor(M,p*c-b*q,7 if h==w else 8,
              (c**2,(b+1)**2) if h==v and not p else ())
def off(i,j):
    return [t(u,u)+t(i,v),t(u,w)+t(j,v)]
example(off(w,v+2*w+3*u))
M=elim(off(w,a*v+b*w+c*u))
minor(M,a,7,(b,c))
assert M.cols==8
M=elim(off(v+a*u,b*v+c*w+d*u),(c,))
minor(M,c,8,(a**2,(c*c+1)**2))
minor(M,c,9,(a,c*c+1,b-c*d))
minor(M,c,10)
def normal(i,j):
    return [t(u,v)-t(i,u),t(u,w)-t(j,u)]
M=elim(normal(v-u,a*w),(a,))
minor(M,a,9,((a-1)**3,))
M=elim(normal(v-u,w-v))
assert M.cols<=8
print("Jordan",M.shape)
for K in (pen(u+2*v,3*u+7*v),off(v+2*u,v+2*w+3*u)):
    assert mat(K).rank()==17
print("rank 17 on both secondary charts")

```

```text
open 17 7
(5, 11) 4 7 all ()
(4, 10) 3 7 all ()
(5, 11) 3 8 all ()
(4, 10) 2 8 exception (c**2, (b + 1)**2)
open 17 7
(1, 8) 1 7 exception (b, c)
(5, 11) 3 8 exception (a**2, (c**2 + 1)**2)
(5, 11) 2 9 exception (a, c**2 + 1, b - c*d)
(5, 11) 1 10 all ()
(4, 10) 1 9 exception ((a - 1)**3,)
Jordan (0, 8)
rank 17 on both secondary charts
```
