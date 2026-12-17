# 四辺階数1と異なる二根の全域上界

[主原稿](../../sections/finite_four_edges_distinct.tex)。[重根](finite-four-edges-unipotent.md)と[一組解](finite-four-edges-pure.md)の他を覆う。二印の順序反転により四つの交換子を調べる。三つ以上が非零のとき核内の二つの二次元空間で補完の次元が下がる。一般入力では次の四変数の検査を使う。

リポジトリ直下で Python 3、SymPy、python-flint を使い、一時ファイルの下記コードを `PYTHONPATH=computations python3 -P ファイル名` で実行する。[三段目の列](../../computations/verify_two_mark_one_line.py)と[行列の組立](../../computations/verify_two_mark_unipotent.py)を利用する。出力の d は行列式比であり、核次元は 32−24=8。順に定数二列、全極化、定数を加えた極化、各組の列の階数も示す。核基底は自由列順で、係数で使う17の剰余は整数を選ぶためだけである。四変数で極化を並べた際、対角だけ2で割ると通常の単項式係数になる。各変数を掛けた20行64列が有理数上で全射となることを検査する。標本のAS性を必要とせず、核次元一定も使わない。

```python
from sympy import *
import verify_two_mark_unipotent as w
def pair(a,h,t,n,d):
    b=(d-1)*(a-d*h)+t*(h+1)
    A=Matrix([[a,1],[b,h]])
    P=Matrix([[(a*n+a+d**2-d*h*n-n*t-t)/d,n],[((d-1)*(a*(n+1)-d*h*n)+t*(n+1))/d,1]])
    B=(A.inv()*P).applyfunc(factor)
    F=Matrix([[1,1],[0,d]])
    Y=Matrix([[d,0],[t,1]])
    assert all(cancel(zz)==0 for zz in F*P-Y*B*A)
    return A,B,F*P
def q(n):
    blocks=[n[4*i:4*i+4,:].reshape(2,2) for i in range(8)]
    X,Y,Z,T=[blocks[2*i:2*i+2] for i in range(4)]
    return Matrix([(X[x]*Z[w]-Z[w]*X[x])[y,t]+(Y[y]*T[t]-T[t]*Y[y])[x,w] for x,y,w,t in product(range(2),repeat=4)])

from itertools import product
def check(a,h,t,n,c,f,x,y,d):
    A,B,S=pair(a,h,t,n,d)
    C,D,R=pair(c,f,x,y,d)
    u=Matrix([[0,-1],[0,1-d]])
    v=u/(1-d)
    r=Matrix([1-d,-x])*Matrix([[1-d,-t]])
    s=diag(1/(1-d),0)
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    H=(B.inv()*r.T).applyfunc(cancel);l=(B*A).T*s*D;k=-D.inv()*r;ff=-C.T*l.T*A.inv()

    M=w.odd_matrix(A,B,C,D,R,S,g,H,i,j,k,l,ff,m)
    V=Matrix([[H[y,x]*ff[w,t]-i[y,w]*g[x,t],k[x,y]*l[t,w]-j[y,w]*m[x,t]] for x,y,w,t in product(range(2),repeat=4)])

    N=M.nullspace()
    Q=Matrix.hstack(*[q(n+m)-q(n)-q(m) for i,n in enumerate(N) for m in N[i:]])
    assert all(T.det() for T in [A,B,C,D,R,S,A*B-B*A,C*D-D*C])
    print('d',d,'rank',M.rank(),V.rank(),Q.rank(),Q.row_join(V).rank(),[M[:,j:j+8].rank() for j in range(0,32,8)],flush=True)
    return M,V,Q
M,V,Q=check(*map(Integer,[4,2,1,2,3,4,5,4,5]))

N=M.nullspace()
def rk(R):
    return R.to_DM().rank()
def lift(M,degree,r):
    from itertools import combinations_with_replacement as cc
    mon=lambda n:list(cc(range(r),n))
    rows=mon(degree+2)
    A=zeros(len(rows),M.rows*len(mon(degree)))
    for j,c in enumerate(mon(degree)):
        for k,d in enumerate(mon(2)):
            i=rows.index(tuple(sorted(c+d)))
            A[i,M.rows*j:M.rows*(j+1)]=M[:,k].T
    return A
for trial in [1]:
    T=[sum((((i+3)**(j+trial)%17-8)*n for i,n in enumerate(N)),0*N[0]) for j in range(4)]
    R=Matrix.hstack(*[(q(n+m)-q(n)-q(m))/(2 if i==j else 1) for i,n in enumerate(T) for j,m in enumerate(T) if j>=i])
    print('rank4',rk(R),flush=True)
    for l in [1]:
        Z=lift(R,l,4)
        print('cut',Z.shape,rk(Z),flush=True)
        assert rk(Z)==Z.rows==20
```

```text
d 5 rank 24 2 7 7 [8, 8, 8, 8]
rank4 7
cut (20, 64) 20
```
