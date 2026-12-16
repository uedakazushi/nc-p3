# 三変数制限の両端二の場合

[原稿](../../sections/ternary_dimension_cut.tex) の補題
`lem:ternary-binary-incidence` の四表示を順に扱う。
次の Python ブロックを単独のファイルにして Python 3 と SymPy 1.14 で実行する。
基底 u,v,w は上二行で x,y,z、下二行で x,y,s に対応し、コードの c は表の d である。
左回転した係数への倍率 C は本文の巡回倍率の逆数であり、原始四乗根の他方は
複素共役と全パラメーターの共役で尽くす。係数体は有理数体に i を添加した体である。

各回転軌道の最短周期が許すときだけ一列を立て、三つの関係と末尾二添字で27行を作る。
elim は非零定数と明記した単元だけを因子に持つピボットで Schur 補を取り、
残る列数で核次元を押さえる。第3行の対称形式では共通零点を持たない
二係数が残るので上界を一つ減らす。出力は行番号、倍率、全域上界、一般上界の順。
一般上界は一つの特殊化で非零な小行列式を保証し、残りの真閉集合では全域上界を使う。
第0行の追記は零にした変数と残る列数で、a,b の片方だけを零にしたときは
他方を単元とし、両方零の場合には c の非零と零を分ける。
この検算は制限の線型条件だけを扱う。

```python
from itertools import product
from sympy import Matrix,eye,expand,zeros,symbols,factor,cancel,Mul,I
a,b,c,d,e,x,y,z=symbols('a b c d e x y z')
u,v,w=eye(3).columnspace()
def ten(x,y):return x*y.T
def triples(U,V,p,q,r,s):
    l,m=U;g,h=V
    M=ten(p,g)+ten(q,h)
    assert expand(M-ten(l,p)-ten(m,r))==zeros(3)
    return [M,ten(l,q)+ten(m,s),ten(r,g)+ten(s,h)]
def cases():
    # p=u0=v0, q=u1, r=v1
    yield triples((u,v),(u,w),u,v,w,a*v+b*w+c*u)
    yield triples((v,u),(w,u),u,v,w,a*v+b*w+c*u)
    # U=W. p=u0=v0, u1=v, v1=a*u+b*v, q=v, r=v1
    yield triples((u,v),(u,a*u+b*v),u,v,a*u+b*v,w)
    # U=W. p=u1=v1, q=u0, r=v0.
    yield triples((v,u),(a*u+b*v,u),u,v,a*u+b*v,w)
def coeff(L,C):
    D={};N=0
    for t in product(range(3),repeat=4):
        if t!=min(t[j:]+t[:j] for j in range(4)):continue
        m=next(j for j in range(1,5) if t[j:]+t[:j]==t)
        if C**m!=1:continue
        for j in range(m):D[t[j:]+t[:j]]=N,C**j
        N+=1
    A=zeros(27,N)
    for i,M in enumerate(L):
        for j,k,f,g in product(range(3),repeat=4):
            if (f,g,j,k) in D:
                p,h=D[f,g,j,k]
                A[9*i+3*j+k,p]+=h*M[f,g]
    return A
def elim(A,units):
    n=A.cols
    while A.rows*A.cols:
        ij=next(((i,j) for (i,j),v in A.todok().items() if all(x.is_number or x in units for x in Mul.make_args(factor(v)))),None)
        if not ij:break
        i,j=ij
        A=(A-A[:,j]*A[i,:]/A[i,j]).applyfunc(cancel)
        A.row_del(i);A.col_del(j)
    return A[[i for i in range(A.rows) if A[i,:]!=zeros(1,A.cols)],:]
for k,L in enumerate(cases()):
    for C in (-1,I):
        A=coeff(L,C)
        assert A.cols==(21 if C==-1 else 18)
        m=3 if k<2 else 2
        n=7-m
        B=elim(A,[a,b] if k==0 else ([b] if k>=2 else []))
        if k==3 and C==-1:
            assert any(cancel(t/(b-1)).is_number and t!=0 for t in B)
            assert any(cancel(t/(b**2+1)).is_number and t!=0 for t in B)
            r=B.cols-1
        else:r=B.cols
        h=A.cols-A.subs({a:2,b:3,c:7}).rank()
        assert r<=n+1 and h<=n
        print(k,C,r,h)
        if k==0:
            for drop in ((a,),(b,),(a,b),(a,b,c)):
                B=elim(A.subs({v:0 for v in drop}),[a,b] if len(drop)!=2 else [c])
                assert B.cols<=n+len(drop)
                print(drop,B.cols)

```

```text
0 -1 5 0
(a,) 5
(b,) 5
(a, b) 6
(a, b, c) 3
0 I 3 0
(a,) 3
(b,) 3
(a, b) 4
(a, b, c) 3
1 -1 5 1
1 I 3 0
2 -1 6 0
2 I 4 0
3 -1 6 2
3 I 5 1
```
