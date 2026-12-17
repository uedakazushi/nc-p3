# 二矢商の五型を実現する二鉛筆

[定理・命題](../../sections/pair_quotient_profiles.tex) の位置0での検算。
次を /tmp/pair.py として保存し、リポジトリ直下の再現環境で
PYTHONPATH=computations python3 /tmp/pair.py を実行する。
窓を四回回転し元に戻して有限判定を適用する。
有理数係数の三次積の行列式を変数 z で計算する。
各非零例外の z²=t は有理数の平方でないので、二次体の正則表現で
行列の階数がちょうど倍になる。両埋め込みの階数は同じである。
次数10を確認し、さらに無限遠で直接階数を調べる。
最後の補助検査は最初の鉛筆の z=0 で零化直線上の点を別変数 z で調べる。
小行列式の最大公約式に二根があり、無限遠は階数4である。
この二次元の尾は点を持つ例である。

```python
from finite_rank_recognition import I,Paths,ONE,product,fmpq_mat,sparse,sp,comb
from verify_finite_rank_recognition import walsh_sample
from itertools import combinations
w=walsh_sample()
edges=[]
for p in I:
    edges.append([sparse(c) for c in w.columnspace()])
    a=list(w)
    w=sp.Matrix(16,16,[a[64*(i%4)+i//4] for i in range(256)])
P=Paths(edges)
assert all(P.check(n,comb(n+3,3)) for n in range(1,6))
def mat(u,n):
    m=fmpq_mat(len(P.bases[1][n-1]),len(P.bases[0][n]))
    for j,y in enumerate(P.bases[1][n-1]):
        for i,x in enumerate(u):
            if x:
                for k,c in P.image(0,(i,)+y).items():m[j,k]+=x*c
    return m
def pair(a,b,n):
    return fmpq_mat(mat(a,n).tolist()+mat(b,n).tolist())
def ranks(a,b):
    return [comb(n+3,3)-pair(a,b,n).rank() for n in range(2,6)]
e0,e1,e2,e3=[tuple(int(i==j) for i in I) for j in I]
def defect(a,b,c,t,n):
    x=pair(a,b,n)
    y=pair([0]*4,c,n)
    r,h=x.nrows(),x.ncols()
    z=fmpq_mat(2*r,2*h)
    for i in range(r):
        for j in range(h):
            z[i,j]=z[i+r,j+h]=x[i,j]
            z[i+r,j]=y[i,j]
            z[i,j+h]=t*y[i,j]
    assert z.rank()%2==0
    return h-z.rank()//2
from finite_rank_recognition import recognize
assert recognize(w)==['W']
z=sp.Symbol('z')
def det(b,c):
    m=sp.Matrix(20,20,[sp.Rational(str(x)) for x in pair(e0,b,3).entries()])
    n=sp.Matrix(20,20,[sp.Rational(str(x)) for x in pair([0]*4,c,3).entries()])
    return sp.Poly((m+z*n).det(method='domain-ge'),z).monic()
def check(b,c,zero,roots):
    f=z**zero
    for p,q,m,dims in roots:
        t=sp.Rational(p,q)
        assert not sp.sqrt(t).is_rational
        f*=(z**2-t)**m
        assert [defect(e0,b,c,p*ONE/q,n) for n in range(2,6)]==dims
    assert det(b,c)==sp.Poly(f,z,domain=sp.QQ) and det(b,c).degree()==10
    assert ranks(e0,c)==[2,0,0,0]
    print(sp.factor(f),ranks(e0,b))
check(e1,e2,2,[(p,q,1,[2,1,0,0]) for p,q in
               [(-127,2324),(3181,27473),(-10316,137365),(3281696,9093563)]])
check(e2,e3,0,[(35,6,1,[2,1,1,1]),(27473,6300,4,[3,4,5,6])])
assert ranks(e0,e1)==[2,2,2,2]
A=sp.Matrix(6,4,lambda j,h:sum(
    sp.Rational(str(edges[0][j].get(4*i+h,0)))*z**(i-2) for i in [2,3]))
g=sp.gcd_list([A[list(J),:].det() for J in combinations(range(6),4)])
print('point test',sp.factor(g),A.diff(z).rank())
```

出力

```
z**2*(2324*z**2 + 127)*(27473*z**2 - 3181)*(137365*z**2 + 10316)*(9093563*z**2 - 3281696)/79753982794206201740 [2, 2, 2, 2]
(6*z**2 - 35)*(6300*z**2 - 27473)**4/9451776600000000 [2, 0, 0, 0]
point test 2*(35*z**2 - 6) 4
```
