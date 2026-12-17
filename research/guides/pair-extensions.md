# 二矢商の四つの加群型

[証明](../../sections/pair_point_extensions.tex) のClifford表を五つの入力で確認する。
以下を /tmp/example.py として保存し、再現環境で python3 /tmp/example.py を実行する。
有理数体で四二次式の五次倍全体の階数56を確認し、幾何学的な共通零点を除く。
ここでは二矢平面を最初の二座標ベクトルの張る空間とする。
第一列は残る二次式の階数、第二列はこの二平面からの偏極写像の階数。
始めの二例は単純である。残り三例は順に割線、異なる二点の非分裂、自己拡大である。
第三列は像 L の次元、第四列は Ext の次元である。
二因子を交互に使い、二次中心の平方を各頂点で1とする。
異なる二因子のときは偏極積の二倍を二次中心に取る。
射影座標を並べた行列の階数を比較して指定の二平面の零化直線が得られることも検査する。
吹き上げと復元は全域での本文証明による。

```python
from sympy import Matrix, Poly, eye, symbols, hessian
from itertools import combinations_with_replacement
x=symbols('x:4')
a,b,c,d=x
def mons(n):
    from math import prod
    return [prod(t) for t in combinations_with_replacement(x,n)]
def coords(f,n=2):
    p=Poly(f,*x)
    return [p.coeff_monomial(m) for m in mons(n)]
def check(Q,k,i,j):
    U=[a*a+c*c,b*b+d*d,a*b+c*c+2*d*d,Q]
    assert Matrix([coords(f*m,5) for f in U for m in mons(3)]).rank()==56
    assert Matrix([coords(f.subs({c:0,d:0})) for f in U]).rank()==3
    M=hessian(Q,x)
    assert M.rank()==k
    start=[k,M[:,:2].rank()]
    if k>=3:
        print(*start)
        return
    y=symbols('r:16')
    def D(s,v):
        return Matrix([[int(v==[i,j][s%2]),y[4*(s%4)+v]],
                       [0,int(v==[j,i][s%2])]])
    R=Matrix([coords(f) for f in U]).nullspace()
    def sym(s,l,t):
        return (D(s,l)*D(s+1,t)+D(s,t)*D(s+1,l))/2
    eq=[]
    for s in range(4):
        m=Matrix([sym(s,l,t)[0,1] for l,t in combinations_with_replacement(range(4),2)])
        eq.extend((r.T*m)[0] for r in R)
        eq.append((sym(s,i,j)*sym(s+2,i,j)*(1 if i==j else 4))[0,1])
    A=Matrix(eq).jacobian(y)
    L=Matrix.hstack(eye(4)[:,i],*[r[:4,:] for r in A.nullspace()])
    assert L.rank()==L.row_join(eye(4)[:,2:]).rank()
    print(*start,L.rank()-1,L.rank()-(1 if i==j else 2))
check(a*c+b*d,4,None,None)
check(a*c+d*d,3,None,None)
check(c*d,2,3,2)
check(a*d,2,3,0)
check(d*d,1,3,3)
```

出力

```
4 2
3 1
2 0 3 2
2 1 3 2
1 0 3 3
```
