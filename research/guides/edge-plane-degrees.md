# 四辺に共通な次数の平面計算

[主原稿](../../sections/edge_plane_degrees.tex)。[外の二枠の次数公式](edge-frame-degrees.md)を使う。m は最大小行列式の最大公約因子の次数で、r は残余曲線に沿う Samuel 重複度を次数で重み付けした和である。任意の入力を認証するには一般平面と三つの線型結合の係数を独立な不定元に取る。座標環の長さが (4−m)² であることも確認する。零次元の埋め込み部分は一般平面から外れる。

下では Python 3 と SymPy を使い、まず二十候補を全て検算する。次いで六つの交換係数を辞書順の添字対で指定した量子多項式環の辺を三例調べる。四つの添字の三つ組で交換係数の積が整合するものは順に零、一、二組で、射影像の曲線だけを持つ例、平面一枚、平面二枚の例である。実際、非零座標間で次点の座標との比を取れば整合条件が必要十分である。二座標だけ非零でそれらを含む整合三つ組がなければ他の二座標は単純に消え、残余曲線は順に六本、三本、一本の直線となる。指定した平面は各直線を座標頂点の外で切る。plane 行の出力は m、交叉長、乗法の安定階数、差 r、平面基点の商の長さ、軌道次数である。最後は二変数の極大イデアルの二乗という補助例で、長さと重複度を区別する。これは AS 窓の例としては使わない。

```python
from sympy.polys.matrices import DomainMatrix
from sympy import Matrix, Poly, QQ, gcd_list, symbols, groebner
from itertools import combinations
x=symbols('x0:4')
a,b=symbols('a b')
def profile(m,r):
    g=10-6*m+m*m-r
    assert g>=0
    return 98977136+3697992*(4-m)+3202456*(6-m)+1776816*g
for m in range(3):
    print('row',m,[profile(m,r) for r in range(11-6*m+m*m)])
assert min(profile(m,10-6*m+m*m) for m in range(3))==119182944
assert len({profile(m,r) for m in range(3) for r in range(11-6*m+m*m)})==20
def run(forms,n):
    def mix(t):
        return sum(t**i*f for i,f in enumerate(forms))
    B=groebner([mix(2),mix(3)],a,b,domain=QQ,order='grevlex')
    powers=[g.LM(order=B.order).exponents for g in B.polys]
    basis=[a**i*b**j for i in range(n*n) for j in range(n*n)
           if all(i<k or j<l for k,l in powers)]
    assert len(basis)==n*n
    def col(v):
        z=Poly(B.reduce((mix(5)*v).expand())[1],a,b)
        return [z.coeff_monomial(u) for u in basis]
    A=Matrix([col(v) for v in basis])
    return A.rows,DomainMatrix.from_Matrix(A**A.rows).rank(),n*n-groebner_len(forms,n)
def groebner_len(forms,n):
    B=groebner(forms,a,b,domain=QQ,order='grevlex')
    powers=[g.LM(order=B.order).exponents for g in B.polys]
    return sum(all(i<k or j<l for k,l in powers)
               for i in range(n*n) for j in range(n*n))
def edge(q,m,r):
    M=Matrix(6,4,[int(k==j)*x[i]-int(k==i)*t*x[j]
                  for (i,j),t in zip(combinations(range(4),2),q) for k in range(4)])
    F=[M[list(I),:].det().expand() for I in combinations(range(6),4)]
    f=gcd_list(F)
    assert Poly(f,*x).total_degree()==m
    G=[Poly(h,*x).exquo(Poly(f,*x)).as_expr() for h in F]
    sub=dict(zip(x,(a,b,1+2*a+3*b,1+3*a+5*b)))
    N,R,S=run([h.subs(sub) for h in G],4-m)
    print('plane',m,N,R,N-R,N-S,profile(m,N-R))
    assert N-R==N-S==r
edge([2,3,5,7,11,13],0,6)
edge([1,1,2,1,3,5],1,3)
edge([1,1,1,1,1,2],2,1)
N,R,S=run([a*a,a*b,b*b],2)
assert (N-R,N-S)==(4,3)
print('square',N-R,N-S)
```

```text
row 0 [150752000, 148975184, 147198368, 145421552, 143644736, 141867920, 140091104, 138314288, 136537472, 134760656, 132983840]
row 1 [134967472, 133190656, 131413840, 129637024, 127860208, 126083392]
row 2 [122736576, 120959760, 119182944]
plane 0 16 10 6 6 140091104
plane 1 9 6 3 3 129637024
plane 2 4 3 1 1 120959760
square 4 3
```
