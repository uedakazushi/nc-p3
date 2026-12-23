# 十九次の排除と頂点からの評価

[主原稿](../../sections/finite_vertex_polar.tex)。[次数19の余因子曲線を除く定理](../../sections/finite_nineteen_hilbert_burch.tex) thm:finite-nineteen-excluded の検査。[四辺有限の直接被覆](finite-principal-trisecant.md)ではこの定理を使わない。五次鉛筆の共通因子の既約性が得られれば、三次評価と長さ三以下の直線切断で行列式が錐になる。行列自体に対する lem:finite-nineteen-inverse は維持する。末尾の lem:finite-nineteen-vertex はこの節の系で置き換えられる。三つの二次式に共通の頂点があるので、方向の長さ三のスキームを一点ずつ濾過すれば足りる。一般の二次式を扱う lem:finite-ten-nonreduced は thm:finite-nine-cofactors と thm:finite-cofactor-product には残る。

Python 3 と SymPy で直線 x=y=0 と三つの局所完全交叉を有理数上で検算する。出力は元の商の次元、平方商の次元、平方商での直線の二式の共通核次元、その元の商への像の次元である。一般の包含は原稿の Tor 計算による。

```python
from itertools import combinations_with_replacement,product
from sympy import symbols,groebner,QQ,Matrix,Poly
x,y,z=symbols('x y z')
V=(x,y,z)
def basis(F):
    G=groebner(F,*V,order='grevlex',domain=QQ)
    lm=[g.LM(order=G.order).exponents for g in G.polys]
    def bound(i):
        return min(u[i] for u in lm if u[i]==sum(u))
    E=[v for v in product(*(range(bound(i)) for i in range(3)))
       if all(any(a<b for a,b in zip(v,u)) for u in lm)]
    B=[x**a*y**b*z**c for a,b,c in E]
    def col(f):
        rem=Poly(G.reduce(f)[1],*V,domain=QQ)
        return Matrix([rem.coeff_monomial(m) for m in B])
    return B,col
for F in [(x,y,z**3),(x**2+y*z,y**2-x*z,z**3),
          (x**2-z,y**2-x*z,z**2)]:
    A,proj=basis(F)
    B,col=basis([u*v for u,v in combinations_with_replacement(F,2)])
    L=Matrix.hstack(*(col(x*m).col_join(col(y*m)) for m in B))
    P=Matrix.hstack(*(proj(m) for m in B))
    K=Matrix.hstack(*L.nullspace())
    print(len(A),len(B),K.cols,(P*K).rank())
    assert len(B)==4*len(A) and (P*K).is_zero_matrix
```

```text
3 12 9 0
12 48 9 0
8 32 3 0
```
