# 二点までの成分検査

[主原稿](../../sections/fixed_two_tests.tex)。[全点での二次判定](fixed-global-jets.md)を使う。最初に四次小行列式の最大公約因子を調べる。共通因子がない場合、一般平面上の長さ16の切断環で X と F の正次元性を調べる。いずれも正次元なら空間接点を三次式で取り、その中の二次初期式が消える点を二次式で調べる。有限環への還元は主原稿末尾の系に従う。単一の成分への所属判定やAS性の判定は別途行う。

下は Python 3 と SymPy による有理数上の再現例。符号付き巡回表示で Q=2 の量子型（補正零）、(P) の共点型、(K) の a=0 を使う。列は切断環の次元、P の乗法の余階数、P+D の余階数、P と D の像の和の余次元。逆向き評価の中心交換子は符号を反転している。階数は有理数体で計算し、例の平面と結合は固定値である。基底の探索で各指数16までを取るのは、長さ16なら標準単項式の各指数は15以下であり、16乗が残ればその時点で少なくとも17個となるため。一般入力の証明では平面と各結合の係数および最後の倍率 s は独立変数であり、ここでの固定値による網羅性は主張しない。

```python
from itertools import combinations, product
import sympy as s
v=s.Matrix(s.symbols('x y z t'))
x,y,z,t=v
def edge(V,kind,rev=False):
    x,y,z,t=V
    u=s.Matrix([x,y,z])
    K=s.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
    if kind=='quantum':
        M=s.Matrix([[0,-2*z,y],[z,0,-2*x],[-2*y,x,0]])
        if rev:M=s.Matrix([[0,z,-2*y],[-2*z,0,x],[y,-2*x,0]])
    else:
        M=s.diag(x,y,0)+(-K if rev else K)
    w=s.Matrix([0,0,-t if kind=='K' else 0])
    return M.row_join(w).col_join((t*s.eye(3)).row_join(-u))
def contract(m,n,k):
    return s.Matrix(m,n,lambda i,j:((i+k+1)*(j+k+1)**2+5*i*j**3+3*j+i*i*j)%19-9)
def kernel(A):
    return s.Matrix([(-1)**i*A[:,[j for j in range(4) if i!=j]].det() for i in range(4)])
for kind in ['quantum','concurrent','K']:
    M=edge(v,kind)
    polys=[M[list(rows),:].det().expand() for rows in combinations(range(6),4)]
    # Restrict to the linearly parametrized affine plane in P3.
    T=s.Matrix([1-5*y-7*z,y,z,1-3*y-4*z])
    L=s.Matrix([p.subs({x:T[0],t:T[3]}) for p in polys])
    A,B,P=contract(3,15,2)*L
    G=s.groebner([A,B],y,z,order='grlex',domain=s.QQ)
    lead=[h.LM(order=G.order).exponents for h in G.polys]
    basis=[y**i*z**j for i,j in product(range(17),repeat=2)
           if not any(i>=p and j>=q for p,q in lead)]
    assert len(basis)==16
    def mult(h):
        h=G.reduce(h)[1]
        def vec(b):
            p=s.Poly(G.reduce(h*b)[1],y,z)
            return s.Matrix([p.coeff_monomial(e) for e in basis])
        return s.Matrix.hstack(*map(vec,basis))
    def step(r,k):
        D=contract(3,6,k)*edge(T,kind,r)
        return kernel(D)
    def ev(W,r):
        return edge(W,kind,r).applyfunc(lambda h:G.reduce(h)[1])
    H=contract(4,12,4)*(ev(step(False,1),False).col_join(ev(step(True,3),True)))
    def rem(h):
        return G.reduce(h)[1]
    D=0
    for rows in combinations(range(4),2):
        other=[j for j in range(4) if j not in rows]
        D+=(-1)**(sum(rows)+1)*rem(H[list(rows),:2].det())*rem(H[other,2:].det())
    I=mult(P)
    J=mult(D)
    data=(len(basis),16-I.to_DM().rank(),16-(I+J).to_DM().rank(),16-I.row_join(J).to_DM().rank())
    assert data==dict(quantum=(16,6,3,3),concurrent=(16,7,4,4),K=(16,3,0,0))[kind]
    print(kind,*data)
```

```text
quantum 16 6 3 3
concurrent 16 7 4 4
K 16 3 0 0
```
