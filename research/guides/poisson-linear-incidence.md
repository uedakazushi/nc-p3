# 四変数の閉二形式と六族の直接証明

[主原稿](../../sections/poisson_linear_incidence.tex)。一次解がないと仮定し、外積・縮約の飽和核を一般平面へ制限する。両側の第二 Chern 数が二になり、二次式の一般の三成分が切る曲線から標準形が出る。閉性の八次行列が可逆なので矛盾する。一次解の二種類からの被覆と、[可換窓の証明](../../sections/polynomial_window_poisson_components.tex)の成分判定を分けて読む。

リポジトリのルートから python3 computations/verify_polynomial_poisson_dimensions.py で像の次元を確認する。次のコードは PYTHONPATH=computations を設定して Python 3.11 以上と SymPy で実行する。[同じ有理点](../../computations/verify_polynomial_poisson_dimensions.py)を使う。例外型は対角四方向を足すと Euler の公式で四倍になる。最初の行は閉性の行列式と階数。続く各行は四次方程式の微分の階数と水平形式空間内の核次元。係数は全て有理数で計算する。これは六点の検算であり、全域の被覆には原稿の証明を使う。

```python
from sympy import *
from itertools import combinations
def symbol(q):
 def mat(A):return Matrix(4,4,lambda i,j:sum(LeviCivita(i,j,a,b)*c for a,b,c in A))
 a,b,c=map(mat,q)
 M=Matrix.vstack(Matrix.hstack(2*a,b),Matrix.hstack(b,2*c))
 assert M.det()==144
 print(M.det(),M.rank())
symbol([[(0,1,1),(1,2,1)],[(0,2,2),(3,1,-1)],[(0,3,1),(2,3,1)]])
from verify_polynomial_poisson_dimensions import *
x,y,z,w=X
q=x*x+2*x*y+3*y*y+z*w
f=sum(t*t for t in X)
g=x*x+2*y*y+3*z*z+5*w*w
h=x*y*z+y**3+z**3+w**3
S=sum((i*t for i,t in enumerate(pullback_tangent()[:18],1)),zeros(4,1))
E=sum(exceptional_tangent()[::5],zeros(4,1))
samples=[log_form(list(X),(1,2,4,-7)),log_form([x,y,q],(1,3,-2)),
         rational_form(f,g,2,2),rational_form(x,h,1,3),S,E]
def d2(a):
    return [diff(a[j],X[i])-diff(a[i],X[j]) for i,j in combinations(range(4),2)]
basis=[d2(m*(X[i]*gradient(X[j])-X[j]*gradient(X[i])))
       for i,j in combinations(range(4),2) for m in monomials(X,2)]
def wedge(a,b):
    return sum((-1)**(i in (1,4))*a[i]*b[5-i] for i in range(6))
for v,n in zip(samples,[15,17,17,22,18,14],strict=True):
    assert (v.dot(Matrix(X))).expand()==0
    a=d2(v)
    assert wedge(a,a).expand()==0
    polys=[Poly(wedge(a,b),*X) for b in basis]
    R=Matrix([[p.coeff_monomial(m) for m in monomials(X,4)] for p in polys])
    assert R.to_DM().rank()==45-n
    print(45-n,n)
```

```text
144 8
30 15
28 17
28 17
23 22
27 18
31 14
```
