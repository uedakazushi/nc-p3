# 有限辺の全点での余因子の有限性

[主原稿](../../sections/finite_cofactor_quadric_exclusion.tex)。[平面排除](finite-cofactor-plane-exclusion.md)後の既約二次因子は[二次曲面での分解](../../sections/finite_split_quadric_divisor.tex)に帰着する。対称積では余法加群の長さ十を実現できず、二列表示では二母線で必要な交叉長六に届かない。[十九次の場合](../../sections/finite_nineteen_hilbert_burch.tex)は[四次錐の極形式](../../sections/finite_vertex_polar.tex)により頂点での平面切断長が矛盾する。

Python 3 と SymPy を使う。長さ、未知数、単項式対の関係の階数、解の定数項の階数を有理数上で順に表示する。平面の場合は消去した一次式の自由な像を除外する。前三例では必要な関係だけで定数項が消える。最後は完全交叉の比較例である。末尾の多項式は三変数二次式のヘッセ行列式である。

```python
import sympy as s
from itertools import combinations
u,v,t=s.symbols('u v t')
for gens,base in [
 ([u*u,u*v,v*v],[1,u,v]),
 ([u*u,u*v,v**3],[1,u,v,v*v]),
 ([u*u,u*v,u*t,v*v,v*t,t*t],[1,u,v,t]),
 ([u*u,v*v],[1,u,v,u*v])]:
 n=len(base)
 cols=len(gens)*n
 A=s.zeros(0,cols)
 for i,j in combinations(range(len(gens)),2):
    M=s.zeros(n,cols)
    l=s.lcm(gens[i],gens[j])
    for r,sgn in [(i,1),(j,-1)]:
        for a,b in enumerate(base):
            val=s.cancel(l*b/gens[r])
            if val in base:M[base.index(val),n*r+a]=sgn
    A=A.col_join(M)
 N=s.Matrix.hstack(*A.nullspace())
 print(n,cols,A.rank(),N[::n,:].rank())
a,b,c,d,e,r=s.symbols('a b c d e r')
M=s.hessian(u*v+r*(a*u*u+b*u*v+c*v*v+d*u*t+e*v*t),(u,v,t))
print(s.collect(M.det(),r))
```

```text
3 9 3 0
4 12 4 0
4 24 6 0
4 8 0 2
2*d*e*r**2 + r**3*(-2*a*e**2 + 2*b*d*e - 2*c*d**2)
```
