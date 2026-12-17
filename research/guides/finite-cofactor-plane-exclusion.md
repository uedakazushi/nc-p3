# 有限辺の余因子の共通平面の排除

[主原稿](../../sections/finite_cofactor_plane_exclusion.tex)。[平面上の分解](../../sections/finite_split_quadric_divisor.tex)の prop:finite-cofactor-plane-kronecker で得る外積座標により、二次小行列式は印を通る全四次式を張る。[四次系](../../sections/finite_octic_defect.tex)が与える埋め込みを使う。平面因子があれば三次の場合を含め最大公約因子は印の台を避ける。一方、印を避ける一次因子だけを持つとき、吹上げ上での六次式と五次式の固有交叉は空でないのにその次数が零となる。

Python 3 と SymPy で、平面上の外積座標とその二次積の階数を有理数上で求める。非比例な二乗二つの和の二次小行列式の恒等式も検算する。最後の三行は共通因子の次数、原始成分の次数、数値積である。証明で交叉を用いるのは第一行だけで、次数二以上で印を避ける場合は偏導関数だけで排除できる。

```python
from sympy import Matrix, symbols, expand
from itertools import combinations
x,y,z=symbols('x y z')
u=Matrix([x,y,z,0])
v=Matrix([0,x,y,z])
pairs=list(combinations(range(4),2))
V=[u[i]*v[j]-u[j]*v[i] for i,j in pairs]
def rank(forms,d):
    return Matrix([[expand(p).coeff(x,i).coeff(y,j).coeff(z,d-i-j)
                    for i in range(d+1) for j in range(d+1-i)]
                   for p in forms]).rank()
print(rank(V,2),rank([p*q for p in V for q in V],4))
a,b,c,d=symbols('a b c d')
M=Matrix([[a,b],[c,d]])
assert expand((M*M.T).det()-(a*d-b*c)**2)==0
for m in [1,2,3]:
    e=6-m
    print(m, e, 4*(8-2*m)*e-20*3*2)
```

```text
6 15
1 5 0
2 4 -56
3 3 -96
```
