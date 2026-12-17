# 交代階数2での全通過成分

[判別式](edge-quadric-images.md)を満たす交代階数2の辺について
[原稿](../../sections/edge_quadric_support.tex)の二定理を使う。
変数順を x,y,z,w とし、後二文字が中心にある表示を使う。
対称行列の左上二次、初めの二行、全体の階数をそれぞれ d,h,r とする。
以前の標準形の残りの二次式の階数とは区別する。

| 成分 | d が2未満 | d が2 |
|---|---|---|
| 量子 | r が2以下 | r が2 |
| Ore | 全て | 全て |
| R(2,2) | h が零または r が1以下 | なし |
| R(1,3) | h が零 | なし |
| S(2,3) | h が1以下 | なし |
| 例外 | h が零 | なし |
| 負64次元 | なし | 交代項の係数が零 |

他の成分は通らない。可換多項式点では三階数とも零とする。
完備化での交叉イデアルの比較は、グラフの補正を階数一かつ交代階数2に限った錐で行う。
この部分への引戻しが被約であることは仮定しない。

## 例外型の検算

下を /tmp/support.py に置き SymPy で python3 -P /tmp/support.py を実行する。
[四軌道](../../sections/exceptional_boundary.tex)は三つの辺のうち二つ以上を選ぶ全組、
[平面十五類](../../sections/planar_exceptional.tex)は Ore にも入る表の七行を使う。
第一から三行のパラメーターを辞書順に動かし、第三行だけ同時零を除く。
三次斉次化の際には Euler 条件から残る係数を補う。
有理数多項式環で計算した最大公約因子の次数は標数零の体拡大で変わらない。
実際、代数閉包で新しい共通因子があれば、その共役の積から元の体でも因子を得る。

```python
from sympy import symbols,Matrix,gcd_list,Poly,expand
from itertools import product
t,x,y,z=symbols('t x y z')
X=Matrix([t,x,y,z])
D=Matrix([-5*t,-x,3*y,7*z])
def degree(polys):
 return Poly(gcd_list([expand(f) for f in polys if expand(f)!=0]),t,x,y,z).total_degree()
four=[]
for i,j,k in product(range(2),repeat=3):
 if i+j+k<2:continue
 M=Matrix.hstack(X,D,Matrix([0,i*t,j*x,k*y]))
 four.append(degree([M.extract([s for s in range(4) if s!=r],range(3)).det() for r in range(4)]))
def plane(p,q):
 P,Q=[expand(t**3*f.subs({x:x/t,y:y/t})) for f in (p,q)]
 return degree([P,Q,expand((x*Q-y*P)/t)])
planar=[]
for a,b in product(range(2),repeat=2):
 planar.extend([plane(a+3*b*x-x*y,2*b*y-2*y**2),plane(a+b*y-x**2,-3*x*y)])
 if a+b:planar.append(plane(-x*y,a*x+b*x**2-2*y**2))
planar.extend([plane(-x**2,1-3*x*y),plane(2*x,3*y+x**2),plane(3*x,2*y+x**2),plane(2*x,3*y)])
print(four,planar)
assert len(planar)==15 and max(four+planar)<2
```

```text
[0, 0, 0, 0] [1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]
```
