# 因子を持つ可積分形式と三成分の交叉

[主原稿](../../sections/poisson_divisorial_forms.tex)。[可換窓での六枝](../../sections/polynomial_window_poisson_components.tex)のうち、次数二の葉層の開部分から落ちる非零形式を扱う。ここで交叉を計算するのは共通因子を持つ閉集合の三成分である。

Python 3 と SymPy で以下を実行する。一般の斉次二次括弧の六十係数に有理数上で発散零の十五独立条件を課し、残る四十五係数を不定元として四つのJacobi式を比較する。後半は一般ファイバーを調べるための例で、係数の最大公約因子は非零定数倍を同一視する。全点の包含と次元の上界は本文で示す。

```python
import sympy as s
from itertools import combinations
T=range(4)
x,y,z,t=X=s.symbols('x y z t')
M=[X[i]*X[j] for i in T for j in T if i<=j]
F=s.eye(4)
a=s.symbols('a:60')
L=s.zeros(4)
for u,(i,j) in enumerate(combinations(T,2)):
    L[i,j]=sum(a[10*u+k]*v for k,v in enumerate(M))
L=L-L.T
D=s.Matrix([sum(L[i,j].diff(X[i]) for i in T) for j in T])
H=D.jacobian(X).reshape(16,1).jacobian(a)
R,piv=H.rref()
assert len(piv)==15
rules={a[j]:a[j]-(R.row(i)*s.Matrix(a))[0] for i,j in enumerate(piv)}
L=L.xreplace(rules)
assert D.xreplace(rules).expand()==s.zeros(4,1)
P=L[0,1]*L[2,3]-L[0,2]*L[1,3]+L[0,3]*L[1,2]
for i,j,k,l in ((0,1,2,3),(1,2,3,0),(2,3,0,1),(3,0,1,2)):
    J=sum(L[u,r]*L[v,w].diff(X[r]) for r in T
          for u,v,w in [(i,j,k),(j,k,i),(k,i,j)])
    assert s.expand(J-(-1)**i*P.diff(X[l]))==0
print('div rank',len(piv),'Jacobi = signed gradient')
def rational(g):
    return 2*g*F[:,0]-x*s.Matrix([g.diff(u) for u in X])
for v,n in [(rational(y**2+z**2+t**2),3),
            (s.Matrix([y*z,2*z*x,-3*x*y,0]),3),
            (rational(y*z),2),(z*s.Matrix([-y,x,0,0]),3),
            (x*s.Matrix([-y,x,0,0]),1)]:
    A=v.jacobian(X)
    B=s.Matrix([A[j,i]-A[i,j] for i,j in combinations(T,2)])
    assert v.dot(s.Matrix(X)).expand()==0 and B.jacobian(X).rank()==n
    print('rank',n,'gcd',s.gcd_list(list(v)))
```

```text
div rank 15 Jacobi = signed gradient
rank 3 gcd 2
rank 3 gcd 1
rank 2 gcd 1
rank 3 gcd z
rank 1 gcd x
```
