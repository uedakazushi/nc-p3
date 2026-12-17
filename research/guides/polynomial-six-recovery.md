# 一次交換子からの六枝の分離

[主原稿](../../sections/polynomial_six_recovery.tex)。[Poisson錐の六型](../../sections/polynomial_window_poisson_components.tex)を入力とし、量子側の一般表示を用いずに分離する。[正次元認識](../../sections/positive_rank_recognition.tex)は近傍での全点の正則性に使う。[引戻し](../../sections/polynomial_pullback_component.tex)と[二有理型](../../sections/polynomial_all_degree_open.tex)には各切片成分で稠密となる明示族が必要である。

Python 3 と SymPy を使う。六標本の四つの係数のLie微分を三次単項式ごとに並べ、有理数上で正確な階数を取る。一般階数の上界は本文の安定群で与える。最後に二平面型の括弧と余剰の二次式の三係数を有理数上の多項式として比較する。

```python
import sympy as s
x,y,z,w=X=s.symbols('x y z w')
R=s.Matrix(X)
def grad(f):
    return s.Matrix([f.diff(u) for u in X])
def rank(A):
    T=[]
    for i in range(4):
        for j in range(4):
            M=s.zeros(4)
            M[i,j]=1
            B=(A.jacobian(X)*M*R+M.T*A-M.trace()*A).expand()
            T.append([s.Poly(b,*X) for b in B])
    from itertools import combinations_with_replacement as comb
    return s.Matrix([[b.coeff_monomial(u*v*t)
        for b in row for u,v,t in comb(X,3)] for row in T]).rank()
Q=x*x+2*x*y+3*y*y+z*w
f=sum(v*v for v in X)
g=x*x+2*y*y+3*z*z+5*w*w
h=x*y*z+y**3+z**3+w**3
F=[s.Matrix([y*z*w,2*x*z*w,4*x*y*w,-7*x*y*z]),
   Q*(y*grad(x)+3*x*grad(y))-2*x*y*grad(Q),
   g*grad(f)-f*grad(g),3*h*grad(x)-x*grad(h)]
U=X[:3]
from itertools import combinations,combinations_with_replacement
A=s.zeros(4,1)
i=0
for a,b in combinations(U,2):
    for u,v in combinations_with_replacement(U,2):
        i+=1
        A+=i*u*v*(a*grad(b)-b*grad(a))
F.append(A)
H=s.Matrix.hstack(R,s.diag(-5,-1,3,7)*R,s.Matrix([0,x,y,z]))
F.append(s.Matrix([(-1)**j*H.extract([k for k in range(4) if k!=j],[0,1,2]).det() for j in range(4)]))
for a in F:assert a.dot(R).expand()==0
r=[rank(a) for a in F]
print('orbit ranks',r)
assert r==[12,14,15,15,12,14]
l,m,c,d,b=s.symbols('l m c d b')
n=-(l+m)/2
q=c*x**2+d*x*y+b*y**2+z*w
a=(m-n)/4
e=(n-l)/4
A=l*y*q*grad(x)+m*x*q*grad(y)+n*x*y*grad(q)
D=(A.jacobian(X).T-A.jacobian(X))/4
P=(a+e)*(q-z*w)+e*y*q.diff(y)+a*x*q.diff(x)
for i,j,v in [(0,1,(a+e)*z*w+P),(0,2,e*y*w),(0,3,e*y*z),
              (1,2,-a*x*w),(1,3,-a*x*z),(2,3,0)]:
    assert (D[i,j]-v).expand()==0
print('two-plane coefficients',s.factor(a+e+2*a),s.factor(2*a+2*e),s.factor(a+e+2*e))
```

```text
orbit ranks [12, 14, 15, 15, 12, 14]
two-plane coefficients m -(l - m)/2 -l
```
