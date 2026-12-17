# 通常六関係の射影境界

[主原稿](../../sections/elliptic_diagonal_edges.tex)。[一辺の射影商](elliptic-edge-compact.md)と[最高直線の合流](elliptic-inversion-curves.md)を比較する。次は Python 3 と SymPy によるガウス有理数体上の検算である。

* 共通の対角倍率を独立変数に取り、四巡回、恒等、二重互換の各代表で比を比較する。無限遠は同時倍率で二つの直線の対角を規格化する。負符号側の四係数は順に $1,-1,-1,1$ の符号を持つ。
* 規格化後の全ての残余符号について、二乗と積の指標をトーラスの恒等式で調べる。曲面の局所環と交叉は本文の切片から求める。
* フーリエ表示の一次成分を対角部分の外で二つの列に分解し、二種類の反転と四角形の八置換で同型に必要な比を照合する。最後に例外曲線の次数2と4の射を因数分解する。一般の分岐の尽性は射の式と導関数による。

```python
import sympy as s
from itertools import product,permutations
I=s.I
l=s.symbols('l:4')
t=s.Symbol('t')
def check(v):assert s.cancel(v)==0
for k in [0,1,2]:
    for c in [s.S.One,-I]:
        def w(i,j):
            return c**(j%4)*l[i%4]*l[(j+k)%4]*(1 if (j-i)%4==1 else t)
        for j in range(4):
            if k==1:check(w(j+2,j+3)/w(j,j+1)-c*c)
            if k==0:check(w(j+1,j)/w(j,j+1)-t/c)
            if k==2:check(w(j+1,j)/w(j+2,j-1)-t*c)
print('diagonal ratios PASS')
for c,L in [(1,[1]*4),(-I,[1,1,I,I])]:
    a=lambda i:s.Integer(1)*L[i%4]
    for j in range(4):
        b=c*a(j-1)*a(j+2)/(a(j)*a(j+1))
        v=c*a(j)*a(j+2)/a(j+1)**2
        check(c**2*a(j+3)**2/a(j+1)**2-1)
        check(b-(1 if c==1 else I*(-1)**j))
        check(v-(1 if c==1 else [1,-1,-1,1][j]))
for m,n in product([1,-1],repeat=2):
    a=lambda i:[l[0],l[1],m*l[0],n*l[1]][i%4]
    for j in range(4):
        check(a(j-1)*a(j+2)/(a(j)*a(j+1))-m*n)
        check(a(j)*a(j+2)/a(j+1)**2-[m*l[0]**2/l[1]**2,n*l[1]**2/l[0]**2][j%2])
print('common slice PASS')
def element(a,b):return 4*a+b
V=s.zeros(16,1)
U=s.zeros(16,1)
for j in range(4):
    v=V if j%2 else U
    v[element(j,(j+1)%4)]=v[element((j+1)%4,j)]=(-1)**(j//2)
K=s.zeros(16)
for j in range(4):
    for a,b,c,d in set(permutations((j,j,(j-1)%4,(j+1)%4))):
        if a!=b and c!=d:K[element(a,b),element(c,d)]=(-1)**j
assert K==-U*V.T-V*U.T
for y,c in product([0,1],[s.S.One,I]):
    def f(i,j):
        return (U+V)[element(i,j)]*c**j*l[i]*l[(y-j)%4]
    count=0
    for a,b in product(range(4),[1,-1]):
        p=lambda j:(a+b*j)%4
        if any(p(y-j)!=(y-p(j))%4 for j in range(4)):continue
        count+=1
        g=lambda i,j:f(p(i),p(j))
        if y==0:check(g(1,0)*g(2,1)/(g(0,1)*g(1,2))-c**(-2))
        else:check(g(1,2)/g(3,0)+c**(-2))
    assert count==4
print('inversion contacts PASS')
for z in [3,2,-2]:
 print(z,s.factor(t**2-z*t+1),s.factor(t**4-4*t**2+2-z))
```

```text
diagonal ratios PASS
common slice PASS
inversion contacts PASS
3 t**2 - 3*t + 1 t**4 - 4*t**2 - 1
2 (t - 1)**2 t**2*(t - 2)*(t + 2)
-2 (t + 1)**2 (t**2 - 2)**2
```
