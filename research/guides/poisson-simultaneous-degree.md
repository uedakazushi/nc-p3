# 六族の同時次数の下界

[主原稿](../../sections/poisson_simultaneous_degree.tex)。[例外成分での三次式](exceptional-cubic-transport.md)と[中央の滑らかな点](poisson-null-truncation.md)を使う。次数四以下の候補は例外点で三次項の二座標が決まり、この二座標から中央の点 U と方向 V での値と微分が決まる。

次の Python 3、SymPy、NumPy の検算は第一基本定理による全置換を列挙する。入力の自己縮約を捨て、各文字対の順序と重複する有向辺の組を整理する。これらの操作の正当性は原稿に示す。配列 B,V,Z は本文の 2B,2V,4Z、U はそのまま。全成分は整数で、計算途中も絶対値 14 以下の入力と単位行列の積を各縮約で高々 4⁸ 個足し、交代化と対称化、微分、係数比較をしても符号付き 64 ビットに収まる。最後の値は有理数上の値である。

```python
from itertools import permutations
import numpy as np
from sympy import Matrix, zeros, symbols, hessian, Rational
from itertools import combinations
pairs=list(combinations(range(4),2))
x,y,z,w=X=symbols('x:4')
r=[-5,-1,3,7]
def tensor(p):
    T=np.zeros((4,4,4,4),dtype=np.int64)
    for (i,j),f in zip(pairs,p,strict=True):
        H=hessian(f+0*x,X)/2
        assert all(v.is_Integer for v in H)
        T[i,j]=np.array(H,dtype=np.int64)
        T[j,i]=-T[i,j]
    return T
def jac(f):
    return tensor([f.diff(z),-f.diff(y),0,f.diff(x),0,0])
B=tensor([2*(r[i]*X[i]*X[j-1]-r[j]*X[j]*(X[i-1] if i else 0)) for i,j in pairs])
U=jac(-2*(x*z*z+y**3+w*x*x))
V=jac(2*(y*z*z-x*y*w))
Z=jac(2*y*y*w)
def emit(q,X,Y,Z):
    V=np.einsum(q,X,Y,Z,np.eye(4,dtype=np.int64),np.eye(4,dtype=np.int64),optimize=True)
    U=V-V.swapaxes(0,1)
    return U+U.swapaxes(2,3)
def graphs():
    used=set()
    for p in permutations(range(8)):
        if any(i//2==k//2 for i,k in enumerate(p[:6])):continue
        if any(p[i]>p[i+1] for i in (0,2,4,6)):continue
        edges=tuple(sorted((i//2,j//2) for i,j in enumerate(p)))
        if edges in used:continue
        used.add(edges)
        s=''.join('abcdefgh'[i] for i in p)
        yield 'ab'+s[:2]+',cd'+s[2:4]+',ef'+s[4:6]+',i'+s[6]+',j'+s[7]+'->ijgh'
n=0
for q in graphs():
    n+=1
    R=emit(q,B,B,B)
    T=emit(q,U,U,U)
    W=emit(q,U,U,V)+emit(q,U,V,U)+emit(q,V,U,U)
    k=int(T[0,1,1,2])
    assert (2*T==k*V).all() and (2*W==k*Z).all()
    assert 1304*k+3*int(R[1,2,0,0])+105*int(R[2,3,1,1])==0
print(n)
print(-(3*Rational(-375,28)+105*Rational(-2105,84))/163)
```

```text
63
18700/1141
```
