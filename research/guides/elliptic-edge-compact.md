# 純平方の一辺の射影商

[主原稿](../../sections/elliptic_edge_compact.tex)。[通常商の導手](elliptic-graded-conductor.md)と同じ巡回番号を使うが、二位置の基底は独立に変えられる。Python 3 と SymPy で有理数体上の恒等式を検査する。

* 六係数から切断を作り、指定四対の補空間での一次部分を二つの外積ではなく二つの列の対称積として求める。各列の次数1の斉次化は無限遠でも独立である。
* 行と列の対を順序通りに取り、右文字を1だけ下げて四巡回の積の比を求める。二つの端は比を使わず台で区別する。指定四対の主行列が可逆な近傍で初めの四列の掃き出しと偶数和のブロックも照合する。
* 最後に八つの倍率変数で、二方向の二次式が対角作用に不変であることを確かめる。局所切片と正規性は本文で証明する。

```python
import sympy as s
from itertools import combinations
h,d,e,r,p,q=s.symbols('h d e r p q')
I=s.I
words={}
for c,v in zip((h,d,e,r,p,q),((0,0,0,2),(0,0,1,1),(0,1,0,1),(0,1,3,2),(0,1,2,3),(0,3,2,1))):
 for i in range(4):
    for j in range(4):
        w=tuple((b+i)%4 for b in (v[j:]+v[:j]))
        assert words.setdefault(w,c)==c
t=s.Symbol('t')
V=[(a,b) for a in range(4) for b in range(4) if (b-a)%4!=1]
D=s.Matrix([[words.get(i+j,s.S(0)).subs({h:t,d:t*t,r:1,e:0,p:0,q:0}) for j in V] for i in V])
def vector(pairs):
    return s.Matrix([int(ij in pairs) for ij in V])
U=t*vector([(0,0),(2,2)])+vector([(1,3),(3,1)])
W=vector([(0,2),(2,0)])+t*vector([(1,1),(3,3)])
assert D==U*W.T+W*U.T
assert all(s.expand(a)==0 for a in D-U*W.T-W*U.T)
X,Y=s.symbols('X Y')
A=s.zeros(4)
for (i,j),v in zip(V,X*U+Y*W):A[i,(j-1)%4]=v
print(A)
test=s.cancel(A[0,1]*A[2,3]*A[1,2]*A[3,0]/(A[0,3]*A[2,1]*A[1,0]*A[3,2]))
assert test==1/t**4
M,N=(1-t*t)**2,(1+t*t)**2
assert s.simplify(M*N/(M+N)**2-(1-t**4)**2/(4*(1+t**4)**2))==0
print('boundary PASS')
pairs=[(j,(j+i)%4) for i in [1,3,0,2] for j in range(4)]
mat=s.Matrix([[words.get(i+j,0) for j in pairs] for i in pairs])
B=s.Matrix(4,4,lambda i,j:int((i-j)%4==1))
assert mat[:8,8:]==s.zeros(8)
assert mat[:4,:4]==e*s.eye(4)+p*B**2
assert mat[4:8,:4]==r*B.T+d*B
assert s.simplify(mat[4:8,:4]*mat[:4,:4].inv()-((p*r-d*e)*B+(p*d-r*e)*B.T)/(p*p-e*e))==s.zeros(4)
ix=[V.index(a) for a in pairs[8:]]
assert mat[8:,8:].subs({h:t,d:t*t,r:1})==D.extract(ix,ix)
l=s.symbols('l:4')
m=s.symbols('m:4')
def w(i,j):return l[i%4]*m[j%4]
def k(j,a):return w(j+a,j-a)/w(j,j)
for j in range(4):
 assert s.cancel(k(j,1)*k(j+1,1)*w(j,j+1)/w(j+2,j-1))==1
 assert s.cancel(k(j,-1)*k(j+1,-1)*w(j+1,j)/w(j-1,j+2))==1
print('blocks and torus PASS')
```

```text
Matrix([[0, Y, 0, X*t], [Y*t, 0, X, 0], [0, X*t, 0, Y], [X, 0, Y*t, 0]])
boundary PASS
blocks and torus PASS
```
