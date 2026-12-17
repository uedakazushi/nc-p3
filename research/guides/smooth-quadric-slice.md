# 二次曲面での商写像と通常像の局所構造

[主原稿](../../sections/smooth_quadric_slice.tex)。リポジトリ直下で Python 3 と SymPy を使う。先に python3 computations/verify_quadric_attraction.py で全母数に対する横断接の次元上界と四つの横断線を確認する。次は同じ体積表示で一巡回と安定群を比較する。中立商では有限位数かつ一定階数なので、連結な母数域の固有値の重複度に限って有理点二を使える。例外の四巡回はガウス有理数で別に計算する。各組で体積の倍率、四線の行列、中立商の行列を出力する。

```python
import sys
sys.path.insert(0,'computations')
from verify_quadric_attraction import (sp, WORDS, volume, flatten, index, charge,
                                        tangent_letter, product, m)
B=volume(m)
V=[w for w in WORDS if charge(w)==(0,0)]
D=[tangent_letter(i) for i in range(4)]
def vec(U):
    return sp.Matrix([U.get(w,0) for w in WORDS])
def action(U,p,j=False):
    return {w:(-1 if j and w[-1]>=2 else 1)*U.get(tuple(p[h] for h in
             (w[-1:]+w[:-1] if j else w)),0) for w in WORDS}
def test(p,j,z):
    v=vec(B).subs(m,z)
    c=vec(action(B,p,j)).subs(m,z)
    h=next(i for i in range(256) if v[i])
    a=sp.cancel(c[h]/v[h])
    assert a and not any((c-a*v).applyfunc(sp.expand))
    directions=sp.Matrix.hstack(*map(vec,D))
    E=sp.Matrix.hstack(*(vec(action(t,p,j))/a for t in D))
    L=list(directions.T.rref()[1])
    K=directions[L,:].inv()*E[L,:]
    assert E==directions*K
    print(a,K.tolist())
    if z==m:z=2
    eq=[]
    for side in range(2):
        A=flatten(B,side).subs(m,z)
        for u,v in product(A.T.nullspace(),A.nullspace()):
            eq.append([u[i]*v[k] for w in V for i,k in [index(w,side)]])
    N=sp.Matrix.hstack(*sp.Matrix(eq).nullspace())
    O=sp.Matrix([[B[w]*int(w[i]==b) for i,b in product(range(4),repeat=2)]
                  for w in V]).subs(m,z)
    der=sp.Matrix([B[w].diff(m) for w in V])
    C=O.row_join(der).row_join(N)
    I=list(C.rref()[1])
    assert O.cols in I and N.cols==len(I)==13 and I[11]==O.cols
    C=C[:,I]
    F=sp.Matrix.hstack(*(sp.Matrix([action(dict(zip(V,col)),p,j)[w] for w in V])
                         for col in C.columnspace()))/a.subs(m,z)
    L=list(C.T.rref()[1])
    H=(C[L,:].inv()*F[L,:]).applyfunc(sp.cancel)
    assert not any((C*H-F).applyfunc(sp.expand)) and H[-2:,:11]==sp.zeros(2,11)
    print(H[-2:,-2:].tolist())
test([1,0,3,2],False,m)
test([1,0,2,3],True,m)
test([2,3,1,0],False,sp.I)
```

```text
-1 [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
[[1, 0], [0, 1]]
1 [[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]
[[1, -3/2], [0, -1]]
I [[0, 0, I, 0], [0, 0, 0, I], [0, -I, 0, 0], [-I, 0, 0, 0]]
[[-1, 1/2 + I/2], [0, 1]]
```
