# 全有限窓の四つの旗と同型空間

[主原稿](../../sections/finite_tensor_flags.tex)。[点環での三角消去](../../sections/planar_point_flags.tex)と[台の移送](../../sections/finite_support_transport.tex)に対し、ここでは原テンソルを直接扱う。長さ9での一意性と旗の手順は独立である。旗の上限と消去回数は本文の証明による。

リポジトリ直下で次のブロックを PYTHONPATH=computations python3 -P - の標準入力に与える。Python 3、NumPy、SymPy、python-flint を用いる。[二十印の入力](finite-mark-rows.md)を素数1009で還元し、被約な配置から四つの順序付き三点を選ぶ。出力は三点の番号、消去した座標の辞書式番号（いずれも零始まり）、残った台の大きさ、十二列の整数行列の非零単因子。指数の分母は2と3までで、行列計算は法による還元の間で絶対値が 24 倍の 1009 の三乗以下である。四回とも単冪の基底変更による不変性と対角基底変更による共変性を検査する。最後の一組だけ非自明な単因子2を持つ。これは剰余体での実装例で、標数零の全窓の証明には使わない。

```python
from verify_twenty_mixed_bracket_invariants import (
    np, sp, tensor, lift, configurations, P, reduced)
from itertools import combinations
from sympy.matrices.normalforms import smith_normal_form
odd,first,third=configurations()
pts=np.stack(list(zip(first,odd,third,odd))).astype(np.int64)
w=(tensor(lift())%P).astype(np.int64)
def act(u,t,n):
    return np.moveaxis(np.tensordot(u,t,axes=(1,n)),0,n)%P
def frame(J):
    t=w.copy()
    for n in range(4):
        v=pts[list(J),n,:]
        if len(reduced(v)[1])<3:return
        A=next(m for r in np.eye(4,dtype=np.int64)
               if len(reduced(m:=np.vstack([v,r]))[1])==4)
        t=act(A,t,n)
    return t
gens=list(combinations(range(4),2))
def row(X,t):
    mats=X.reshape(4,6)
    for n in range(4):
        A=np.zeros((4,4),dtype=np.int64)
        for (j,i),a in zip(gens,mats[n]):A[i,j]=a
        E=np.eye(4,dtype=np.int64)
        Z=E.copy()
        for d in (1,2,3):
            Z=(Z@A%P)*pow(d,-1,P)%P
            E=(E+Z)%P
        t=act(E,t,n)
    return t
def norm(t):
    H=np.eye(24,dtype=np.int64)
    pivots=[]
    for a in np.ndindex(t.shape):
        V=np.array([t[a[:i]+(j,)+a[i+1:]] if a[i]==k else 0
                    for i in range(4) for j,k in gens],dtype=np.int64)
        b=H@V%P
        if not np.any(b):continue
        j=np.flatnonzero(b)[0]
        u=H[j]*pow(int(b[j]),-1,P)%P
        z=row(-int(t[a])*u%P,t)
        assert z[a]==0
        r=np.ravel_multi_index(a,t.shape)
        assert np.array_equal(z.flatten()[:r],t.flatten()[:r])
        H=np.delete((H-b[:,None]*u)%P,j,axis=0)
        t=z
        pivots.append(int(r))
    assert len(pivots)==24
    return t,pivots
def weights(t):
    A=np.array([[int(a[i]==j) for i in range(4) for j in (1,2,3)] for a in np.argwhere(t)])
    return tuple(abs(int(x)) for x in smith_normal_form(sp.Matrix(A[1:]-A[0])).diagonal())
print(P,len(pts))
for J in [(0,1,2),(3,7,12),(2,5,15),(1,2,0)]:
    t=frame(J)
    if t is None:continue
    v,p=norm(t)
    g=(np.arange(1,25,dtype=np.int64)**3)%P
    a,b=norm(row(g,t))
    assert np.array_equal(a,v) and p==b
    for n in range(4):
        D=np.diag(np.arange(1,5,dtype=np.int64)+13*n)
        t=act(D,t,n)
        v=act(D,v,n)
    a,b=norm(row(g,t))
    assert np.array_equal(a,v) and p==b
    print(J,p,np.count_nonzero(v),weights(v))
```

```text
1009 20
(0, 1, 2) [18, 19, 21, 25, 29, 31, 33, 35, 42, 46, 49, 50, 69, 70, 71, 81, 84, 100, 116, 132, 145, 196, 198, 209] 108 (1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
(3, 7, 12) [18, 19, 21, 25, 27, 29, 30, 33, 42, 46, 49, 50, 69, 70, 71, 81, 84, 100, 116, 132, 145, 196, 198, 209] 138 (1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
(2, 5, 15) [18, 19, 21, 25, 27, 29, 30, 33, 42, 46, 49, 50, 69, 70, 71, 81, 84, 100, 116, 132, 145, 196, 198, 209] 128 (1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
(1, 2, 0) [18, 19, 21, 25, 27, 29, 30, 33, 42, 46, 49, 50, 69, 70, 71, 81, 84, 100, 116, 132, 145, 196, 198, 209] 64 (1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2)
```
