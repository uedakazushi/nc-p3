# 原始四乗根の量子点の近傍で二移動の二乗を調べる

[証明と範囲](../../sections/quantum_half_orders.tex)。
全五成分の近傍で中立座標も置換が固定することを要する。十五枝の同時線型化と長さ5の交叉は本文中で証明する。
前半の既存検査は横断表現と零ファイバーの室を再構成する。
後半は Python と python-flint で整数演算のみ。法2、4、8の全ての対角値から
空でない部分台を作る。対角値の最後は1。偶置換の全てを使い、
非対角解について必要な二重互換の符号と零ファイバーの台の条件も検算する。
Hermite形の零行に対応する整基本変形行は飽和した整数関係の基底である。
係数が単元倍かどうかの判定は基底環上の条件のまま使う。有限体への還元で代用しない。

```sh
python3 computations/verify_quantum_attraction_fiber.py
python3 -P - <<'PY'
from itertools import permutations,combinations,product
from flint import fmpz_mat
from math import gcd
U=sorted(set(permutations((2,0,-1,-1))) | set(permutations((1,1,-1,-1))))
b=(3,2,1,1,3,2,2,3,1,0,0,0,0,0,0,0,0,0)
A={p:tuple(U.index(tuple(w[j] for j in p)) for w in U)
   for p in permutations(range(4)) if sum(p[i]>p[j] for i,j in combinations(range(4),2))%2==0}
def orbit(s):
    return {tuple(sorted(P[i] for i in s)) for P in A.values()}
def subs(n):
    out=set()
    for y in product(range(n),repeat=3):
        mask=[i for i,w in enumerate(U) if (sum(a*c for a,c in zip(w,y))+b[i]*n//2)%n==0]
        for r in range(1,len(mask)+1):
            out.update(combinations(mask,r))
    return out
def mat(s):
    return fmpz_mat([U[j][:3] for j in s])
def one(s):
    H,F=mat(s).hnf(transform=True)
    return all(sum(x*b[j] for x,j in zip(r,s))%4==0
               for r,h in zip(F.tolist(),H.tolist()) if not any(h))
assert mat(range(18)).snf().tolist()[:3]==[[1,0,0],[0,1,0],[0,0,1]]
X,Y,Z=map(subs,(2,4,8))
assert X<Y<Z and (len(X),len(Y),len(Z))==(18900,18981,19017)
L=[(0,5,13,17,(3,2,1,0)),(0,6,12,11,(2,3,0,1))]
D=set()
for a,c,d,e,p in L:
    s=(a,c,e)
    r=tuple(sorted(s+(d,)))
    P=A[p]
    assert len(orbit(s))==12 and len(orbit(r))==6 and abs(mat(s).det())==4
    assert P[a]==e and P[c]==d and U[c]==tuple(-x for x in U[d])
    assert (b[a],b[c],b[d],b[e])==(3,2,0,0)
    assert tuple(U[a][j]+U[e][j] for j in range(4)) in [
        tuple(v*(1 if j in (0,p[0]) else -1) for j in range(4)) for v in (1,-1)]
    D.update(orbit(s)|orbit(r))
assert D==Z-Y
M=[tuple(range(11)),(0,1,2,3,4,5,7,9,12),(0,1,2,3,4,5,9,10,12),(0,1,2,3,4,6,8,10,13)]
null={s for m in M for R in orbit(m) for r in range(1,len(R)+1) for s in combinations(R,r)}
assert len(D & null)==24
for p,P in A.items():
    if p[0]==0 or p[p[0]]!=0: continue
    for j,w in enumerate(U):
        v=w[0]+w[p[0]]
        assert (b[j]+b[P[j]]-v)%2==0
        if v==0:assert b[j]%2==0
    assert all(s in X for s in null if all(P[j] in s and (U[j][0]+U[j][p[0]])%2==0 for j in s))
assert all(one(s) for s in (Z-X)&null)
s=(0,1,2,11,14)
assert s in Y-X and len(orbit(s))==12 and not one(s)
print(len(X),len(Y),len(Z),len(null),len(null&(Y-X)),len(null&D))
PY
```

二行目の前半は三つの対角検査、後半は零ファイバーの非空台の総数とそのうち
法4で初めて合格する個数、法8で初めて合格する個数である。

```text
PASS: 18 weight lines, 168 chambers, four maximal support orbits and their exact periods
18900 18981 19017 16894 36 24
```
