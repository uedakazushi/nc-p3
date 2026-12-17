# 二重直線と滑らかな二次曲面の全逆像

[主原稿](../../sections/doubled_quadric_incidence.tex)。[二重二直線](doubled-pair-windows.md)と[鎖](doubled-chain-windows.md)の検算から二つの最高テンソルを読み込む。リポジトリ直下から Python 3 と SymPy を用い、有理数体上の一変数多項式として全256語を比較する。番号は四進四桁を零から数える。重みの分布と全係数の比較による分解の後、主原稿の六関係と閉軌道の分類を使う。

```python
from pathlib import Path
from itertools import product
from collections import Counter
import sympy as s
def load_guide(name,stop):
    source=Path('research/guides/'+name+'.md').read_text()
    code=source.split(chr(96)*3+'python\n',1)[1].split(stop,1)[0]
    env={'print':lambda *a,**kw:None}
    exec(code,env)
    return env
g=load_guide('doubled-pair-windows','for B,p in [(P,')
k=load_guide('doubled-chain-windows','J=[0,1,2,4,7,8]')
q=s.Symbol('q')
P=g['P'].subs(g['par']).subs({g['u']:1,g['v']:q,g['t']:0})
V=s.Matrix([[-2,1,0,0],[-2,-1,0,0],[0,0,2,1],[0,0,-2,1]])
V=V[:,[3,1,2,0]]
D=s.kronecker_product(V,V)
C=(D.T*k['Z'].subs(k['c'],-q)*D/(-16)).applyfunc(s.expand)
W=list(product(range(4),repeat=4))
def weight(w):
    return w.count(3)-w.count(0),w.count(1)-w.count(2)
print(Counter(weight(w) for w,z in zip(W,C) if z))
print(Counter(weight(w) for w,z in zip(W,P) if z))
assert all(C[i]==P[i] for i,w in enumerate(W) if weight(w)[1]==0)
Y=s.Matrix(16,16,lambda i,j:P[i,j] if weight(W[16*i+j])==(0,0) else 0)
print([Y[i] for i in [27,39,51,102]])
```

```text
Counter({(0, 0): 28, (0, 2): 16, (2, 0): 16})
Counter({(0, 0): 28, (2, 0): 16})
[-q, -1, q + 1, q - 1]
```
