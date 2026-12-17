# 全二二次完全交叉の不変微分

[主原稿](../../sections/nonreduced_cycle_character.tex)。[被約な場合](additive-cycle-character.md)に加え、非被約な錐では方向の長さ四のスキーム上で三次式を調べる。平面特異点での接次元が三なら水平三次テンソルを使う。どちらの証明でも四移動の半単純性を仮定しない。

三直線の鎖では Python 3 と SymPy により全256語での四辺の消滅を整数行列にする。各対の可換化で xy を消し、yt を −xz に置き換える。核と階数は有理数上で求める。指定座標の確認後、二切断の評価行および七次小行列式を出力し、残る係数で対称部分の階数が一以下であることを検算する。

```python
import sympy as s
from itertools import product
from sympy.polys.matrices import DomainMatrix
W=list(product(range(4),repeat=4))
def basis():
    rows={}
    for j,w in enumerate(W):
        for i in range(4):
            a,b,c,d=w[i:]+w[:i]
            pair=tuple(sorted([a,b]))
            if pair==(0,1):continue
            sign=(-1)**b if i==3 else 1
            if pair==(1,3):pair=(0,2);sign=-sign
            rows.setdefault((i,c,d,pair),{})[j]=sign
    T=DomainMatrix(dict(enumerate(rows.values())),(len(rows),256),s.ZZ).nullspace().to_Matrix()
    return T
T=basis()
print(T.shape)
v=s.symbols('a:'+str(T.rows))
P=(s.Matrix([v])*T).reshape(16,16)
print(T.rref()[1])
a,b,c,d=v
print([P[1,1],P[4,4],P[13,13],P[11,1]])
R=s.Matrix(16,16,lambda i,j:P[4*(j%4)+i//4,4*(i%4)+j//4])
for A in [P,R]:
    print(A.row(11),A.row(3))
    I=[1,4,11,2,7,3,6]
    print(s.factor(A[I,I].det()))
S=s.Matrix(16,16,lambda i,j:P[i,j]+P[4*(i%4)+i//4,j])
print(S.subs({a:0,b:0}).rank())
```

```text
(4, 256)
(17, 27, 34, 68)
[a0, a1, a2, a3]
Matrix([[0, a3, 0, 0, -a3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]) Matrix([[0, 0, 0, 0, 0, 0, a2 + a3, 0, 0, -a2 - a3, 0, 0, 0, 0, 0, 0]])
-a3**2*(a0 + a1)*(a2 + a3)**4
Matrix([[0, a2 + a3, 0, 0, a2 + a3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]) Matrix([[0, 0, 0, 0, 0, 0, -a3, 0, 0, -a3, 0, 0, 0, 0, 0, 0]])
-a3**4*(a0 - a1)*(a2 + a3)**2
1
```
