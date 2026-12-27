# 安定群の次元と代表次元

[五母数の定理](../../sections/positive_inertia_five.tex)と[周期別の系統](../../sections/graded_period_modality.tex)。
h は添字付きの射影安定群次元である。通常の射影安定群は一移動を固定した部分群であり、
忘却ファイバーの代表次元 r も h と区別する。

* h が正なら平面七点型の外で五母数以下。平面七点型の一般点は h = r = 3 で六母数。
  r = 1 の底で五個に減るのは根を除いた座標数である。五という上界の最小性は用いない。
* 中央二重の二枝は点対応の有限性を使わない。交互語が非零なら最高テンソルの二切断と
  混合切断だけを使い、両方零なら三次経路の指標を使う。後者で
  xzu を左から簡約すると λ₀D₀u、右からなら λ₁D₁u が zx の前に来る。
  この比較で中央三文字から出る追加条件を仮定していない。
* 周期別の最大値には、通常の最大二成分の[内部証明](../../sections/minus_proportional_exclusion.tex)
  と添字側の成分表を使う。周期二が一般となる 30節点四次三様体型の素因子が存在するかは別問題である。
  この問いは最小周期の全点判定、所属の決定、十七成分の尽性の前提に含まれない。

## 係数の検算

次のブロックを /tmp/positive_five.py に保存し python3 -P /tmp/positive_five.py を実行する。
Python 3.12.14、SymPy 1.14.0、assert 有効。整数係数の恒等式と有理数上の階数である。
全パラメーターへの適用には本文の射影次元定理と行列の階数の開条件を用いる。
重みごとの三次数は対称三乗、接触形式は dx,dy,dz の順、最後の行は非半単純な交換行列に対応する。

```python
from itertools import combinations_with_replacement as multi
from collections import Counter
import sympy as s

w=(-1,0,0,1)
def counts(d):
 return sorted(Counter(sum(a) for a in multi(w,d)).items())
assert dict(counts(3))=={-3:1,-2:2,-1:4,0:6,1:4,2:2,3:1}
print('degree three',counts(3))

x,y,z,u=s.symbols('x y z u')
v=(x,y,z,u)
a=(-z,-u,x,y)
def form(i,j,k):
 return s.expand(sum(a[l]*(a[n].diff(v[m])-a[m].diff(v[n]))
                     for l,m,n in [(i,j,k),(j,k,i),(k,i,j)]))
assert form(0,1,2)==2*u
print('contact coefficient',form(0,1,2))

def image(P,Q):
 return s.expand(y*(s.diff(Q,y)-s.diff(P,z))-Q)
f=[image(0,q) for q in (1,z,z**2,y**2)]+[image(p,0) for p in (z,z**2)]
f.append(image(-y**2*z,y**3))
assert f==[-1,-z,-z**2,y**2,-y,-2*y*z,3*y**3]
print('independent',f)
J=s.Matrix([[1,1],[0,1]])
assert (s.kronecker_product(J,J)-s.eye(4)).rank()==2
print('Jordan rank',2)
```

```text
degree three [(-3, 1), (-2, 2), (-1, 4), (0, 6), (1, 4), (2, 2), (3, 1)]
contact coefficient 2*u
independent [-1, -z, -z**2, y**2, -y, -2*y*z, 3*y**3]
Jordan rank 2
```
