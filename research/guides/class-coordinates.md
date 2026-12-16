# 同型類の座標と全逆像

[主定理](../../sections/class_coordinates.tex)の再現は標数零の代数閉体上で行う。
有限座標は構成可能な関数である。座標を列と見てそのまま極限を取る判定には使わない。

1. [二種類の核](../../sections/global_as_orbits.tex)を行簡約して零行を補い、
   次元を記録する。通常の関係空間は最高テンソルを含む四窓との対応から消去する。
   軌道の閉包を一つ取った後、その境界上の点と同一視しない。
2. 通常類を落とす写像の像と次元別ファイバーを消去で分ける。
   基底付き通常空間の次元を直接計算しない場合は、全体で e の代わりに14を使える。
   [外部入力](graded-source-totals.md)の次元上界を使うときは9でよい。
   これを零次元ファイバーの底の長さと通常座標の最後の根を除いた長さの両方に使う。
3. 有限群の各軌道を積の係数で分離する。整数係数行列を成分の絶対値の最大値、
   次いで行優先の辞書式順で列挙して有限射影の候補を取る。
   各行列を使える底を求めるには、二度目の射影でも全ファイバーが零次元以下であることを検査する。
   一般点の試験だけでは特殊値を落とし得る。
4. 最後の根の線型式は底ごとに、全対を分離する最小の非負整数で選ぶ。
   ラベルを別に送らず、作用・忘却・指示関数を全根に同時補間する。
   反対環が反転に対応するのは同型類の対応であり、反同型の二乗条件を含まない。
5. 逆像は指定した添字類の周期、ファイバー次元、該当する接頭部分を順に読み、
   残りを動かして三式の最大公約多項式を取る。次数零なら該当する根はない。
   同じ手順で所属や特殊化も指示関数との最大公約多項式から絞れる。

## 座標の切替えと重複の検算

次の小例は有理数係数で補間と復元だけを試す。
添字側の同じ底に四固定点と長さ四の軌道を置く。通常側で底が零のとき、
各固定点に反対環で交換する二根を置き、次元の値を0から3まで割り当てる。
これは復元アルゴリズムの独立なテストデータであり、AS代数の実現例には数えない。
座標の一般的な存在と完全性は本文の証明による。
巨大な核の全係数や層別表を展開したものではない。

```sh
python3 -P - <<'PY'
from sympy import Poly, QQ, symbols, prod, interpolate
from itertools import product
v=symbols("v")
def pol(a):return Poly(a,v,domain=QQ)
def sep(rows):
    n=len(rows[0])
    for j in range(1+(n-1)*len(rows)*(len(rows)-1)//2):
        vals=[sum(x*j**i for i,x in enumerate(a)) for a in rows]
        if len(set(vals))==len(rows):return j,vals
    raise AssertionError
def lift(vals,ys):
    return pol(interpolate(list(zip(vals,ys)),v))
def roots(vals):
    p=pol(prod(v-x for x in vals))
    assert p.discriminant()!=0
    return p
def comp(f,g,p):return f.compose(g).rem(p)
def packed(e,r,x,z):
    a=[e,7,5,6][r]
    assert len(x)==a and len(z)==r and a+r<=e
    return x+z+(0,)*(e-a-r)
for e,r in product(range(9,15),range(4)):
    a=[e,7,5,6][r]
    for x,z in [(tuple(range(1,a+1)),tuple(range(1,r+1))),((0,)*a,(0,)*r)]:
        s=packed(e,r,x,z)
        assert len(s)==e and s[:a]==x and s[a:a+r]==z
# At t=0 take four fixed points and a cycle of length four.
j,u=sep([(0,i) for i in range(8)])
P=roots(u)
T=lift(u,u[:4]+u[5:]+u[4:5])
D=lift(u,u[:5]+u[:4:-1])
I=pol(v)
T2=comp(T,T,P)
assert comp(T2,T2,P)==I and T2!=I
assert comp(D,D,P)==I and comp(comp(D,T,P),D,P)==comp(T,T2,P)
# At s=0 two roots per dimension with the same target; swap by opposition.
rows=list(product(range(4),range(2)))
l,w=sep(rows)
Q=roots(w)
R=lift(w,[r for r,b in rows])
U=lift(w,[u[r] for r,b in rows])
A=lift(w,[w[2*r+1-b] for r,b in rows])
assert comp(A,A,Q)==I and comp(R,A,Q)==R and comp(U,A,Q)==comp(D,U,Q)
for r,y in product(range(4),u):
    H=Q.gcd(R-r).gcd(U-y)
    assert H==roots(w[2*r:2*r+2]) if u[r]==y else H==pol(1)
    E=lift(w,[int(r==a and u[a]==y) for a,b in rows])
    assert (E*E-E).rem(Q).is_zero and (E-1).gcd(Q)==H
print(j,l,P.degree(),Q.degree(),"24 prefix lengths, 32 gcd and idempotent tests")
PY
```

```text
1 4 8 8 24 prefix lengths, 32 gcd and idempotent tests
```
