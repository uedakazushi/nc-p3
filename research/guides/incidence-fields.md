# 所属集合と最小周期を指定した有理点

[全交叉の検算](incidence.md)と[一般周期](incidence-generic-periods.md)の層を使う。
[本節](../../sections/incidence_fields.tex)では他成分に入らないことを要求する。
周期は代数閉包上で計算する。個々の同型類の定義体や周期構造の降下は別問題である。

```sh
python3 computations/verify_incidence_fields.py
```

SymPy と python-flint を使う。各表示は所属、最小周期、16 行 16 列の有理行列を返す。
行と列はそれぞれ最初の二文字、最後の二文字の辞書順である。

- `finite` は B, W, BW の各周期 1, 2。有限辺の所属判定を全例に適用する。
  B の周期 1 は巡回五次の s = 2。周期 2 は[一方向](single-direction.md)の自由係数を
  (1,0,0,0,0,0,0) とする。W の周期 1 は[巡回表示](sixth-diagonal.md)の第三例、
  周期 2 は[二方向](two-base-directions.md)で r = 1、自由係数を (1,1,0,0,0,0,0) とする。
  BW は二束の積を鉛筆で割り、六関係から四次交叉を計算する。周期の差は本文の分岐計算による。
- `negative` は C と CW の四例。負交換表示の正則条件、交叉式、最小周期と安定群の条件を点検する。
  本文では閉軌道で安定群が位数 4 であることから B と Q を除く。
- `septic_and_split` は D の両周期、DM, MT, M と T の両周期。D の二例で接次元 65、軌道次元 60 を確かめる。
  Bell の該当表示には[分離形](../../sections/split_representatives.tex)の分類を用いる。

後二群について有限辺の認識器には `as_only=True` を指定する。正次元の辺を持つ場合は点対応から AS 性を検算する。
十七例の列挙と、各単独成分で一般周期を持つ有理点の稠密性の証明を合わせて、
単独所属二十三組、DM と MT、BW と CW の両周期を扱う。

## 六多項式成分にまたがる三十二個の表示

[六関係の生成](../../computations/incidence_charts.py)で四文字は t,x,y,z の順とする。
[検算](../../computations/verify_incidence_charts.py)は交叉表から該当する三十二個を選び、
各行で三次・四次交叉の次元とAS性、中央表示では三関係の評価行列の二次小行列式も確認する。
出力の数値は二枠の階数、独立な母数を加えた階数、それに30を加えた四窓の次元。
末尾は有効な母数で、空ならその軌道の閉包が全体となる。

```sh
python3 computations/verify_incidence_charts.py
```

`polynomial()` の各表示は辞書 `base` の点で微分を取る。
`transverse` は二枠の後に追加した微分列から独立なものを選び、残りの変数を固定する。
`edge_chart` で選んだ二枠を掛けると一辺の像を同次元の空間から支配できる。
たとえば QP では二次式の初めの十係数のうち t の平方と y の平方の係数を動かす。

```sh
PYTHONPATH=computations python3 - <<'PY'
from component_charts import edge_chart
from incidence_charts import polynomial, transverse, window
qp = transverse(next(row for row in polynomial() if row.name == 'QP'))
variables, edge = edge_chart(qp)
w = window(qp.relations.subs(qp.base))
assert [str(i) for i in qp.base] == ['v0', 'v7']
assert len(variables) == 31 and edge.shape == (16, 6) and w.rank() == 6
print(qp.name, qp.base, len(variables), w.shape)
PY
```

ここで `edge` は変数付き、`w` は元の六関係を指定値に取った通常表示の四窓である。
`Z` は多項式窓上の QNP、`low` は六重交叉の第二軌道の閉包である。
`R`, `T`, `K` は各々 QE, QSE, LQSE からの三つの既約部分を添字で区別する。
同じ所属の真に小さい閉集合も除く。一般点での所属は本文の証明による。
正次元の母数空間で選んだ微分の計算点そのものには、さらに他の成分が通り得る。

## 残る十一交叉と最小定義体

同じ検算の後半で `remaining()` の十一行と表の差集合を照合する。
二中心印で原始四乗根を消す変換、三つの純立方の係数を区別した四次不変式、
BCW の巡回四窓を変数を残して確認する。PB, PW は中央表示の三関係の評価も検算する。
最後の四行の先頭二数は、体がそれぞれ −1, −3 の平方根を含むとき 1 とする。
続く四数は、体上の点を持つ幾何学的な所属集合、その最小周期付きの組、
反復交叉の最小元、その最小周期付きの組の個数である。

たとえば BCW は比を決める有理数 k を 2/3 とする。四つの位置の枠を揃えたまま
下の呼び出しで六関係と 256 係数を取り出せる。

```sh
PYTHONPATH=computations python3 - <<'PY'
from incidence_charts import remaining, window
from indexed_comparison import rotate
family = next(h for h in remaining() if h.name == 'BCW')
r = family.relations.subs(family.base)
w = window(r)
assert tuple(w) == rotate(tuple(w), 1)
print('BCW', r.shape, w.rank(), sum(bool(c) for c in w))
PY
```

この出力は `BCW (16, 6) 6 64`。四窓の定義体に関する結論では周期を幾何学的に測る。
既に指定した四窓の一移動を同じ体に降ろす問題については[奇数移動](edge-odd.md)を参照する。

## 負交換の二平面から通常六関係へ

$z,p,q,t$ の順で第一平面を指定する。`second=True` は同じ点を第二平面に移す。
`lift_data` の返す平方類の代表を $\delta$ とすると、四つの通常同型類の各々の
最小実現体は $\mathbb Q(\sqrt\delta)$。両平面を含めた計八例と有理式の恒等式を調べる。

```sh
python3 computations/verify_incidence_lifts.py
```

`quadric` は二捩れ点付き楕円四次型の因子で平方類を指定した二次曲面から、
`conic` は 30節点四次三様体型と共通の通常部分で二次曲線から母数を作る。
両関数は有理写像の値と $\delta=\eta X^2$ の $X$ を返す。
開条件の検査は `plane` と `lift_data` を通して行う。計算には整数と有理数を使う。
以下は二次曲線の点 $(1,1)$、傾き $2/3$、母数 $n=5/3$ による例である。

```sh
PYTHONPATH=computations python3 - <<'PY'
from sympy import Rational
from incidence_lifts import conic, lift_data, ordinary, plane
from incidence_charts import window
coords, x = conic(1, (1, 1), Rational(2, 3), Rational(5, 3))
values = plane(*coords)
delta, maps = lift_data(values)
assert delta == x*x == Rational(1, 25)
for bits, shift, edge in ordinary(values):
    assert all(c.is_Rational for c in edge)
    print(bits, edge.shape, window(edge).rank())
PY
```

各行の後二項は `(16, 6) 6`。行は16個の二文字語、列は六関係である。
平方類が自明でないときも `ordinary` は同じ形の二次体上の行列を返す。
`window` は有理係数用なのでその場合には適用しない。
ここでの二平方の和の制約は交換座標を有理数上に取ったときの結論である。

## 最小移動も同じ体で指定する

最初の二つの行列で、第一辺を指定周期だけ先の辺に送ることを検算する。
AS窓に関する一辺からの一意延長を用いている。`is_shift` 自体はAS性の検査を含まない。

```sh
python3 computations/verify_incidence_shifts.py
```

全七十二組を、明示した十八例、前出の四十三族、残る十一の標準表示に分ける。
十八例では六関係の張る空間もAS性も検査する。他のケースの所属と周期は
主稿 `sections/incidence_lifts.tex` とそこで引用した定理を参照する。
最後の四行は $-1,-3$ の平方根があるかに応じた閉点の最少個数と最小総次数を示す。

```sh
PYTHONPATH=computations python3 - <<'PY'
from sympy import eye
from incidence_charts import window
from incidence_shifts import extra_matrix, is_shift, mixed
from split_representatives import representative

for q in (1, -1, 2):
    edge = mixed(q)
    print(q, edge.shape, is_shift(window(edge), 1, eye(4), eye(4)))
w = representative('extra', 2, window=True)
print('extra', is_shift(w, 2, eye(4), extra_matrix(2)))
PY
```

三つの `q` は順に七次と調和六直線型の交点、調和六直線型と複比六直線型の交点、
調和六直線型だけの点を与える。`extra_matrix` は複比六直線型での二移動の第二行列である。
四つの判定は全て `True` になる。この存在命題では最小移動を持つ代表を選んでいる。
他の基礎体上の表示を指定した場合には、移動に拡大体を要することがある。
