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
