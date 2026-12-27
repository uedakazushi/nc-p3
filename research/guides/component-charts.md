# 二切断の六つの有理横断族

[原稿](../../sections/local_component_test.tex)の `thm:six-rational-transversals` と `cor:six-edge-parametrizations` を検算する。
`requirements-symbolic.txt` の依存を使い、リポジトリ直下で実行する。

```sh
python3 computations/component_charts.py
```

列は順に符号、二切断の射影接次元、四位置の射影軌道次元、一辺での二位置軌道次元、族の変数を加えた微分の階数、四次最大小行列式による商の次数6での次元、一辺の Plücker 多項式の次数上界である。

```text
L 60 57 27 30 34 20
Q 62 59 29 32 31 18
N 62 60 30 32 28 16
P 67 60 30 37 26 15
S 63 57 27 33 38 14
E 59 59 29 29 34 12
```

`L,Q,N,P,S,E` の順に四面体型、二次錐型、Sklyanin型、三次曲面鉛筆型、平面七点型、例外型である。
巡回符号は母数を残して有理関数の恒等式として確認し、`P` は全三次単項式にも広げる。
基点で三次小行列式の係数階数20と表の六次の次元を使い、正次元の全次数判定と照合する。接次元は左右の核から得る二組の法式を使う。
`Q` と `N` は接次元が等しい。両成分の分離には基点での四位置軌道次元の差に加え、`Q` の族全体での一次元安定群を用いる。

## 同型、周期と行列の取得

`python3 computations/component_charts.py --sample Q` で [周期・同型判定](indexed-comparison.md) に入力できる256成分の原始整数列を標準出力に得る。次の検算は六基点の周期と全15組を比較する。

```sh
PYTHONPATH=computations python3 - <<'PY'
from itertools import combinations
from component_charts import edge_chart, six_charts
from indexed_comparison import ASWindow
points = []
for c in six_charts():
    variables, matrix = edge_chart(c)
    assert matrix.shape == (16, 6)
    w = ASWindow(c.point())
    points.append(w)
    print(c.name, len(variables), w.orbit_dimension)
    assert w.minimum_period() == 1
assert len(points) == 6
assert all(not p.isomorphic(q) for p, q in combinations(points, 2))
PY
```

`edge_chart` は母数と二位置の枠の可変成分をこの順に返す。枠の母数は単位行列との差である。基点で消えない列分母を払った行列の六行小行列式を使う。任意の AS 点の成分所属には、入力辺の Plücker 座標を像閉包の式に代入する。斉次核は、全小行列式に共通の独立変数を掛けてから各座標と等置し、変数を消去しても得られる。境界点での逆像の存在を要求しない。この計算は表示と基点の微分を再現し、所属式を全展開するものではない。
