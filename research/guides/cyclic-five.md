# 対称化できる一辺と位数 5 の自己同型

二つの四次元文字空間の間に同定を指定せず、一次独立な六関係を入力する。標数零の代数閉包上で対称化でき、射影安定群が有限で位数が 5 で割れる標準 AS 辺を[全母数で分類](../../sections/cyclic_five_classes.tex)した。判定には AS 性も点対の選択も仮定しない。出力が `false` のときはこの条件を満たさない。他の AS 辺については[一般の補完](edge-completion.md)を使う。

入力は `rows` に有理数の 6 行 16 列を入れた JSON とする。分数は文字列、列は左の文字ごとに右の四文字を並べる。Python、SymPy、python-flint、PATH 上の Singular を用いる。消去に要する時間は基底に依存する。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from sympy import Rational, eye, kronecker_product
from verify_cyclic_five_double_point_as import relations
from verify_edge_transport import single_site
g = eye(4)
g[0, 1] = 2
r = relations(Rational(5, 7))*kronecker_product(g, eye(4)).T
for name, a in [('edge', r), ('zero', single_site()), ('outside', relations(1))]:
    rows = [[str(c) for c in row] for row in a.tolist()]
    (pathlib.Path(sys.argv[1])/name).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/cyclic_five.py "$work/edge"
python3 computations/cyclic_five.py "$work/zero"
python3 computations/cyclic_five.py "$work/outside"
```

最初の二入力では母数 5/7 と 0、射影群の位数 20 と 5 が戻る。最後は共通零点がある母数 1 で除外される。母数が有理数であることは、有理数上の同型の存在までは意味しない。具体的な同型と最小定義体には[有限射影同型の計算](edge-etale.md)を使う。

| 母数 | 射影群 | 通常表示の同型類数 | 点対の局所長 | 窓 |
| --- | --- | ---: | --- | --- |
| 0 | 巡回群 C5 | 5 | 20 が 1 個 | 厳密半安定 |
| −4 | アフィン群 C5 ⋊ C4 | 5 | 2 が 10 個 | 安定 |
| 16 と −16/9 | 対称群 S5 | 7 | 1 が 20 個 | 安定 |
| 他の有限値で 1 を除く | アフィン群 C5 ⋊ C4 | 5 | 1 が 20 個 | 安定 |

全て最小周期 1 で成分 B だけに属する。`linear_lift` は標準代表の自己同型群から射影群への全射が代数閉包上で群として分裂するかを表し、−16/9 でのみ偽である。十点の配置と線型変換の恒等式は次で検算する。`--recognize` では二つの例外値を含む母数と別々に基底を変えた入力から、位数 5 の元を全て集めて同時に母数を復元する。

```sh
python3 computations/verify_cyclic_five_double_point_as.py
python3 computations/verify_cyclic_five_classes.py --recognize
python3 -m unittest discover -s tests -p 'test_cyclic_five.py'
```

[位数7と8の検算](symmetric-high-orders.md)では、ここで得た位数5の全ての型についても通常表示の中山位数を調べる。
