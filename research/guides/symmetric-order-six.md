# 対称化できる辺での位数 6

[証明と全通常表示の表](../../sections/symmetric_order_six.tex)は、対称化できる標準 AS 辺で添字保持の射影自己同型群が有限の場合を扱う。[位数 7 と 8 の計算](symmetric-high-orders.md)の指標表に残る二組から三行を得る。点対が有限という仮定は要らない。

`forms(row, t)` は可換二次双対の四式を返す。母数は 1 を除く有限値で、各行にさらに `None` で指定する端点が一つある。端点と 0 は別の添字保持類である。以下で通常表示は通常の graded 同型までの個数を表す。

| 行 | 母数 | 射影群 | 通常表示 | 通過成分 |
| --- | --- | --- | ---: | --- |
| I, II, III | 各端点 | C6 | 6 | I, II は B、III は B と P |
| I | −2 | C2 × S4 | 10 | B |
| I | 16 | S5 | 7 | B |
| II | 32/5 | S5 | 7 | B |
| I, II, III | 各行の残り | C2 × S3 | 6 | I, II は B、III は B と P |

検算には SymPy を使い、全群の計算には python-flint と PATH 上の Singular も使う。

```sh
python3 computations/verify_symmetric_order_six.py --groups
python3 -m unittest discover -s tests -p 'test_symmetric_order_six.py'
```

基本部では指数と共通ブロック、階数 2 以下の二次式、十点の補間と五つの極化値、位数 48 の群の生成関係、五つの一次式の平方差を調べる。`--groups` では三行の母数 1 が全て基点を持つことを確認し、各端点、0 と 2、I の 4, −2, 16、II の −8, 32/5 で[六関係の全自己同型](edge-etale.md)を計算する。

辞書のキーは射影元の位数とその右 twist の線型中山位数、値は元の個数である。通常表示は共役類で数える。位数 120 の群ではそれぞれ位数 5 の 24 元を切り出し、[位数 5 の判定](cyclic-five.md)で母数を復元する。順に −16/9, 16 が得られる。
