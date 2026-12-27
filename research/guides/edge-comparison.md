# 印なしの二辺を比較する

[一辺からの補完](edge-completion.md)を各入力に一度行う。[原稿](../../sections/edge_corner.tex)の通り、補完の体が違っても入力二位置の比較には有理数だけを使える。添字を保つ同型と最小周期は代数閉包上で調べる。

SymPy と python-flint、一般の消去には PATH 上の Singular を使う。次の有限例では NumPy を使うと[素点でのAS認証](finite-completion.md)ができる。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_comparison import two_fields, nodal, columns, anisotropic
r, s, _, _ = two_fields()
for k, v in [('a', r), ('b', s), ('n', columns(nodal(-2).columnspace()).T), ('q', anisotropic())]:
    rows = [[str(c) for c in row] for row in v.tolist()]
    (pathlib.Path(sys.argv[1])/(k+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py "$work/a.json" "$work/b.json"
python3 computations/edge_comparison.py "$work/a.json" "$work/n.json"
for k in q n a b
do
  python3 computations/edge_comparison.py "$work/$k.json"
done
```

* 二入力では `indexed_isomorphic` が順に真、偽。`a` と `b` は入力の両位置で枠を変えている。添字の移動は許さない。
* 一入力では `minimum_period` が順に 1、2、4、4。復元した窓の一移動、二移動との比較にはその窓の係数体を使う。
* `completion_degree` または `completion_degrees` は各補完に使った体の次数で、最小次数を示さない。`--exact` は補完の素数による近道を省く。補完のない入力は同型比較の範囲外としてエラーになる。

```sh
PYTHONPATH=computations python3 - <<'PY'
from verify_edge_comparison import Edge, two_fields, walsh_maps
r, s, a, b = two_fields()
p, q = Edge(r), Edge(s)
pairs = walsh_maps(p, q)
assert (a, b) in pairs
print(p.field.q, q.field.q, len(pairs))
PY
python3 computations/verify_edge_comparison.py
python3 -m unittest discover -s tests -p 'test_edge_comparison.py'
```

二次体はそれぞれ 30 と 210 の平方根で得る。絡み合いの空間は両位置で四次元である。基底係数の積の線型関係を取り、残る四次元で二つの評価を使う。相異なる四固有値に対応する四直線が全て階数一となり、入力二位置での射影同型を尽くす。

[全ての射影同型と係数体](edge-etale.md)を求めるには同じ入力に `--maps` を付ける。有限安定群の全域で実行できる。[単射な評価](edge-spectrum.md)があれば線型計算を使う。

一般の比較では二枠の軌道次元と部分跡を使い、片方の枠を固定できれば他方を線型に求める。四次不変式が消えるときも一辺の六十式を使える。最終的な消去は両方の行列式を1としたイデアルの単位判定で、計算量は入力に依存する。独立の検算では、行列環の一方の同型を固定したときの線型系も作り、階数255で唯一の共役を得る場合と階数256で同型がない場合を検査する。

二入力に `--up-to-shift` を付けると[起点を変えた比較](edge-shifts.md)も行う。二捩れ点付き楕円四次型での圏同値への適用条件と、整節点四次で有理数上の周期が変わる場合は同ガイドを参照。
