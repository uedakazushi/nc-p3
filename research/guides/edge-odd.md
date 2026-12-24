# 奇数移動の全射影同型と通常表示の六関係

[起点の比較](edge-shifts.md)での移動量 1, 3 について、入力の二位置の間に残る一行列から全体を復元できる。[証明](../../sections/edge_odd.tex)は安定群が有限ならこの行列だけで定義体と個々の同型を回収できることを示す。以下は有理数体上の階数 6 の 6 行 16 列の入力に対する計算で、SymPy と python-flint、PATH 上の Singular を使う。Walsh 例には NumPy も用いる。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_shifts import nodal_edges, walsh_edges
from verify_edge_spectrum import twist
a, b, f, *_ = nodal_edges()
_, w, *_ = walsh_edges()
for name, m in [('a', a), ('b', b), ('f', f), ('v', twist(30, 210)), ('w', w)]:
    rows = [[str(x) for x in row] for row in m.tolist()]
    (pathlib.Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py --neighbor-maps 1 "$work/a.json" "$work/b.json"
python3 computations/edge_comparison.py --neighbor-maps 3 "$work/v.json" "$work/w.json"
python3 computations/edge_comparison.py --graded-lifts "$work/f.json" > "$work/lifts.json"
python3 - "$work/lifts.json" <<'PY'
import json, pathlib, sys
out = json.loads(pathlib.Path(sys.argv[1]).read_text())
assert out['minimum_period'] == 1
assert out['neighbor_maps']['count'] == 2
rows = out['graded_relations']
assert len(rows) == 6 and all(len(row) == 16 for row in rows)
assert all(len(x) == 2 for row in rows for x in row)
print('Ordinary lift polynomial', out['neighbor_maps']['polynomial'])
PY
```

* `--neighbor-maps 1` 比較元の位置 1 から比較先の位置 2 への同型を与える。最初の例は添字を保つと一致せず、移動量 1 で二つの同型があり、剰余体は 2 の平方根による二次体である。
* `--neighbor-maps 3` 比較元の位置 2 から比較先の位置 1 への同型を与える。上の Walsh 例では四つの同型が一つの四次体の共役になる。補完に使った二次体はこの四次体に含まれる。入力を逆にして移動量を 1 にすれば逆行列の集合が得られる。
* 二入力で既存の `indexed_isomorphic` や `--maps` は移動なしの場合を表示する。`neighbor_maps` に入るのは指定した移動の結果で、一入力なら相手は自分自身である。
* `neighbor_maps.polynomial` は定数項からの係数列、`matrix` は行優先の 16 成分で各成分は同じ順の係数列である。同じ根で評価した射影行列が一つの同型を指定する。`count` は根の個数で、解なしなら 0。解があり正次元なら `neighbor_maps` 全体が `null` になる。

`--graded-lifts` は一入力で使う。移動量は既定で 1、3 を指定すればその逆を一移動とする。各根の一移動を U とし、`graded_relations` の 6 行 16 列の各係数列を同じ根で評価すると、第二因子に U の逆を作用させた通常の六関係を得る。添字保持類が同じになる全ての通常表示が得られる。このリストは一移動の選択を保つ。通常の graded 同型ではさらに、元の辺の自己同型対 (g,h) による U ↦ h U g⁻¹ の作用で割る。

一移動の入力行列を一つ有理数上で取れることは、有理数上の通常表示と、入力辺からその辺への有理数上の二枠の同定が同時にある条件である。[通常同型類と剰余体](edge-classes.md)で、同型類の Galois 作用と枠付き表示の体を区別して求める。

```sh
python3 computations/verify_edge_odd.py
python3 -m unittest discover -s tests -p 'test_edge_odd.py'
```

検算では節点での二つの枝の作用、Walsh の両向きの有理行列と二種類の四次体、対称な例での一次因子と四次因子、正次元の安定群を調べる。通常表示を作る例では、元の六関係との一致、両方向での平方根の条件、三次の関係行列の階数 44 も検査する。
