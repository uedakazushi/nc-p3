# 起点を移して一辺を比較する

[主稿の判定と定義体](../../sections/edge_shifts.tex)に沿って、二つの[印のない辺](edge-comparison.md)を独立に AS 補完する。入力は有理数体上の階数 6 の 6 行 16 列。どちらの起点をどちらへ合わせたかを区別する。

## 幾何学的な比較

SymPy、python-flint、PATH 上の Singular を用いる。Walsh 例の素点での認証には NumPy を使う。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_shifts import changed, nodal_edges, walsh_edges
a, b, _, _, c = nodal_edges()
w, v, _, _ = walsh_edges()
for name, m in [('a', a), ('b', changed(b)), ('c', c), ('w', w), ('v', v)]:
    rows = [[str(x) for x in row] for row in m.tolist()]
    (pathlib.Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py --up-to-shift --maps "$work/a.json" "$work/b.json"
python3 computations/edge_comparison.py --up-to-shift "$work/a.json" "$work/c.json"
python3 computations/edge_comparison.py --up-to-shift "$work/w.json" "$work/v.json"
python3 computations/edge_comparison.py --up-to-shift "$work/v.json" "$work/w.json"
```

* `matching_shifts` は最初の入力の位置 i を第二入力の位置 i+j に対応させられる j を法 4 で列挙する。順に `[1, 3]`, `[]`, `[3]`, `[1]`。Python では `Edge(a).matching_shifts(Edge(b))` で得る。入力を逆にすると符号が反転する。
* `indexed_isomorphic` と `--maps` の `projective_maps` は従来通り j が 0 の場合に限る。最初の例では添字保持同型がないので個数は 0 だが、`isomorphic_up_to_shift` は真である。
* 一致する移動量があれば、その個数は 4 を共通最小周期で割った値である。空なら両者の周期の一致については何も言えない。比較では各補完から元の二位置に戻る部分跡を使い、移動後の消去は二つの補完体のうち次数が小さい方で行う。

両方が二捩れ点付き楕円四次型の AS 点なら、[独立稿](../../papers/elliptic-equivalences.tex)の `th:negative` により、複素数に移した無標識の複素線形アーベル圏の同値は `matching_shifts` が空でないことと同値である。この適用では二捩れ点付き楕円四次型への所属を別に確認する。最初の二例では[整節点四次の定理](../../sections/nodal_quartic_orbits.tex)が所属を与える。Walsh の比較例にはこの圏同値判定を適用していない。

同じ独立稿の `th:negative-stack` での整数 n は n ≡ −j (mod 4) を満たす。起点を固定した射影自己同型が r 個なら、巡回群の商での射の数は r と `matching_shifts` の長さの積である。整数の商ではさらに各射につき n を選ぶ。最初の節点四次の例では r は 2、巡回群の商の射は 4 個である。

## 整節点四次の二枝を座標で指定できる場合

[三母数の表示](../../sections/nodal_quartic_orbits.tex)を用いる。有理数 D, b, c は D が 0, 1 以外で bc ≠ D² を満たすものとする。第 2 組 E, B, C は省略可能で、省略すると同一窓を比較する。こちらの計算は SymPy だけで行える。

```sh
python3 computations/nodal_shifts.py 4 1 3 4 6 1/2
python3 computations/nodal_shifts.py 4 0 0
python3 computations/nodal_shifts.py -1 2 -2
python3 computations/verify_nodal_shifts.py
```

`rational_shifts` は有理数上で同型がある移動量だけを列挙する。各 `chart` の `branches` は枝を個別に保つか交換するかを表す。`polynomial` の各根 z が一つの射影同型であり、`field_factors` の各既約因子がその剰余体を与える。`nodal_shifts.matrices(D,E,j,reverse,z)` は生成元に作用する二行列を返す。`reverse` は枝を交換する行で真にする。

最初の例は二つの二次式 z²−2, z²−8 となり、有理数上の同型はどの移動にもない。次の例で `minimum_period` は 1、`rational_period` は 2。最後では反転が有理数上の二移動を与える。記号検算は全ての移動量と両方の枝について、四次式を法としてテンソル切断の全列を六関係と照合する。

```sh
python3 computations/verify_edge_shifts.py
python3 -m unittest discover -s tests -p 'test_edge_shifts.py'
```

印のない二入力の比較では、枠を変えた節点四次の周期 1 と 2、部分跡がスカラーになる零対、及び Walsh の周期 4 を調べる。片側を対角行列に制限する検査は、解が得られたときだけ採用する。

[奇数移動の全同型と通常表示の六関係](edge-odd.md)では、各移動量 1, 3 に対する有限個の解と剰余体を求める。[反対の辺と周期2表示](edge-opposite.md)では移動量 2 を扱う。
