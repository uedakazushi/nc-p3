# 有限安定群の通常同型類と剰余体

[一移動のリスト](edge-odd.md)を入力の二枠の射影自己同型対 (g,h) の作用 U ↦ h U g⁻¹ で割る。[本文](../../sections/edge_classes.tex)で、安定群が有限なら通常の graded 同型類と各類の剰余体を有理数上で求められることを示す。三移動で計算するときはその逆を U とする。

SymPy、python-flint と PATH 上の Singular を用いる。入力は [添字保持の比較](edge-etale.md) と同じ有理係数の 6 行 16 列。認識を通過した一辺を一つ与える。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_etale import relations
from verify_edge_shifts import changed, nodal_edges
r, _, s, *_ = nodal_edges()
for name, m in [('a', relations(-4)), ('b', changed(s)), ('c', r)]:
    rows = [[str(x) for x in row] for row in m.tolist()]
    (pathlib.Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py --graded-classes --graded-lifts --maps "$work/a.json" > "$work/affine.json"
python3 computations/edge_comparison.py --graded-classes --neighbor-maps 3 "$work/b.json" > "$work/nodal.json"
python3 computations/edge_comparison.py --graded-classes "$work/c.json" > "$work/empty.json"
python3 - "$work" <<'PY'
import json, pathlib, sys
def read(name):
    return json.loads((pathlib.Path(sys.argv[1])/(name+'.json')).read_text())
a = read('affine')
assert a['projective_maps']['count'] == a['neighbor_maps']['count'] == 20
assert len(a['graded_relations']) == 6
r = a['graded_classes']
assert r['count'] == 5 and len(r['families']) == 5
degrees = sorted(x['minimum_lift_degree'] for x in r['families'])
assert degrees == [1,4,5,5,5]
print('Affine marked degrees', degrees)
b = read('nodal')
assert b['neighbor_maps']['shift'] == 3
f, = b['graded_classes']['families']
assert (f['degree'],f['orbit_size'],f['minimum_lift_degree']) == (2,1,1)
print('Nodal class polynomial', f['polynomial'])
assert read('empty')['graded_classes'] == dict(count=0, families=[])
PY
```

## 出力の読み方

* `neighbor_maps` が枠付き表示を与える。補完した窓と通常表示の間で、入力二位置の同定を射影的に保っている。同時に `--graded-lifts` を指定すると各根で通常の六関係も得る。
* `graded_classes.count` は代数閉包上の同型類の総数。一移動がなければ 0。一移動が存在して安定群が正次元なら `graded_classes` は `null` であり、この計算では商を列挙しない。
* `families` の各項が同型類の一つの Galois 軌道である。各項の `polynomial` はモニック既約で、一根が一つの通常同型類を指定する。`degree` はその類の剰余次数であり、これらの和が総数となる。`orbit_size` は一類あたりの枠付き表示の数、`stabilizer` はその射影 graded 自己同型群の位数である。
* `lift_factors` はその項に写る一移動の既約因子を列挙する。各因子の次数を `degree` で割ると、類の剰余体から枠付き表示の剰余体への拡大次数となる。その最小値が `minimum_lift_degree` である。類が有理でもこの値は 1 を超え得る。入力辺への同定を外した通常代数の降下は別の問題である。
* 各多項式は定数項からの係数列で表す。一移動の根 a に対する同型類は `numerator` と `denominator` を a で評価して得る比である。分母は `neighbor_maps.polynomial` を正の最高次係数の原始整係数に直した多項式の導関数。`split_prime` は全単根と射影行列を保つ素数、`weights` は軌道を分ける冪和の係数列、`lifting_bits` は整数の上界から決めた法のビット長である。分裂素数を見つけるまでの計算時間には一様な実用上の上限を置いていない。

```sh
python3 computations/verify_edge_classes.py --large
python3 -m unittest discover -s tests -p 'test_edge_classes.py'
```

[巡回五次の族](cyclic-five.md)では五乗の母数とそうでない母数で、各類の上の拡大次数が変わる。検算は有理数上でのトレースと、二つの例外で五文字の置換に作用するアフィン群の直接列挙を使う。`--large` を外すと位数 120 の二つの安定群を六関係から解き直す部分だけを省く。通常の検算には位数 21 の群で二次の同型類の上に三次の拡大を要する例も含む。
