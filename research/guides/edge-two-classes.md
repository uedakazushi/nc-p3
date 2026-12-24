# 周期2構造の同型類と通常表示の二乗

[本文](../../sections/edge_two_classes.tex)では一つの辺から[通常表示の同型類](edge-classes.md)と[周期2表示](edge-opposite.md)の同型類を求め、前者から後者への写像を計算する。
周期2には周期1の繰り返しも含める。二つの六平面を入れ替えると同型な周期2構造にも、平方根のないものがある。

## 実行

入力は[添字保持比較](edge-comparison.md)と同じ。SymPy、python-flint、NumPy、Singular を用いる。
節点四次と四角形で比較する。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
from pathlib import Path
from sympy import Integer
import json, sys
from verify_nodal_quartic_orbits import frame
from verify_edge_adjoint import polygon
for name, r in [('n', frame(Integer(2), 0, 0)), ('p', polygon(4, None, 8))]:
    rows = [[str(c) for c in row] for row in r.tolist()]
    (Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py "$work/n.json" --two-classes > "$work/n.out"
python3 computations/edge_comparison.py "$work/p.json" --two-classes > "$work/p.out"
python3 - "$work" <<'PY'
from pathlib import Path
import json, sys
for name, n, sizes in [('n', 4, [0, 0, 2, 2]), ('p', 8, [0]*6+[2, 2])]:
    row = json.loads((Path(sys.argv[1])/(name+'.out')).read_text())
    a = row['two_classes']
    assert a['graded']['count'] == 4 and a['periodic']['count'] == n
    deg = [r['degree'] for r in a['periodic']['families']]
    fixed = sum(x*d for x, d in zip(a['rotation']['fixed'], deg, strict=True))
    assert fixed == 4
    sq = a['square']
    assert sorted(s for s, d in zip(sq['fiber_sizes'], deg, strict=True) for _ in range(d)) == sizes
    if name == 'n':
        marked = [(len(r['factor'])-1, r['count'], r['minimum_degree'])
                  for r in sq['marked_fibers']]
        assert sorted(marked) == [(2, 0, None), (2, 2, 2)]
    print(name, n, fixed, sizes)
PY
python3 computations/verify_edge_two_classes.py
python3 -m unittest discover -s tests -p test_edge_two_classes.py
```

## 読み方

`--two-classes` では一つの辺について `neighbor_maps` と `opposite_maps` も出力する。
`--neighbor-maps 3` を併用した場合、逆写像で一移動へ戻す。
周期2の枠付き解が正次元なら `two_classes` は `null`。それ以外では次の項目を読む。

- `graded` と `periodic` は順に周期1と周期2の同型類で、形式は `--graded-classes` と同じ。解がなければ `count` は0で `families` は空。周期1が空なら以下の二つの写像は `null` である。
- `rotation` は周期2の同型類の入れ替え。`fixed` は各既約因子について全ての幾何点が固定されるかを示す。同じ因子の二根を交換する場合も偽になる。
- `square` は通常表示を繰り返す写像。`fiber_sizes` は周期2側の各因子の一つの根に対する、幾何的な同型類の逆像の個数である。`marked_fibers` は商を取る前の情報で、`opposite_maps.polynomial` の各既約因子 `factor` に対し、その一根を固定した平方根の個数 `count`、この根の剰余体上で必要な最小拡大次数 `minimum_degree` と対応する `neighbor_maps` 側の因子 `source_factors` を返す。空なら最小次数は `null`。

両写像は同じ出力の類の座標に作用する。係数は定数項からで、`numerator` を `denominator` で割る。`target_families` は定義域の各因子に対する像の因子の番号で0から始まる。
計算に選ぶ素数などで座標が変わり得るので、別の出力の座標を代入しない。
`python3 computations/verify_edge_two_classes.py --large` ではさらに二つの対称群の例で120置換の作用から直接求めた結果を照合する。
