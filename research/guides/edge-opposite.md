# 二移動の全同型と周期2表示

[本文](../../sections/edge_opposite.tex)の入力は[添字保持比較](edge-comparison.md)と同じ順序付き二位置の六関係である。
この二位置を1と2に置き、相手の位置3と0へ移す。
二移動を加えると、[移動量の判定](edge-shifts.md)、[添字保持の全同型](edge-etale.md)、[奇数移動](edge-odd.md)と合わせて有限安定群で全ての移動量の写像と剰余体を回収できる。

## 実行

SymPy、python-flint、NumPy、Singular を用いる。
一入力のときは同じ辺の二移動と比較する。`--two-lifts` は `--opposite-maps` の情報も出す。
一つ目の例は節点四次、二つ目は有理数体への[補完の降下](edge-outer.md)が素数3で妨げられる辺、三つ目は起点の異なる二つの入力である。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
from pathlib import Path
from sympy import Integer
import json, sys
from verify_edge_outer import real_split
from verify_edge_shifts import walsh_edges
from verify_edge_spectrum import twist
from verify_nodal_quartic_orbits import frame
for name, r in [('n', frame(Integer(2), 0, 0)), ('w', real_split()[0]),
                ('a', twist(30, 210)), ('b', list(walsh_edges())[2])]:
    rows = [[str(c) for c in row] for row in r.tolist()]
    (Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py "$work/n.json" --two-lifts --period-degrees > "$work/n.out"
python3 computations/edge_comparison.py "$work/w.json" --two-lifts --period-degrees > "$work/w.out"
python3 computations/edge_comparison.py "$work/a.json" "$work/b.json" --opposite-maps --up-to-shift > "$work/ab.out"
python3 - "$work" <<'PY'
from pathlib import Path
from flint import fmpq, fmpq_poly
import json, sys
def read(name):
    return json.loads((Path(sys.argv[1])/(name+'.out')).read_text())
def factors(a):
    q = fmpq_poly(list(map(fmpq, a['opposite_maps']['polynomial'])))
    assert q.degree() == a['opposite_maps']['count'] and q.gcd(q.derivative()) == 1
    return sorted(p.degree() for p, _ in q.factor()[1])
for name, degrees, sizes in [('n', [4,2,1], [2,2]), ('w', [None,2,2], [2]*8)]:
    a = read(name)
    assert a['period_degrees'] == degrees and factors(a) == sizes
    assert len(a['second_relations']) == 6 and all(len(v) == 16 for v in a['second_relations'])
    print(name, degrees, sizes)
a = read('ab')
assert a['matching_shifts'] == [2] and factors(a) == [4]
assert len(a['opposite_maps']['images']) == len(a['opposite_maps']['basis']) == 16
print('Two inputs', a['matching_shifts'], factors(a))
PY
python3 computations/verify_edge_opposite.py
python3 -m unittest discover -s tests -p test_edge_opposite.py
```

## 読み方

各行列は行優先、多項式の有理係数は定数項から並ぶ。
`opposite_maps` の `count` が0なら解なし、`opposite_maps` 自体が `null` なら正次元である。
`polynomial` の根 z ごとに射影対が一つあり、剰余体は ℚ(z)。
`target_edge` は補完の辺30で、係数は `modulus` の根 b の多項式である。

- `matrix` があれば z を代入したものが第一行列 g になる。`model` が `alternating` のときは対称化による二枠の交互表示を選んでおり、辺30は入力辺と同じである。
- `basis` と `images` のときは、前者に b、後者に z を代入し、各行を四行四列の行列 D、A として Dg = gA を同時に解く。解の直線は一意である。外側の枠を実際に選ぶために用いた b は剰余体の生成元に加えない。第二行列はどちらの場合も g を固定して六関係の像が `target_edge` に入る線型条件で求める。
- `second_relations` は z のみからなる。入力と交互に繰り返す六平面で、位置2、1の順に読む。入力二枠を保つ。幾何的に周期1のときにも使える。空の場合は空配列、正次元なら `null` となる。
- `period_degrees` は有限安定群について、入力二枠を保ち周期がそれぞれ1、2、4を割る表示の最小拡大次数である。該当する周期がなければその成分は `null`。正次元の安定群では配列自体を `null` とする。`minimum_period` は代数閉包での最小周期である。

検算コードは四次体が補完体を含む場合と交わりが有理数体の場合に、元の四切断に戻して四つの解を調べる。
二つの非分裂例では各二次因子の両根で上の線型条件を解き、実際の第二の六関係を照合する。
