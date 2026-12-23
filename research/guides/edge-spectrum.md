# 一辺で全射影同型の定義体を求める

[辺の比較](edge-comparison.md)に `--maps` を加えると、二入力なら添字を保つ全ての射影同型、一入力なら自己同型を調べる。位置ごとの全体倍率を除く。入力は順序付き二位置の六関係で、各行は行優先の16成分である。次の例は SymPy、python-flint、NumPy を用い、消去用の Singular を使わずに計算できる。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_spectrum import twist
for name, r in [('a', twist(1, 1)), ('b', twist(2, 3))]:
    rows = [[str(c) for c in row] for row in r.tolist()]
    (pathlib.Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py "$work/a.json" --maps > "$work/auto.json"
python3 computations/edge_comparison.py "$work/a.json" "$work/b.json" --maps > "$work/iso.json"
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_spectrum import check_pair, twist
def result(name):
    return json.loads((pathlib.Path(sys.argv[1])/(name+'.json')).read_text())
a, b = result('auto'), result('iso')
assert a['minimum_period'] == 4 and b['indexed_isomorphic']
r = twist(1, 1)
f, _, _ = check_pair(r, r, a['projective_maps'])
assert len(f.ground_roots()) == f.degree() == 4
f, g, h = check_pair(r, twist(2, 3), b['projective_maps'])
assert f.degree() == 4 and f.is_irreducible
print(f.as_expr(), g, h, sep='\n')
PY
```

`projective_maps` の読み方は次の通り。

* `count` は代数閉包上の個数。`polynomial` は次数の低い順の有理係数で、その分離多項式の各根が一対の同型に対応する。既約因子の次数がそれぞれの最小定義体の次数である。空なら多項式は定数1となる。
* `left` と `right` はそれぞれ行優先の16成分で、各成分は同じ根の多項式の係数を次数の低い順に並べている。検算では行列式が法多項式と互いに素であることと、二行列のテンソル積で移した六関係が相手の十本の零化式を全て満たすことを確かめる。
* `null` は同型が存在し、同型集合が正次元であることを示す。単射な評価が取れず安定群が有限なら、[有限代数による列挙](edge-etale.md)に移る。

[証明](../../sections/edge_spectrum.tex)の条件は六十式の線型核で片方の評価を単射にできることである。両位置を交換した評価も調べる。単射なら共通不変部分と行列式の安定像を取り、残った同時固有直線だけを一変数で表す。単射性を最初の少数の試行で決められない場合は、不定元の行列で階数を計算する。

```sh
python3 computations/verify_edge_spectrum.py
python3 -m unittest discover -s tests -p 'test_edge_spectrum.py'
```

Walsh 例の四辺を周期4の[中心計算](../../computations/verify_klein_period_four_center.py)の入力と照合する。二つの平方類が共に自明なら四つの有理同型、片方だけが自明なら二つの二次因子、独立なら一つの四次因子となる。対 (30, 210) では比較先の辺に有理な点対が存在し、元の辺との射影同型の定義には4次の体が要る。
