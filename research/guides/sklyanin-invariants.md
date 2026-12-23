# 二つの鉛筆から商座標と周期を求める

[不変式と体上の周期](../../sections/sklyanin_invariants.tex)は、二つの射影を順序付きで扱う。二重次数 (2,2) の行列だけでも、Jacobi 多様体と標点、幾何的な添字保持同型類が求まる。六関係が出発点なら[安定域の認識](sklyanin-edge.md)から実行できる。行列の各変数対は二乗、積、二乗の順に取る。式だけの計算には SymPy、六関係の計算には python-flint も使う。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from sklyanin_invariants import section
from verify_sklyanin_edge import rational_edge
def write(name, key, m):
    data = {key: [[str(c) for c in r] for r in m.tolist()]}
    (pathlib.Path(sys.argv[1]) / (name+'.json')).write_text(json.dumps(data))
write('edge', 'rows', rational_edge())
write('curve', 'equation', section(4, 2, 4))
write('other', 'equation', section(1, 0, 0))
write('twist', 'equation', section(-1, 0, 0))
PY
python3 computations/sklyanin_invariants.py "$work/edge.json" "$work/curve.json" > "$work/first"
python3 computations/sklyanin_invariants.py "$work/curve.json" "$work/other.json" > "$work/second"
python3 computations/sklyanin_invariants.py "$work/other.json" "$work/twist.json" > "$work/third"
python3 - "$work" <<'PY'
import json, pathlib, sys
def read(name):
    return json.loads((pathlib.Path(sys.argv[1])/name).read_text())
f, s, t = map(read, ('first','second','third'))
assert f['geometrically_isomorphic'] and f['rational_marked_jacobian_scales'] == ['-1/2']
assert f['first']['geometric_period'] == 1 and f['first']['rational_period'] == 2
assert not s['geometrically_isomorphic'] and s['first']['j'] == s['second']['j'] == '1728'
assert t['geometrically_isomorphic'] and not t['rational_marked_jacobian_scales']
print(f['first']['geometric_key'], f['first']['rational_period'], t['first']['indexed_projective_order'])
PY
```

[逆向きの計算](sklyanin-model.md)では標点と曲線の係数、または正規化後の商座標から二組の六関係を作れる。

- `geometric_key` は安定商での比較用で、二つの辺が代数閉包上で添字保持同型であることと一致が同値になる。最初と二番目の比較は同じ j 値を使う。
- `rational_marked_jacobian_scales` は原点と標点を保つ有理同型の倍率だけを返す。存在しても、指定された曲線や二つの辺の有理同型には[捩れと偏極の照合](sklyanin-pencils.md)が要る。三番目の組では標点付きの有理同型すら存在しない。
- `rational_period` は有理な辺の最小周期である。曲線だけを与えたときは、それを二射影に持つ有理な辺が存在すれば全てに共通する値である。`geometric_graded_classes` は代数閉包上で通常表示を graded 同型で割った個数である。

```sh
python3 computations/verify_sklyanin_invariants.py
python3 -m unittest discover -s tests -p 'test_sklyanin_invariants.py'
```

独立な九係数で特性多項式と左右の分岐四次式の不変式を照合し、多項式切断で微分の符号を調べる。位数 16、32、48、64 の全場合で枠変更を検算する。三つの局所被覆の特別ファイバーは不変単項式を除いた基底が 2、5、6 本である。[射影商の境界](../../sections/sklyanin_four_compact.tex)では二つのグラフ、その二重化、四本の母線の閉軌道を計算する。これらの特異な方程式は滑らかな場合に限った比較コマンドでは除外される。
