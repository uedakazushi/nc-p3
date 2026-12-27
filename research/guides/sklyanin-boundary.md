# Sklyanin型の有限安定群を持つ節点と尖点

[境界の定理と証明](../../sections/sklyanin_boundary.tex)は、各純平方 AS 商点に有限安定群を持つ軌道が一つずつあることを示す。滑らかな場合には[二射影の復元](sklyanin-invariants.md)を使う。以下は特異な場合に、印のない六関係から所属、幾何的な添字保持同型、有理同型、周期を調べる手順である。所属の入力には AS 性を仮定しない。SymPy と python-flint を使う。

[圏同値の独立稿](../../papers/elliptic-equivalences.tex)の定理 `th:pure` と合わせると、複素数上でこの二種類の入力が与える無標識の線形アーベル圏の同値も `geometric_key` の一致で判定できる。同稿は純平方全域の添字保持分類を用いる。ここでの六平面の判定は同稿の剛性定理を用いない。`rationally_isomorphic` が答えるのは有理数上の添字保持同型である。 ここで扱う節点は点対スキームの接次元が 3 である。同稿第7節で接次元 2 と両枝の保存を課す[二捩れ点付き楕円四次型の節点](../elliptic.md)とは判定の対象が異なる。

```sh
work=$(mktemp -d)
python3 computations/sklyanin_model.py -3 -2 0 > "$work/two"
python3 computations/sklyanin_model.py 0 1 1 > "$work/cusp"
python3 computations/sklyanin_boundary.py --maps "$work/two" > "$work/group"
python3 computations/sklyanin_boundary.py "$work/two" "$work/cusp" > "$work/pair"
python3 - "$work" <<'PY'
import json, pathlib, sys
sys.path.insert(0, 'computations')
from verify_sklyanin_boundary import twisted
folder = pathlib.Path(sys.argv[1])
group, pair = (json.loads((folder/name).read_text()) for name in ('group', 'pair'))
assert group['geometric_key'] == ['node', '-2']
assert len(group['point_maps']) == group['rational_projective_order'] == 4
assert group['geometric_graded_classes'] == 5 and group['rational_graded_classes'] == 4
assert pair['second']['geometric_key'] == ['cusp'] and not pair['geometrically_isomorphic']
for c in (1, -1):
    rows = [[str(x) for x in row] for row in twisted(c, -1).tolist()]
    (folder/str(c)).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/sklyanin_boundary.py --maps "$work/1" "$work/-1" > "$work/forms"
python3 - "$work/forms" <<'PY'
import json, pathlib, sys
data = json.loads(pathlib.Path(sys.argv[1]).read_text())
assert data['geometrically_isomorphic'] and not data['rationally_isomorphic']
assert data['point_maps'] == []
assert data['first']['rational_projective_order'] == data['second']['rational_projective_order'] == 8
print(data['first']['geometric_key'], data['rational_count'])
PY
```

入力 `rows` は行優先の 16 成分を持つ独立な 6 行で、整数または有理数の文字列で指定する。`--maps` で得る各対は第一入力の点座標を第二入力へ送る。行列を L,M、各入力を R,S と書けば、S(L ⊗ M) と R は行空間が等しい。入力が一つなら全ての有理射影自己同型を返す。`finite_pure_square_boundary` が偽のときはこの二種類の軌道への所属だけを棄却する。

節点の `geometric_key` の第二成分は τ + 1/τ である。`S_squared` があれば、二枝の分解体で S の二乗をこの値とする。`conjugation_constant` は正規化の座標を共役する際の定数 c である。四乗根とノルムの両条件を使うので、正規化に有理点がない場合も処理できる。上の二例では c の符号が異なる。`rational_graded_classes` は有理な通常表示の graded 同型類数で、最小周期 2 の場合は 0 である。

```sh
python3 computations/verify_sklyanin_boundary.py
python3 -m unittest discover -s tests -p 'test_sklyanin_boundary.py'
```

[節点の二条件](../../sections/sklyanin_model.tex)で τ = −1 のとき、純曲線と二孤立対を合わせた評価の階数は 9 になる。埋込み部分を残すと 10 になる。テストでは前者を固定して後者を変えた六平面の棄却も検査する。検算は多項式表示の二辺と独立な基底変換後の入力、共役が二枝を交換する例の全有理行列対を元の六平面に戻して照合する。
