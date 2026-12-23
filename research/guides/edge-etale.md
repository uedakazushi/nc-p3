# 有限な射影同型を全て求める

[一辺を使う同型判定](edge-comparison.md)で `--maps` を指定する。各入力には有理数の 6 行 16 列の独立な関係を与える。AS 補完を確認してから二位置の軌道次元を計算する。軌道次元が 30 なら射影安定群は有限で、[単射な評価](edge-spectrum.md)が取れない場合にも、[三つの斉次部分](../../sections/edge_etale.tex)を使って全ての射影同型を求める。必要なソフトは Python、SymPy、python-flint、PATH 上の Singular である。NumPy があると AS 判定の剰余検査も使える。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_etale import changed, examples, single_site
a, b = changed()
for name, r in [('a', a), ('b', b), ('c', single_site()), ('p', list(examples())[-2][1])]:
    rows = [[str(c) for c in row] for row in r.tolist()]
    (pathlib.Path(sys.argv[1])/name).write_text(json.dumps(dict(rows=rows)))
PY
python3 computations/edge_comparison.py "$work/a" "$work/b" --maps > "$work/pair"
python3 computations/edge_comparison.py "$work/c" --maps > "$work/group"
python3 computations/edge_comparison.py "$work/p" "$work/p" --maps > "$work/positive"
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_etale import changed, check_pair, single_site
def result(name):
    return json.loads((pathlib.Path(sys.argv[1])/name).read_text())
pair, group, positive = map(result, ('pair', 'group', 'positive'))
assert pair['indexed_isomorphic'] and group['minimum_period'] == 1
assert positive['indexed_isomorphic'] and positive['projective_maps'] is None
assert check_pair(*changed(), pair['projective_maps']) == [1, 4]
r = single_site()
assert check_pair(r, r, group['projective_maps']) == [1, 4]
print('One rational map and four conjugates, positive-dimensional group distinguished')
PY
```

`projective_maps` の `polynomial` は定数項から書いた分離多項式である。各根を同じ順の係数で書いた `left`, `right` の各成分に入れて、行優先で二つの 4 行 4 列行列を得る。これらを g,h、入力を R,S として、(g ⊗ h) Rᵀ と Sᵀ の列空間が等しい。対は一つの根ごとに一組で、各位置の倍率を除く。`count` は代数閉包上の個数、一次因子の数は有理な同型の個数である。

* 同型がない場合は `count` が 0、多項式は 1 である。
* `null` は同型が存在し、その全体が正次元であることを表す。
* 計算資源の不足や Singular の不在で消去が失敗した場合はエラーになる。

行列式を両方とも 1 にした持上げの長さは `count` の 16 倍である。左右を同一視して関係を対称にする写像が可逆な一線で決まる場合は一つの行列式で足り、長さは 4 倍になる。一次式の選択は決定的に行い、全根で非零になることと、全根が分離されることをそれぞれ行列式と最大公約数で判定する。

```sh
python3 computations/verify_edge_etale.py
python3 -m unittest discover -s tests -p 'test_edge_etale.py'
```

通常の検算は全 60 式、二つの行列式、第一行列から根を戻せることを有理係数の有限代数で検査する。`python3 computations/verify_edge_etale.py --large` ではさらに既存の[巡回五次の完全交叉](../../sections/four_cycle_quantum_component_germs.tex)の s = 16 と −16/9 で各 120 個の射影自己同型を照合する。両方で既約因子の次数は 1, 4, 5, 5, 5, 10, 10, 20, 20, 20, 20 となる。[全母数での証明と逆判定](cyclic-five.md)も参照。
