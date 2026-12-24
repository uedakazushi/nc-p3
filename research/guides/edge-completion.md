# 印のない一辺からのAS判定と補完

順序付き生成空間二つの間の六関係だけを与える。[原稿](../../sections/homogeneous_transport.tex)の判定は幾何的な標準14641型の二次Koszul左右AS補完の存在を調べる。入力は有理数、出力の窓では入力辺が位置12に来る。SymPy と python-flint、動く印には PATH 上の Singular が必要。有限の分岐では NumPy があれば素点での認証も使う。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_completion import anisotropic, cyclic, examples, perturbed
for k, r in [('quadratic', anisotropic()), ('lines', cyclic()), ('reject', perturbed()),
             ('finite', next(examples())[1]), ('moving', list(examples())[-1][1])]:
    rows = [[str(x) for x in v] for v in r.tolist()]
    (pathlib.Path(sys.argv[1])/(k+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
for k in quadratic lines reject finite moving
do
  python3 computations/edge_completion.py "$work/$k.json"
done
python3 computations/edge_completion.py "$work/moving.json" --exact
```

`rows` に独立な六行を入れる。列は `4*i+j` 順で、整数か有理数文字列を使う。`geometric_as` が判断、`finite` は点対の有限性を示す。入力不備や計算ソフトのエラーは棄却と区別する。

* 有限の場合は[専用の判定](finite-completion.md)で全所属も出す。
* 正次元の場合は[有限切断](edge-sites.md)から一つの閉点を取る。`point_modulus` でその剰余体、`local_length` で切断上の各共役点の長さを示す。
* `fixed` は最初の点自体で二印の核を得る場合。`lift` は分裂素数での斉次計算から候補を持ち上げた場合。`primes` の順に `layers` があり、各列は対応する全根を小さい順に並べたときの使用次数。正次元側で還元だけから合否を決めることはない。
* `homogeneous` は標数零の斉次計算で `layer` が使用次数。`--exact` は素数による近道を省く。次数ごとの余剰が一定値に達する時期は辺により異なる。稠密な係数での標数零の Gröbner 基底には時間がかかる。
* 正次元の成功時には `successor_first` を出す。四移動後の第一点を元の枠で与えたもの。点対スキームが非被約でも同じ操作でよい。正次元の成分名は出力しない。添字保持同型と最小周期は[一辺の比較](edge-comparison.md)を使う。

```sh
python3 computations/edge_completion.py "$work/lines.json" --window > "$work/w.json"
PYTHONPATH=computations python3 - "$work/w.json" <<'PY'
import json, pathlib, sys
from verify_edge_completion import check, cyclic, section, support
rows = cyclic()
d = support(section(rows))
answer = json.loads(pathlib.Path(sys.argv[1]).read_text())
assert check(rows, answer, d, d.factors()[0])
print(answer['modulus'], answer['successor_first'])
PY
```

`--window` の成功時には `tensor` に位置0123の辞書順で256成分を出す。`modulus` は既約多項式、各成分はその剰余類。どちらも定数項からの係数列で、有理数体の場合にも一次式を指定する。剰余体はこの復元で使う体で、補完の最小係数体を意味しない。[補完の最小次数と代表](edge-outer.md)には `--minimal` を使う。

```sh
python3 computations/verify_edge_completion.py --full
python3 -m unittest discover -s tests -p 'test_edge_completion.py'
```

`--full` では有理点を持たない六直線の切断の二次・四次の両因子で四移動を復元する。四次の点では二つの分裂素数から候補を得て、標数零で二印の核と四辺の評価を確認する。最後に復元した他の三辺に沿った行き先を比較する。別の二次体では拡大体上で直接斉次計算を行う。関係を一つ変更した例では両側の評価検査を通った後で余剰が消え、補完がないと分かる。
