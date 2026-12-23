# 六関係から点対を選ぶ

[原稿](../../sections/edge_sites.tex)の検算。整数か有理数文字列を使い、
`rows` に長さ16の六関係を並べる。位置は `4*i+j` の順で、点対は指定しない。
SymPy と python-flint を使う。[四移動の計算](edge-transport.md)まで行う場合は
`PATH` 上の Singular も使う。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_edge_sites import plane_slice, relations, single_site
for key, rows in [('one', single_site()), ('cyclic', relations(-4)), ('plane', plane_slice())]:
    x = dict(rows=[[str(a) for a in r] for r in rows.tolist()])
    (pathlib.Path(sys.argv[1])/(key+'.json')).write_text(json.dumps(x))
PY
for k in one cyclic plane
do
  python3 computations/edge_sites.py "$work/$k.json" --all-pairs --hilbert > "$work/$k-out.json"
done
python3 - "$work" <<'PY'
import json, pathlib, sys
d = pathlib.Path(sys.argv[1])
for k in ['one', 'cyclic', 'plane']:
    obj = json.loads((d/(k+'-out.json')).read_text())
    print(k, obj['residue_degrees_and_lengths'], obj['local_hilbert_functions'])
    if 'transport_input' in obj:
        (d/(k+'-input.json')).write_text(json.dumps(obj['transport_input']))
PY
python3 computations/edge_transport.py "$work/one-input.json"
python3 computations/edge_transport.py "$work/plane-input.json"
```

最初の例は長さ20の一点で、次は次数10の共役な二重点の組である。
最後は曲線で、空の直線切断を退けたあと平面切断から有理点を六つ得る。

* `entire_finite_edge` が真なら点対全体を取っている。偽なら `slice_basis` の列が張る切断空間との交わりを返す。小さい整数から試して最初に成功した切断を使う。一般切断の次数を求める手続きとは異なる。
* `length` は切断の長さ、`support_size` は相異なる幾何点の個数。`residue_degrees_and_lengths` の各行は剰余体次数と一幾何点の局所長。`--hilbert` で同じ順に極大イデアルの連続する冪の商の次元を返す。
* `chosen` は次数が最小の因子の一つ、`--all-pairs` の `pairs` は全因子を含む。`modulus` と `first`, `second` の各成分は低次から並べた係数である。座標はこの多項式を法とした剰余体で読む。
* `chosen` が有理点のとき `transport_input` をそのまま四移動の計算に渡せる。有限辺なら有理点がなくても[幾何的AS補完と全所属](finite-completion.md)を判定できる。正次元では切断の外に有理点がある可能性も残る。

```sh
python3 computations/verify_edge_sites.py
python3 -m unittest discover -s tests -p 'test_edge_sites.py'
```

全因子で出力した二点を読み直し、積の十六成分を作って六関係で評価する。
台と局所長の和、二つの跡計算法、分離に失敗する一次式、
単一の座標が局所代数を生成する場合の根基も検査する。
