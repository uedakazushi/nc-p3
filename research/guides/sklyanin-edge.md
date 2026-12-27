# 印のない六関係からSklyanin型の安定域を認識する

[主原稿の証明](../../sections/sklyanin_edge.tex)と[二つの鉛筆](sklyanin-pencils.md)を使う。入力は [AS 補完](edge-completion.md)と同じ、順序付きの隣接二位置の六関係である。各行は行優先の 16 成分とし、有理数を整数または文字列で与える。SymPy と python-flint を使う。この判定は有理点の選択や Singular による消去を要しない。出力の marked_jacobian は[標点付きヤコビ曲線と商座標](sklyanin-invariants.md)を与える。

```sh
work=$(mktemp -d)
PYTHONPATH=computations python3 - "$work" <<'PY'
import json, pathlib, sys
from verify_sklyanin_edge import rational_edge, standard
for k, a in [('p', rational_edge()), ('s', standard()), ('t', standard(1, -1, 2)),
             ('n', standard(1, 2, 3))]:
    rows = [[str(u) for u in r] for r in a.tolist()]
    (pathlib.Path(sys.argv[1])/(k+'.json')).write_text(json.dumps(dict(rows=rows)))
PY
for k in p s t n
do
  python3 computations/sklyanin_edge.py "$work/$k.json" > "$work/$k.result"
done
python3 - "$work" <<'PY'
import json, pathlib, sys
def load(k):
    return json.loads((pathlib.Path(sys.argv[1])/(k+'.result')).read_text())
p, s, t, n = map(load, 'pstn')
assert all(x['stable_pure_square'] for x in (p, s, t))
assert [x['opposite_rank'] for x in (p, s, t)] == [8, 8, 6]
assert [x['mark_killed_by_four'] for x in (p, s, t)] == [True, False, True]
assert not n['stable_pure_square']
print(p['equation'], n['failed_test'])
PY
```

* `stable_pure_square` は代数閉包上でのSklyanin型の安定 AS 窓への補完可能性である。偽の場合、ほかの成分への所属や AS 性は未判定のまま残る。`failed_test` は最初に通らない条件である。
* `left_pencil` と `right_pencil` はそれぞれ曲線を切る二本の対称行列を持つ。`graph` は曲線のグラフの八関係、`quotient_lifts` は四頂点の対応で決まる対角二空間の基底である。左右の入力枠を合わせる必要はない。
* `equation` の三行三列行列を A とする。二つの鉛筆の係数を順に (u,v)、(s,h) とすると、(u²,uv,v²) A (s²,sh,h²) の最後を列ベクトルとして積を取り、零と置いたものが二重次数 (2,2) の方程式である。第一の基底は `left_pencil`、第二の基底は `quotient_lifts` の商である。
* `opposite_rank` が 6 のときは係数階数が 2 で、グラフは射影線型同型に延びる。`graph_pullback` はその一次式の引き戻しを列ごとに表す。反対階数が 8 のときは係数階数が 3 で、延長は存在しない。`mark_killed_by_four` が調べるのは標点 t の四倍である。移動点 e を使う表示では t = 2e である。

```sh
python3 computations/verify_sklyanin_edge.py
python3 -m unittest discover -s tests -p 'test_sklyanin_edge.py'
```

四頂点の対応を 24 通り列挙するのは検算のときだけである。階数 2、3、4 の個数は非退化入力で 4、0、20、位数 4 の移動点では 4、6、14 となる。各入力で、グラフの八関係の中で六平面を変更して頂点条件に失敗する場合も検査する。さらに左右の枠と関係の基底を移し、二つの鉛筆の基底変更で方程式が移ることと、分岐四次式が左鉛筆の行列式に比例することを調べる。
