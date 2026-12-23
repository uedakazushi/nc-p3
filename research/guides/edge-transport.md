# 一辺と任意の点対から四移動を求める

[原稿](../../sections/edge_transport.tex)の行列は既知の点対の第二点から作る。
その点対を四回前進させたときの第一点が、加群の長さ一の部分である。
四移動が点を動かす場合も使える。入力体上で選んだ点対から外枠を取り、
幾何的なAS性を判定する。点対の各点は点スキームの閉点でよく、接ベクトルは不要である。

## 有理係数での実行

SymPy と python-flint を使う。加群計算には `PATH` 上の `Singular` を使う。
第一位置、第二位置の順に、各関係の係数を `4*i+j` 番目に入れた六行を `rows` に、
一点対の第二位置の同次座標を `second` に入れる。
整数または有理数文字列を用いる。六行は一次独立とする。
点対を成さない第二点の指定は入力の誤りとして扱う。

```sh
work=$(mktemp -d)
python3 - "$work" <<'PY'
from itertools import combinations
import json, pathlib, sys
rows = []
for i, j in combinations(range(4), 2):
    r = [0]*16
    r[4*i+j], r[4*j+i] = 1, -2
    rows.append(r)
d = pathlib.Path(sys.argv[1])
for k, c in enumerate(([1, 1, 0, 0], [1, 0, 0, 0])):
    (d/f'edge{k}.json').write_text(json.dumps(dict(rows=rows, second=c)))
PY
python3 computations/edge_transport.py "$work/edge0.json"
python3 computations/edge_transport.py "$work/edge1.json"
```

最初の点対では第一点が `[2,1,0,0]` で、四移動後の第一点は `[1,2,0,0]` となる。
次の点対は固定される。AS性は実際に復元したテンソルで判定する。
`geometric_as` が偽ならこの六平面に標準AS補完がない。
[固定印のコマンド](../../computations/marked_edge_completion.py)が
一つの第一点で失敗した場合とは否定の範囲が異なる。

```sh
for i in 0 1
do
  python3 computations/edge_transport.py "$work/edge$i.json" --window |
    python3 -c 'import sys,json; json.dump(json.load(sys.stdin)["tensor"],sys.stdout)' > "$work/w$i.json"
done
python3 computations/finite_rank_recognition.py "$work/w0.json" --as-only
python3 computations/indexed_comparison.py "$work/w0.json"
python3 computations/indexed_comparison.py "$work/w0.json" "$work/w1.json"
```

二つの出力は入力した辺を位置12に持つ。添字保持類は一致し最小周期は1となる。
入力辺を位置01として他の資料と比較する場合は、出力を一位置左に巡回すること。
最小周期1であることと、四移動が点対を全て固定することは異なる。

## 検算と適用範囲

```sh
python3 computations/verify_marked_edge_completion.py
python3 computations/verify_edge_transport.py
python3 -m unittest discover -s tests -p 'test_edge_transport.py'
```

* 既知点からの四移動で始め、次点への評価三回で計算した行き先および全アフィン座標域での加群計算と照合する。二つの内枠を独立に動かした後は外枠も比較する。
* 長さ20が一点に集中する例では元の接空間と階数47以下の部分の接空間を比較する。有限辺の一係数を変えた六例も検査する。
* 固定なら一点での階数検査を使う。有限辺の全点は補完があれば固定される。正次元では素数65521での座標を有理数に戻して試す。候補は元の点条件と階数で検証し、回収できなければ有理数上で加群の正規形に戻る。この計算は密な係数では高価になりうる。
* 点対がないときは[有限切断](edge-sites.md)で選べる。十七成分への所属と通常表示の全軌道は本文の手順による。このコマンドの出力は点対が与えられたときの四移動、AS判定と補完テンソルまでである。
