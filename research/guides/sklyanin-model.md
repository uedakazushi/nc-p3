# 純平方 AS 商の各点から二組の六関係を作る

[多項式表示の証明](../../sections/sklyanin_model.tex)の母数は短い式 y² = x³ + ax + b と有限な滑らかな点 (u,v) である。b は v² − u³ − au から決める。重み付き商を指定する場合は [U:V:W] = [3u:3u²+a:v²] の順に入力する。計算には SymPy を使う。次の例の後半では python-flint も使う。

```sh
work=$(mktemp -d)
python3 computations/sklyanin_model.py 4 2 4 > "$work/smooth"
python3 computations/sklyanin_model.py --quotient 6 16 16 > "$work/lift"
python3 computations/sklyanin_model.py -3 7 18 > "$work/node"
python3 computations/sklyanin_model.py 0 1 1 > "$work/cusp"
python3 computations/sklyanin_invariants.py "$work/smooth" "$work/lift" > "$work/compare"
python3 - "$work" <<'PY'
import json, pathlib, sys
def read(name):
    return json.loads((pathlib.Path(sys.argv[1])/name).read_text())
s, n, c, compare = map(read, ('smooth', 'node', 'cusp', 'compare'))
assert compare['geometrically_isomorphic']
assert [a['rational_period'] for a in (s, n, c)] == [2, 2, 1]
assert [a['embedded_length'] for a in (s, n, c)] == [0, 2, 3]
for a in s, n, c:
    assert len(a['rows']) == len(a['next_rows']) == 6
    print(a['curve'], a['indexed_projective_order'], a['geometric_graded_classes'])
PY
```

`rows` と `next_rows` を偶位置と奇位置から交互に用いる。各行は行優先の 16 成分である。`rows` はそのまま[印なしの AS 判定](edge-completion.md)に渡せる。`--quotient` で W が非零なら、重みに従って W 倍してから v = W² として有理な代表を選ぶ。指定された体上の形式を固定する場合は a,u,v を直接入力する。

滑らかな場合には[二射影からの逆計算](sklyanin-invariants.md)で商座標に戻れる。節点と尖点で得られる代表は非閉軌道である。この表示の中では `geometric_key` が幾何的な添字保持同型類を決める。各商点で有限安定群を持つ軌道はこの一つである。[節点と尖点の逆判定](sklyanin-boundary.md)は二捩れの標点で必要な埋込み条件も検査する。

```sh
python3 computations/verify_sklyanin_model.py
python3 -m unittest discover -s tests -p 'test_sklyanin_model.py'
```

検算には PATH 上の Singular、SymPy、python-flint を使う。二つの向きの曲線上の恒等式、頂点対、特異な標点での純テンソル、埋込み点の局所方程式、節点と尖点での二段の変換を文字で照合する。8 組の有理入力について二つの三次交叉、双方の軌道次元、AS 補完を検査する。テストには二枝が有理な節点と有理でない節点、および二番目の平方条件だけが通る例を含む。
