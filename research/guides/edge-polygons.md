# 安定多角形の周期構造と通常表示の実現体

[主稿の定理と証明](../../sections/edge_polygons.tex)は[独立稿](../../papers/elliptic-equivalences.tex)第17節の安定な二角形と四角形を用いる。
式はコミット `1e974ec0` の `eq:other-edge` と `prop:other-infty` の中央の六平面であり、`cor:stable-polygons` と同じ座標で比較する。
主稿ではこれらの入力で必要な正則性と射影対を再計算し、[周期構造の商](edge-two-classes.md)を適用する。
独立稿の安定性や閉包、圏同値の判定を使う必要はない。

## 係数と実行

`verify_edge_adjoint.polygon(d, m, n)` は入力を六行十六列で返す。
`d` は0、1、−1を除く。二角形では `m` は有限で `n=c/b` として
$d^3b^2+dmbc-c^2\ne 0$ が条件である。`n=None` は無限遠を表す。
四角形には `m=None` を指定し、`n` は有限かつ非零とする。
これは二角形の斜率を無限大にしたときの基底変更後の式を選ぶ。

SymPy、python-flint、NumPy を用いる。`--classes` を付けると Singular を使って
対称性の式を入力せずに一辺からも同じ個数と剰余体を計算する。

```sh
python3 computations/verify_edge_polygons.py --classes
python3 -m unittest discover -s tests -p test_edge_polygon_forms.py
```

最初の検算は二つの図を同じ多項式に入れ、逆捻り、反対核、左右評価の小行列式、点グラフの消去、生成行列、斜率の変換と二乗を照合する。
二次拡大で枠を持つ四角形では、共役と合成する四候補を調べ、実形への障害を確認する。
さらに四次拡大での基底を用い、出力の両方の六平面が元の辺に一致することを恒等式で確かめる。

## 枠を指定しない構成

`d=r**2, n=r**3` の四角形では、通常の四類のうち二類が半周の類に写る。
この二類を `polygon_forms(r, a, b)` で返す。`r` は非零で四乗が1と異なり、
`a**2+b**2=-1` を課す。三つとも標数零の正確な係数を与える。
有理数には `Rational(3, 4)` などを使う。近似値は受け付けない。

```sh
PYTHONPATH=computations python3 - <<'PY'
from sympy import Matrix, sqrt
from edge_polygon_forms import polygon_forms
p, q = polygon_forms(2, sqrt(-2), 1)
assert p.rank() == q.rank() == 6 and Matrix.vstack(p, q).rank() > 6
for m in (p, q):
    for row in m.tolist():
        print([(divmod(j, 4), x) for j, x in enumerate(row) if x])
PY
```

各行は四文字の二次関係で、番号は0から始まる。二つの行列はそれぞれ通常の六関係を与える。
二つの次数付き同型類が相異なることは、主稿で求めた群の軌道から従う。
どちらも剰余体は有理数体だが実形を持たない。この例は $\mathbb Q(\sqrt{-2})$ 上での実現である。
入力の二枠も指定するにはさらに $\sqrt{-1}$ が必要になる。
