# 片側反転の通常表示と基礎体

[主稿](../../sections/mixed_forms.tex)で片側反転の通常表示の体を判定する。
ここでは [全忘却ファイバー](../../sections/mixed_bell_shifts.tex) の第一行を扱う。
有理数上の六関係の構成、同型判定、二枠と一枠での証拠行列、逆計算ができる。
[三成分の逆計算](split-inverse.md)は幾何学的な添字付き同型類を求めるときに使う。

```sh
python3 computations/verify_mixed_forms.py
```

二つの符号で六列の変換の行列式、平面の基底変更によるノルム、単独文字の順序交換を記号的に検査する。
次に有理数上で通常同型と添字付き同型を比較する。最後の六行は
$q=1,-1,2,1/2,-3,4$ での出力である。

## 六関係からの復元と比較

`Diagonal(q, lam, mu, a, b)` の最後の二値は平面の純式の係数で、既定値は $1,0$。
幾何学的な通常同型類は最初の三数で指定される。添字付き母数は $m=-q-1/q$ であり、
`norm` は $\chi=[b^2-qa^2]$ の代表である。
`edge()` の行は $(x,Y,X,z)$ の二文字語を辞書順に取り、六列が関係を与える。
入力の両位置は同じ枠である。整数と有理数を使う。

```sh
PYTHONPATH=computations python3 - <<'PY'
from sympy import Matrix, Rational, kronecker_product
from mixed_forms import Diagonal, carries, compare, identify

x = Diagonal(2, 3, 5, 1, 3)
y = Diagonal(Rational(1, 2), 7, 11, 3, 1)
assert compare(x, y) is None
g, h = compare(x, y, indexed=True)
assert carries(x.edge(), y.edge(), g, h)
frame = Matrix(4, 4, lambda i, j: (i+1)**j)
edge = kronecker_product(frame, frame)*x.edge()
z, f = identify(edge)
assert carries(z.edge(), edge, f, f)
assert carries(x.edge(), z.edge(), *compare(x, z))
print(z.triple, z.norm/x.norm)
PY
```

最後の三数は `(2, 3, 5)`、比は有理数の平方となる。
`compare` は通常同型なら同じ行列の対を返す。`indexed=True` では
基礎体上の添字付き比較の最初の二行列を返す。どちらも該当する同型がなければ `None`。
`identify` は対象の型でない六関係には `Outside`、入力の寸法や係数の誤りには
`ValueError` を送出する。
