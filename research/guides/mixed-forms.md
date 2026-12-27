# 調和六直線型の通常表示と基礎体

[主稿](../../sections/mixed_forms.tex)で調和六直線型の通常表示の体を判定する。
ここでは [全忘却ファイバー](../../sections/mixed_bell_shifts.tex) の三行を扱う。

## 対角型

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

## 例外二点で単独文字を交換する通常表示

```sh
python3 computations/verify_mixed_exchange.py
```

元の一移動の逆を右位置に掛けて六関係を比較する。出力の先頭二行は
六列を変換する行列の行列式。続いて有理数上で十例のAS判定、共通の文字の基底と
六関係の生成元を取り替えた後の復元、全ての対の通常同型判定を検査する。

- `MinusTwo(p, u, c)` では $m=-2$、$\lambda=1/(p^2+u^2)$。`value` は $c$。
  $c$ の既定値は1である。有理数上では例えば $\lambda=3$ は許されない。
  互いに素な整数で分母を払った二平方和を3で還元すれば分子の二数とも3で割れ、
  元の等式から分母も3で割れる。
- `PlusTwo(lam, p, u)` では $m=2$、`value` は $r=(p^2+u^2)/2$。
  $p,u$ の既定値は $1,-1$。$\lambda$ は任意の非零有理数でよい。

両方とも `lam` が幾何学的な通常類の母数、`value` が平方類の代表。
`compare` は一つの通常同型行列、存在しなければ `None` を返す。
対角型とは別の関数なので、モジュール名に注意する。

```sh
PYTHONPATH=computations python3 - <<'PY'
from sympy import Matrix, kronecker_product, sqrt
from mixed_exchange import MinusTwo, PlusTwo, compare, identify
from mixed_forms import carries

g = Matrix(4, 4, lambda i, j: (i+1)**j)
for x in [MinusTwo(2, -1, 7), PlusTwo(3, 1, 3)]:
    a = kronecker_product(g, g)*x.edge()
    y, f = identify(a)
    assert carries(y.edge(), a, f, f)
    h = compare(x, y)
    assert carries(x.edge(), y.edge(), h, h)
    assert sqrt(x.value/y.value).is_Rational
    print(x.m, x.lam, x.value)
PY
```

最後に `-2 1/5 7` と `2 3 5` が出る。ここでの `identify` は二行のどちらかを復元する。
いずれでもなければ `Outside` を送出する。

## 添字付き形式と通常表示を与える全極小体

[添字付き形式の主稿](../../sections/mixed_indexed.tex)では
一辺の左右を独立に取り替えられる。入力は有理数上の任意の二枠の六関係。
単独文字の二直線が個別に有理なら `Diagonal`、それ以外は
`Nonsplit(m, delta, a, b)` に戻る。`identify` の二つの出力は、その表示と、
表示から入力への左右の行列の対である。

```sh
python3 computations/verify_mixed_indexed.py
```

一般の根と両例外の三通りの恒等式、七つの非分裂形式の三辺の重なり、
AS判定と各極小体の一移動、さらに五つの有理な通常表示からの忘却を検証する。
二次体上での確認では体を固定し、二行列の可逆性と変換した六列との合併階数を調べる。

`Nonsplit` の第二引数は二本の直線の順序体を定める平方類を指定する。
表示の式には $m\ne\pm2$ なら $\Delta=m^2-4$、例外では符号を含めて
平方因子を除いた整数を使う。$a,b$ はこの規約での純式の係数であり、既定値は $0,1$。
判別式の平方類と `norm` の平方類は別のデータである。

```sh
PYTHONPATH=computations python3 - <<'PY'
from mixed_forms import carries
from mixed_indexed import Nonsplit, fields, isomorphism, ordinary, shifts
from verify_mixed_indexed import over_field

x = Nonsplit(-2, 2, 1, 3)
print(fields(x))
assert ordinary(x.edge()) is None
assert isomorphism(x.edge(), x.translate(1).edge()) is None
g = x.two_step()
assert carries(x.edge(), x.translate(2).edge(), g, g)
for d, (graded, pair) in shifts(x.edge()).items():
    over_field(x.edge(), graded, pair, d)
    left, right = pair
    first = right*left.inv()
    print(d, first.det().simplify())
PY
```

この例で一移動を持つ極小体は $\mathbb Q(\sqrt{-2})$ と
$\mathbb Q(\sqrt2)$。`fields` は平方根の中身を `(-2, 2)` と返す。
有理数上に一移動があれば `(1,)` となる。`shifts` が返す各行列対を
$L,R$ としたとき $RL^{-1}$ が一移動の最初の行列。
`translate(i)` は非分裂表示の辺を整数 $i$ だけ移したもので、
`two_step()` はその全位置で共通に使える二移動の行列である。
