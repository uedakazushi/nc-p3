# 有理曲線と最短鎖

[十七成分での接続](../../sections/as_connections.tex)を参照。
標数零の代数閉体上で添字保持類を指定する。曲線の定義域は射影直線の開部分で、
指定点や接点を残して有限個の他の点を除ける。族は全次数で平坦に取れる。
一般の所属と最小周期は各曲線ごとに選んだ成分のものとできる。
全体に同じ通常表示を要求する問題や、同じ軌道から特殊化する問題は別である。

## 入力と出力

入力は[高次交叉](../../sections/higher_incidence.tex)で決めた正確な所属集合。
一部だけ分かっている場合は使えない。大文字小文字を区別し、順序を問わない。
`LQNPSEBCW` は九成分、`h` は七次、`M` は調和六直線型、`t` は複比六直線型、
`a` は等調和五直線型、`b c` は位数四、`d e` は位数三の対である。
末尾に `:1`, `:2`, `:4` で最小周期も指定できる。所属と両立しない指定は棄却する。

```sh
python3 computations/as_connections.py
python3 computations/as_connections.py W:4 E:1
python3 computations/as_connections.py h:2 t:2
python3 computations/as_connections.py W h
```

引数なしでは七つの連結成分と異なる二型の組数が出る。
`W` と `E` は `L` 経由の三本、`h` と `t` は `M` 経由の三本、
`W` と `h` は接続不能で `null` となる。各出力で `components` は選んだ成分、
`generic_periods` は各一般周期、`point_on` は入力順の割当て、
`period_one_joints` は木の各辺の両端と周期1の接点に選べる正確な所属である。
同型判定は別に行う。入力が同じ型でも、正の本数で数える。

```sh
python3 computations/as_connections.py --network S B C E W
python3 computations/as_connections.py --network CW BW:2 W:4
```

最初の五点では、五成分を結ぶのにもう一成分必要なので六本。
後者は全点で `W` を共有し一本。出力は最小の組合せ一例であり、
具体的な窓や局所での持上げを生成する機能はない。

## 具体的な補間と検算

`as_connections.interpolate(t, variables, forms, nodes)` は有理係数専用。
多項式の射影座標 `forms` と、相異なる数 `c`、局所母数の多項式列 `q`、
必要なジェット次数 `n` の組 `(c,q,n)` を渡す。
各 `q` の変数 `t` はその点からの差である。一般点に課したい開条件は
別の一点を追加して保証する。全座標が恒等零となる局所列は使えない。
共通冪の位数を足して中国剰余定理を適用し、全体の母数多項式、共通因子を除いた
射影座標、各局所での最小位数を返す。一般体上の理論は本文の補題による。

```sh
python3 computations/verify_higher_incidence.py --tables
python3 computations/verify_as_connections.py
python3 -m unittest discover -s tests -p 'test_as_connections.py'
```

64個の既約部分の所属から距離行列を作り、61型の順序付き全対で探索結果と
照合する。さらに各連結成分で単独所属の任意の非空集合を調べる。
補間では楕円の両符号で共通零からの延長、複比六直線型で座標軸から一般点への移行を
検算し、指定点の小行列式によるジェット比較とテンソルの復元を行う。
上記は表と二つの具体的な構成の検算であり、任意の入力での存在には本文の証明を使う。
