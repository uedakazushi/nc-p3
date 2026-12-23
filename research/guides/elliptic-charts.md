# 楕円四成分を最小定義体上で表示する

[証明と座標](../../sections/elliptic_charts.tex)の位数三・四とそれぞれの両符号を扱う。[定義体の検算](component-fields.md)と同じ三関係から始める。[一辺からの復元](elliptic-inverse.md)には任意枠の六関係を使える。以下はリポジトリ直下で SymPy と python-flint を用いる。

## 表示を作る

```sh
python3 computations/elliptic_charts.py 3 0 1 0
python3 computations/elliptic_charts.py 4 1 3 0 --sign -1
python3 computations/elliptic_charts.py 4 2 3 1,1 --export edge
```

係数 `a,b` は a+bQ で、Q は位数三では虚部正の三乗根、位数四では虚数単位。`a` だけでもよい。`--sign -1` は q を Q の逆元にする。係数の入力と出力にはどちらの符号でも共通の基底 1,Q を使う。

位数三の引数は三次代数の元 A+B d+C d² の三係数で、d³=q とする。位数四の引数は u,v,w で、w=0 のときだけ分裂する。`values` は各 `powers` 乗を法とする値を返す。前者はノルムの三乗類、後者は v の四乗類と w が非零ならその平方類を使う。値を取ってから冪で割る。`--export edge` は16行6列の通常六関係、`--export top` は256行1列の最高テンソルも返す。どちらも行優先で、各係数を有理数の組として格納する。文字順は 0,1,2,z である。

## 係数体上の比較

```sh
python3 computations/elliptic_charts.py 3 1 0 0 --compare 0 1 0
python3 computations/elliptic_charts.py 3 1 0 0 --compare 2 1,-1 -1,-2
python3 computations/elliptic_charts.py 4 1 2 3 --compare 2 32 12
python3 computations/elliptic_charts.py 4 1 2 3 --compare 2 32 0
```

順に偽、真、真、偽となる。真なら先の表示から後の表示へ写す四次行列を返す。標準代表については全位置に同じ行列を使える。個々の位置に別の枠を掛けた場合は、その位置で先の枠の逆行列を右から、後の枠を左から掛ける。分裂点の異なる通常 twist を比較するには、これに一移動の同じ添字 j と同じ係数 s を要する。

## 座標を検算する

```sh
python3 computations/verify_elliptic_charts.py
python3 -m unittest discover -s tests -p test_elliptic_charts.py
```

`chart(m, sign, params, frames)` は `field(m)` の元を三つと、同じ体の DomainMatrix を零・二・四個受け取る。二個なら第一辺だけに適用する。`normalized_frame` で残る十二の成分から第一枠 M を作り、残りの枠に相対枠と M の積を用いると開座標になる。

位数三の作用公式は a の三つの基底ごとに、三次斉次式をアフィン平面の十点で検算する。全次数三以下の二変数多項式に対し i,j が非負で i+j≦3 の格子点での評価は、二項係数多項式の基底で単位三角行列となる。両符号と両軌道型で、連続する二位置の三つの縮約と、四枠・二枠の開座標の微分を検査する。全点の被覆、開埋込み、全次数AS性、一般体上の分類は原稿の証明を使う。
