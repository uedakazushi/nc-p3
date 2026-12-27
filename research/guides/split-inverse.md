# 一辺から二平面分解の三成分を判定する

[原稿](../../sections/split_inverse.tex)は四次元の二枠と六次元の関係空間だけを入力に取る。四窓も分解も与えなくてよい。標数零での線型代数と高々一つの平方根で、調和六直線型・複比六直線型・等調和五直線型のAS点かどうかが分かる。以下の実装は有理係数用である。

## 型、座標、周期

`SOURCE.json` は16行6列を行優先で並べた96個の整数または有理数の文字列である。行番号は零始まりで 4i+j、列は関係の基底である。

```sh
work=$(mktemp -d)
python3 computations/split_representatives.py --extra 2/3 --export edge > "$work/a.json"
python3 computations/split_representatives.py --extra 3/2 --export edge > "$work/b.json"
python3 computations/split_inverse.py "$work/a.json"
python3 computations/split_inverse.py "$work/a.json" "$work/b.json"
python3 computations/split_inverse.py "$work/a.json" --export window > "$work/rebuilt.json"
python3 computations/finite_rank_recognition.py --as-only "$work/rebuilt.json"
```

一つ目の辺は `["extra","2/3"]`、最小周期2で、一移動した先が二つ目の類である。添字を保てば異なる。`--export edge` と `--export window` は[幾何学的な同型類の代表](split-representatives.md)を出力する。入力の有理形式を保つという意味はない。復元した窓に対するAS判定は真となる。

`in_three_components` が偽なら、三成分のAS点は除外された。ほかの成分でのAS正則性はこの結果から判断できない。入力の形や階数の誤りは別に報告する。

## 閉軌道と非閉軌道

```sh
work=$(mktemp -d)
python3 computations/split_representatives.py --mixed 2 --export edge > "$work/c.json"
python3 computations/split_representatives.py --jordan --export edge > "$work/j.json"
python3 computations/split_inverse.py "$work/c.json"
python3 computations/split_inverse.py "$work/j.json" "$work/c.json"
python3 computations/split_inverse.py "$work/c.json" "$work/j.json"
```

`components` は全成分中の所属先を列挙する。m=2 の閉軌道には調和六直線型と複比六直線型が通り、m=−2 なら調和六直線型と双楕円七次曲線型が通る。`specializes_to` は第一入力の固定軌道の閉包に第二入力が入るという意味である。上の二比較では順に真と偽になる。`proper_limits` はそのうち自分を除いたAS類だけを列挙する。

## 固有空間を順序づける体

```sh
work=$(mktemp -d)
python3 computations/split_representatives.py --mixed 2 --export edge > "$work/c.json"
python3 computations/split_representatives.py --mixed 2 --order-square -3 --export edge > "$work/d.json"
python3 computations/split_inverse.py "$work/d.json"
python3 computations/split_inverse.py "$work/c.json" "$work/d.json"
python3 computations/split_representatives.py --isolated --export edge > "$work/i.json"
python3 computations/split_inverse.py "$work/i.json"
python3 computations/verify_split_inverse.py
python3 -m unittest discover -s tests -p test_split_inverse.py
```

`ordering_square` は固有空間が個別に定義される最小拡大の平方類の代表である。平方因子を除いた表示とは限らない。`weights_split` が真なら有理数体上で順序がつく。m=2 の二入力は代数閉包上で同型である一方、片方だけが √−3 を必要とするため有理数体上では異なる。`same_ordering_field` はこの必要条件を検査する。孤立型では常に √−3 が必要で、全ての有理係数の入力が相互に有理数体上で同型になる。

検算は二枠と関係基底の変更を含む40通りの一辺、別計算による安定群次元、二軸と原点、双楕円七次曲線型から得た交点、二つの特別な値での降下と不適合例を含む。
