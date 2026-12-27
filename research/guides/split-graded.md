# 三つの例外類の通常表示を比較する

[原稿](../../sections/split_graded.tex)は[二平面分解の三成分](split-representatives.md)にある三つの添字付き代表を使う。以下は指定した代表の上で、有理係数の通常の次数付き代数を全て構成する手順である。孤立型は有理係数での添字付き代表も一意である。入力は有理数で、出力の最小位数は線型中山自己同型の位数を指す。

|指定|パラメータ|通常同型の条件|
|---|---|---|
|`--jordan E V`|例外二鎖。符号 E は ±1、V は非零|符号と V が両方一致する|
|`--isolated A B`|孤立型。射影座標 [A:B]|射影座標が一致する|
|`--eighth J A B`|複比六直線型 b=1。J は0または2、[A:B] は射影座標|代数閉包上では J が一致する。有理数体上ではさらに二乗和 A²+B² の比が有理数の平方になる|

射影座標では A と B を同時に零にできない。指定した J は関係空間上で中山の作用に固定される部分の次元である。`--compare` の後ろに同じ型の別のパラメータを指定できる。

## 通常同型と右twist

```sh
python3 computations/split_graded.py --jordan -1 -5/3
python3 computations/split_graded.py --jordan -1 1 --compare 1 1
python3 computations/split_graded.py --isolated 1 0 --compare 0 1
python3 computations/split_graded.py --eighth 0 1 0 --compare 2 1 0
python3 computations/split_graded.py --eighth 2 1 0 --compare 2 3 4
python3 computations/split_graded.py --eighth 2 1 0 --compare 2 1 1
```

例外二鎖の符号を変えた組と、孤立型で中山が恒等になる二類はいずれも、通常同型で互いに区別され、右twistで移り合う。複比六直線型の三つの比較では順に、代数閉包上でも異なる、有理数体上で同型、代数閉包上でのみ同型となる。複比六直線型の各通常同型類は有理数体上でも右twistで固定される。

## 六関係と中山

```sh
work=$(mktemp -d)
python3 computations/split_graded.py --isolated 3 1
python3 computations/split_graded.py --isolated 3 1 --export nakayama
python3 computations/split_graded.py --isolated 3 1 --export edge > "$work/edge.json"
python3 computations/split_inverse.py "$work/edge.json"
python3 computations/split_graded.py --eighth 2 1 1 --export window > "$work/ordinary.json"
python3 computations/finite_rank_recognition.py --as-only "$work/ordinary.json"
```

`nakayama` は4行4列、`edge` は通常の関係を列に持つ16行6列で、行優先の有理数の文字列を返す。四文字の順序は原稿の代表に従う。`window` は通常座標での最高テンソルを辞書順の原始整数256個で返す。最初の三辺は同じ六平面で、最後から先頭への辺では第二因子に中山を掛ける。上の例の孤立型では中山の位数は3である。複比六直線型の通常表示から得た窓についてAS判定は真となる。

## 検算

```sh
python3 computations/verify_split_graded.py
python3 -m unittest discover -s tests -p test_split_graded.py
```

五つの基準一移動と安定群の作用を比較し、関係から四次の直線を取り直して巡回式を検査する。基準五例のAS正則性を確認し、さらに七例で四辺と中山を検査する。有理同型の正例では基底変更を実際に作用させる。
