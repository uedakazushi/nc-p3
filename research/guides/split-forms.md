# 基礎体上の通常表示の復元と降下

[原稿](../../sections/split_forms.tex)では、幾何学的に例外二鎖、孤立型、複比六直線型の b=1 のいずれかになる通常表示を扱う。指定された添字付き代表と基礎体上で同型になることを仮定しない。[固定した代表の計算](split-graded.md)と同じ行列の順を使う。

## 一つの通常入力を検査する

```sh
work=$(mktemp -d)
python3 computations/split_graded.py --isolated -7 3 --export edge > "$work/i.json"
python3 computations/split_forms.py --edge "$work/i.json"
python3 computations/split_forms.py --jordan -1 2 1 2 --export edge > "$work/j.json"
python3 computations/split_forms.py --edge "$work/j.json"
python3 computations/split_inverse.py "$work/j.json"
```

入力の有理数96個は16行6列の行優先で、今回は二つの文字空間を同じ枠で同定して使う。三次の交わりの次元、四次直線、切断階数と巡回式を検査する。添字付きの一辺の所属と、同じ関係を全位置で繰り返せることは別の条件である。検査の対象外や不適合はエラーになる。

孤立型では射影座標が [1:−3/7] として戻る。例外二鎖では符号 −1、倍率2に加え、添字付き形式を区別する平方類5の代表が戻る。`split_inverse.py` が出す `ordering_square` は固有平面が個別に定義される体を測り、例外二鎖で常に1である。この二つの平方類の役割は異なる。

## 二次拡大と十七乗根から作る

```sh
work=$(mktemp -d)
python3 computations/split_forms.py --jordan 1 -3/2 3 2
python3 computations/split_forms.py --cyclotomic 0 1 --export edge > "$work/q1.json"
python3 computations/split_forms.py --cyclotomic 0 3 --export edge > "$work/q3.json"
python3 computations/split_forms.py --edge "$work/q1.json"
python3 computations/split_forms.py --edge "$work/q3.json"
python3 computations/split_forms.py --cyclotomic 2 2 --export window > "$work/q2.json"
python3 computations/finite_rank_recognition.py --as-only "$work/q2.json"
```

`--jordan E V A B` の最後の二数で添字付き形式を指定する。二乗和が非零であることを要する。有理同型の判定には二乗和そのものの一致を要求せず、比が有理数の平方であるかを調べる。

`--cyclotomic J E` は複比六直線型 b=1 の通常表示を作る。J は関係空間上の中山の固定次元0または2、整数 E は十七乗根を三乗する元に対する指標の値で、4を法として読む。通常同型は J と E の両方、添字付き同型は E の偶奇で判定できる。上の二入力では通常の有理同型類は異なり、有理添字付き類は一致する。`--edge` がこの型で単独に報告する値は固定次元と中山位数であり、一般の巡回指標を出力しない。十七乗根から作った例は全指標の列挙ではない。[巡回指標の復元と二入力の比較](eighth-comparison.md)は任意枠の六関係で実行できる。

## 検算

```sh
python3 computations/verify_split_forms.py
python3 -m unittest discover -s tests -p test_split_forms.py
```

共通の基底変更と独立の二枠の変更を区別する。二鎖例外10例、孤立型5例を照合し、巡回拡大の6例では四位置へ順に作用させる群環計算と、共役和を先に取る計算を比較する。いずれも有理数と整数による厳密計算である。
