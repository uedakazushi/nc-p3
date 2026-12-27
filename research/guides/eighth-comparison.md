# 複比六直線型の b=1 の通常入力を比較する

[原稿](../../sections/eighth_comparison.tex)の二段の判定を有理数で実行する。入力は[通常表示の六関係](split-forms.md)で、16行6列を行優先にした有理数の配列を使う。両位置で同じ枠を取る。幾何学的に複比六直線型の b=1 の通常表示にならない入力はエラーになる。

## 一つの入力から指標を得る

```sh
work=$(mktemp -d)
python3 computations/split_forms.py --cyclotomic 0 1 --export edge > "$work/first.json"
python3 computations/eighth_comparison.py "$work/first.json"
```

`fixed_relations` は中山の関係空間上の固定次元 J である。`polynomial` と `generator` は、それぞれ分離的な四次多項式 p と三次以下の q の係数を定数項から順に返す。q は p の四根を巡回させる。各体自己同型がどの根にも q の何回の反復として作用するかが、4を法とする指標である。この例では十七乗根を三乗する作用が q の一回に対応する。多項式の係数は基底選択で変わるため、二入力の比較には次の手順を使う。

## 添字付き同型と通常同型を分ける

```sh
work=$(mktemp -d)
for e in 0 1 3
do
  python3 computations/split_forms.py --cyclotomic 0 "$e" --export edge > "$work/q$e.json"
done
python3 computations/split_forms.py --cyclotomic 2 1 --export edge > "$work/r1.json"
python3 computations/eighth_comparison.py "$work/q0.json" "$work/q1.json"
python3 computations/eighth_comparison.py "$work/q1.json" "$work/q3.json" --matrices
python3 computations/eighth_comparison.py "$work/q1.json" "$work/r1.json" --matrices
python3 computations/split_graded.py --eighth 2 1 0 --export edge > "$work/a.json"
python3 computations/split_graded.py --eighth 2 3 4 --export edge > "$work/b.json"
python3 computations/eighth_comparison.py "$work/a.json" "$work/b.json" --matrices
```

|比較の順|代数閉包上の通常同型|有理添字付き同型|有理通常同型|
|---|---|---|---|
|1|成立|不成立|不成立|
|2|成立|成立|不成立|
|3|不成立|成立|不成立|
|4|成立|成立|成立|

全て代数閉包上の添字付き同型は成立する。`indexed_square` は相対指標の偶奇を区別する平方類の代表であり、これが平方なら添字付き同型が成立する。さらに J が一致する場合、`graded_square` が平方なら通常同型も成立する。初めの比較では有理数体から見て添字付き同型に最小で二次拡大、通常同型には四次拡大を要する。第二の比較では通常同型を得るための二次体は √17 を添加した体である。

`--matrices` を指定すると、肯定された比較に対応する有理枠も返す。`indexed_frames` の二行列 F, G は第一入力を第二入力へ F ⊗ G で送る。`graded_frame` は一行列で両位置に同じものを使う。いずれも原始整数座標の4行4列を行優先で並べたものとなる。

## 検算

```sh
python3 computations/verify_eighth_comparison.py
python3 -m unittest discover -s tests -p test_eighth_comparison.py
```

二次式の両符号と三次式の階数、二乗和の判定との一致、十七乗根上の巡回の向きを確認する。二型の順序対と指標差の全16通りを検査し、復元した比較行列の可逆性と六平面の一致も照合する。
