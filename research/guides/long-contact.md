# 片側直交の行列式と消滅次数

[片側直交の表示](../../sections/finite_long_site.tex)から[六次式と高次消滅](../../sections/long_site_contact.tex)へ進む。
一般被約性の[非零比の証明](long-small.md)より前の、ちょうど片方の対合が零の場合を扱う。

```sh
python3 computations/verify_long_site_contact.py
python3 scripts/replay_classification.py --extended --only verify_long_site_contact --run build/long-contact --bind-sources thm:long-site-contact
```

後者の保存先は未使用のものを指定する。三段目の元の行列は verify_long_site_slice の inputs、四錐の一般階数は verify_long_site_single の components で得る。

1. 整数係数で三関係の剰余を安定するまで繰り返す。六次式は中心座標の係数から復元する。最後の二行以外を並べ替え、全行列式に加え、左上十四次式を縁取る四つの小行列式を計算する。交叉の既約性は二つの外積による表示で係数の最大公約数から確認する。
2. 各行列から一成分ずつ規格化する。二行列が非零なら十六表示で十分である。十一次元の各表示で六次式を微分してから、共通の行列式と先行する座標を零にする。位数2の検査でだけ四錐の中に入る枝を除く。各分岐では因子の積を確認し、定数係数の一次式の解を残りの条件全てに代入する。ここまで標数零。
3. 一方の行列が零のときだけ、十一変数に線型切断を入れる。法101、乱数種461。各次数で斉次式全体の次元と評価階数を照合する。切断後の二次式の倍も一緒に評価し、最大の空間は792次元。標数零への移行は整数行列の階数下界を使う。

従来の大きな切断は保存してある。今回の別証明が置き換えるのは片側直交で階数6以上の底を絞る部分である。階数5以下と四段目の残差は従来通り次を使用する。

```sh
python3 computations/verify_long_site_single.py
```
