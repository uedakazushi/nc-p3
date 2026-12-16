# 長い印の三段目と六次因子

[共通表示](../../sections/long_site_square.tex)から[六次式](../../sections/long_site_sextic.tex)へ進む。
両対合が非零の全比を扱う。比 −1 では四移動の二次係数が消える枝を使う。
ここでの四成分は三段目の係数行列の階数十以下の軌跡の最大次元成分である。

```sh
python3 computations/verify_long_site_sextic.py
```

1. verify_long_site_square の pencil から基底変更後の十六行十六列を作る。例外二値の行列は元の系からも照合する。FLINT の整数多項式環で三つのモニックな二次式による正規形を取り、列部分集合ごとに小行列式を再利用する。行順の符号を含め、分母を払った恒等式を検査する。
2. 六次式の平方と四つの十五次小行列式の整除を全係数で確認する。左上の十四次・十五次式について、二点族の試験多項式の最大公約数を取る。交叉では一次式の最高係数も掛けるため、消去不能な比を成功例に数えない。
3. 三つの階数一行列を外積で表し、六次式の中心一次部分と境界の制限を照合する。二十三候補での下界には分母を掛けた小行列式の最大公約数と両符号での直接検査を使う。四錐上の上界は有理関数体上で全行を消去する。次元評価には本文の余階数と曲線に沿う位数の議論も必要である。

共通表示の低階数の検算も含めた再現には未使用の保存先を取る。

```sh
python3 scripts/replay_classification.py --extended --only verify_long_site_sextic --only verify_long_site_square --run build/long-sextic --bind-sources thm:long-site-sextic thm:long-site-ten-cones thm:long-site-square
```
