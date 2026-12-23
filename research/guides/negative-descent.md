# 負交換の一辺と代表の定義体

[一辺とノルム](../../sections/negative_descent.tex) と [一般類の最小次数](../../sections/negative_index.tex) の計算を行う。標数零で、幾何学的な同型類は代数閉包上で比較する。実装の数値入力は有理数で、分数には 5/2 のような記法を使う。

### 五つの不変量とノルム

```sh
python3 computations/negative_descent.py
python3 computations/negative_descent.py --parameters 5 2 3 7 3
python3 computations/negative_descent.py --norm-family -1 -2 2 1 1 1
python3 computations/negative_descent.py --norm-family -1 -2 1 1 2 1
python3 computations/negative_descent.py --norm-family -1 3 1 1 2 1
```

`--parameters` は a, b, c, d, z の順。z det(A) (z−1) が非零なら、[有限群商](../../sections/incidence_generic_periods.tex) の座標 s, u, v, h, j と正則性を返す。正則なら幾何学的最小周期と Walsh 所属も返す。z=−1 も含む。最初の検算では二切断の射影接次元64と四枠の軌道次元60、一辺の二枠だけの階数30と四母数を加えた階数34を得る。

`--norm-family` は δ, z, x, y, u, v の順で a=x+y√δ, b=u+v√δ, c=z(u−v√δ), d=x−y√δ を使う。定理の安定群の位数4の十分条件を検査する。上記三例の周期は順に1, 2, 2。最初の二例には実代表がなく、最後には実代表がある。有理代表は三例とも存在しない。`required_norm` は解くべき方程式 m²−δn²=z を示す。ノルム方程式の可解性の一般判定は行わない。

### 四通りの入力からの出力

```sh
python3 computations/negative_descent.py --parameters 5 2 3 7 3 --export edge
python3 computations/negative_descent.py --norm-family -1 2 1 1 2 1 --witness 1 1 --export edge
python3 computations/negative_descent.py --transpose 3 2 3 4 --export window
python3 computations/negative_descent.py --quartic 3 4 2 3
python3 computations/negative_descent.py --quartic 3 4 2 3 --export edge
work=$(mktemp -d)
python3 computations/negative_descent.py --quartic 3 4 2 3 --export window > "$work/negative.json"
python3 computations/finite_rank_recognition.py --as-only "$work/negative.json"
```

`edge` は16行6列の有理数の文字列96個を行優先で、`window` は最高テンソルの原始整数座標256個を語の辞書順で返す。最後の出力は `true`。ノルムの例で与える証人は (m,n)=(1,1)。`--transpose` は a=1 として z+1/z, b+c, (b−c)/(z−1/z), d を使う。

`--quartic` の入力は ρ=h+1/h, R, Y², V² で、h²=z。ここで h は上記の商の座標とは別の平方根である。ρ(ρ²−4)Y²V² が非零で、復元した A が可逆かつ例外直線の外にある場合に使う。3, 4, 2, 3 の例で三つの平方根は √5, √2, √3 となり、基底変換で全て消える。次数4の主張は有理商の関数体上の一般類に対するもので、個別の有理値ではより小さい体で代表を持つ場合がある。

### 検証の範囲

```sh
python3 computations/verify_negative_index.py
python3 -m unittest discover -s tests -p test_negative_descent.py
```

四つの固定基底、三つの共役交換、第一辺での射影的な積と二符号、四元数代数での256個の積と64個の共役を記号計算で検算する。次数の下界には本文の降下と付値の証明も必要である。テストでは、有理例で一辺と四窓の一致、四窓のAS判定、端の値を含む有限個の代入で八直線・周期・Walsh 所属との照合も行う。
