# 連続二窓からの延長

[延長と添字保持同型](../../sections/cut_serre_criterion.tex)・[復元前の二切断](../../sections/graph_cubic_automatic.tex)・[対辺の小行列式と直線切断](../../sections/opposite_minor_spaces.tex)。

## 仮定を使う順序

三つの四次元空間上で六式ずつを入力とする。三次交差を U と書く。四次元でなければ標準AS延長はない。四次元なら U とその双対から作る標準テンソルを使う。与えた二辺の有限性は[任意の六平面の二行列判定](../../sections/unconditional_edge_finiteness.tex)で先に決められる。

- 一方だけが有限なら延長はない。ASなら点ファイバー条件によって全辺の次元が一致する。
- 両方正次元なら二切断が階数6であることを確認する。次に全四辺の前向き評価の三次式を調べる。[三次交差の自動性](../../sections/graph_cubic_automatic.tex)で有限Frobenius性を得てから、[正次元の十分性](../../sections/positive_rank_recognition.tex)で全次数へ進む。
- 両方有限なら純関係は延長を妨げる。両辺に純関係がない場合、三次交差の次元はそもそも4以下で、等号なら切断階数の二検査を省ける。両端の直線切断を調べるか、位置3で一方向の評価の三次小行列式が全三次式を張ることを確認する。これで四辺有限と[有限Frobenius性](../../sections/finite_cubic_automatic.tex)が決まる。さらに[有限側の全次数判定](../../sections/finite_rank_recognition.tex)を適用する。

二窓同士の同型判定には三つの基底変更を使う。全AS成分の被覆も通常graded分類も、二窓の切断階数が自動的に6となる証明には不要。全次数判定の有限側には被覆の有限部分が必要である。

## 数値の対照

~~~sh
python3 computations/verify_opposite_minor_spaces.py
~~~

有理数演算。四次までの行列式は、位置を一つ固定して全ての単項式を展開し、二点縮約から得る係数空間を各側と比較する。他方の点を (1,a,b,c) とし、次数 j で a,b,c は非負整数かつ和が j 以下を全て使う。次数 j 以下の二項係数多項式の積を基底にすれば評価行列は全次数順の単位三角行列なので係数空間を失わない。全位置・全サイズを非対称例と有限な対称例で検算し、可換例と退化例で最大小行列式も検算する。

[反対階数15の族](../../sections/rank_z_one_boundary.tex)の τ=1 では有限な両辺で関係行列の二次小行列式が21二次式を張り、純関係はない。それでも二つの残りの辺は有限ではない。共有位置の左右の三次式はともに階数19で、唯一の階数2の点での四次式の局所長は5となる。局所計算では極大イデアルの冪を加えて安定を確認し、外の長さ15を別に数える。ファイバーの直線を長さ5の有限スキームに置き換えない。

論文の全称命題は外冪・次数・二窓の縮約から証明する。計算例は境界で片側検査の省略ができないことに使う。一般の有理四テンソルに対する既存の実装は、入力が二窓の標準テンソルであるとは仮定せず、従来の四行列を使う。

入力の照合には次を新しい保存先で実行する。general_cut_tor は計算関数の定義だけを持つライブラリで、境界族の検算から quintic_d2_matrix を呼び出す。

~~~sh
python3 scripts/replay_classification.py --extended --only check_rank_z_one_boundary_family --only verify_opposite_minor_spaces --run /tmp/two-windows --bind-sources cor:opposite-minor-boundary
~~~
