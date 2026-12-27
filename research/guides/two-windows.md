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

## 正次元での別判定とその限界

両入力で両側の評価階数が全点で3以上であることを先に確かめる。三次交差内の四次元部分空間 D を使う。AS延長があれば三次交差がちょうど四次元で D に等しい。

* 片方の入力（位置0から1）が全ての曲線の次数を保つと分かっているとき、D の各非零元の位置2の支持次元だけを調べてよい。3以上なら切断階数6と全辺の両側の評価条件が従う。正次元なら全次数のAS性も従う。入力の共有位置で像の一致は仮定しない。
* 次数の仮定がないとき、D の非零元の両端の支持次元がともに3以上なら、D から位置0を代入して R₁ に送る行列の三次小行列式の空間を調べる。11次元以上なら必ず20次元で、全辺の評価と切断階数が揃う。10次元以下なら、両端の有理正規三次曲線と D 内の射影二次曲面が現れてAS延長はない。D の元の支持次元と、点を代入した D 全体の像次元は異なる。
* 標準有限Frobenius窓なら、後者の二次曲面は反対側の三次交差の次元9と矛盾する。四辺有限の場合の全次数判定は別に残る。

[本文の二分法と特殊化](../../sections/opposite_minor_spaces.tex)で使う有理数の対照は次で再現できる。

~~~sh
python3 computations/verify_window_scroll.py
python3 scripts/replay_classification.py --extended --only verify_window_scroll --run /tmp/window-scroll --bind-sources WINDOW-TEN-TWENTY
~~~

入力は三行四列三層を最終添字が最速の順で並べた36整数。疎な特殊化は三次交差の次元だけのために使い、両側評価の条件を満たさない。別の固定例では入力二辺で全三次式が生成され、反対の二辺で片側ずつ10次元となる。四つの三次交差は順に 4,6,9,6。可換例では全て4。例外で生じる二次曲面は三次交差の射影空間にあり、AS対象の点曲面の分類からは独立である。

## 共有位置と経路の計算

例外族でも二つの切断は常に階数6であり、上の「高々10」は10に等しい。共有位置での二つの射影像を重複込みで交わらせると、三点列は長さ20となる。長さ3以上の経路次元は4段ごとに20倍となる。得られた四辺の関係空間を四周期に並べた二次代数についての主張である。

~~~sh
python3 scripts/replay_classification.py --extended --only verify_window_scroll --only verify_twisted_cubic_residual --run /tmp/window-residual --bind-sources WINDOW-TWENTY-GROWTH TWISTED-EMBEDDED-SIX
~~~

verify_window_scroll の double_site で四つの係数行列を固定した。両方向で三行四列の核を取り、随伴行列の第一行から反対の核の二次曲線条件を得る。次数と最大公約数により無限遠点も含めて共通因子を調べる。二十次式の根は二重根一つと単純根十八。経路の計算では、前段までの関係を商にしてから最後の二文字に関係を挿入し、各始点から長さ7まで表と照合する。全次数の証明は[二窓の末節](../../sections/opposite_minor_spaces.tex)の束の計算を使う。

[有理正規三次の残余六点](../../sections/twisted_cubic_residual.tex)は一辺で純曲線の両射影が有理正規三次となる別の問題である。verify_twisted_cubic_residual は二式の恒等式と重み計算を検査する。埋込み点での残余イデアルと平面切断の同型は本文の吹上げで証明する。全辺の点ファイバー条件を満たす標準有限Frobenius窓では、六点全部が曲線から離れる場合は微分の捩れ長に反する。

## 有理正規三次の全軌道

[正規形と全軌道](../../sections/twisted_cubic_two.tex)の最後を使う。二次超曲面で Δ=(e²−b²)(e²−h²) が非零ならASである。e=0では割線も加わる。孤立長は端の二係数の非零個数。純部分が有理正規三次の場合、ほかに三乗根の例外が一類だけある。二次超曲面上の周期1点と例外は安定群も通常逆像も異なる。

~~~sh
python3 computations/verify_twisted_cubic_domain.py
python3 scripts/replay_classification.py --extended --only verify_twisted_cubic_domain --only verify_twisted_cubic_two --run /tmp/three-orbits --bind-sources TWISTED-DOMAIN-COMPONENTS TWISTED-DOMAIN-LIMITS
~~~

二平面の式は有理数係数の恒等式と D=0 での剰余で検算する。例外は ω²+ω+1 での剰余を使う。両切断の階数が6で保たれる素点 (13,ω−3) で左右核から接空間の方程式を作る。標数零の階数下界181と楕円八次被覆型の次元を併用する。有理数の十例は独立な判定器との比較用であり、開条件の全称は平面の直線と二割線の議論による。

孤立長2の安定性は四単根上の二次核で判定する。孤立長0では24置換と四つの追加係数が対角トーラスの閉軌道性を与える。半安定開内の真の軌道特殊化は同じ射影三係数で孤立長1から0への一通り。
