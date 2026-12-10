# 被覆の構造と有限辺の補完

2026-12-08 / 数学版1758。閲覧案内。分類枝の被覆をこの案内で証明してはいない。

## 扱う問い

未処理の候補がどの領域にあるか、既知の辺・点スキーム・階数からどこまで復元できるかを調べる。枝の所属条件、親からの被覆、候補の全次数AS性、同型の必要十分性はそれぞれ別の義務である。

| 入口となる結果 | 正本 |
|---|---|
| 構成可能な全被覆候補の有限bar証明書 | [global_component_coverage.tex](../../sections/global_component_coverage.tex)、`thm:constructible-cover-finite-certificate`、`prop:bar-minor-cover-certificate` |
| AS成分の生成点と周期1 incidence | 同節、`prop:as-components-generic-points`、`cor:period-one-component-finite-certificate` |
| 一般周期4の75次元成分と周期1量子点の接続 | 同節、`thm:walsh-component-period-one-anchor` |
| 全標準AS窓の半安定性 | [all_as_semistability.tex](../../sections/all_as_semistability.tex)、`thm:all-as-semistable` |
| 純平方成分の全AS開・全indexed分類・全周期1 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:pure-square-full-as-classification` |
| Ore成分の単一重複量子商層と正規化チャートの二欠落 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`prop:central-pbw-ore-single-face-layer` |
| 正次元射影を持つ窓に関する判定 | [unrestricted_corridor_exclusion.tex](../../sections/unrestricted_corridor_exclusion.tex)、`cor:all-positive-dimensional-window-decision` |
| 被約有限辺の非零Gramに関する条件 | [submaximal_curve_double_quartics.tex](../../sections/submaximal_curve_double_quartics.tex)、`thm:reduced-finite-edge-invertible-gram` |
| 補完の行列式表示と例外因子 | [finite_edge_contact_quartic.tex](../../sections/finite_edge_contact_quartic.tex)、`thm:contact-quartic-exceptional-divisor-rigidity` |

## 現行課題を小さく始める例

主課題と具体的次手は `GLOBAL-005` / `as4-component-complement` から取得する。全graded像と四辺有限の既知被覆を入力に追加成分を調べる。単重み曲線の全母数の通過成分は `simple_weight_finite_windows.tex:prop:simple-weight-curve-all-component-germs`。T0123=Walshは同節 `thm:simple-weight-surface-in-walsh` で同定済み。有限な片側対称階数10の全AS所属は `finite_quartic_grassmann_windows.tex:cor:finite-rank-ten-as-in-walsh`。有限トーラス窓の全通過成分と、閉極限も有限な全非安定窓の被覆は `finite_torus_slices.tex:thm:finite-torus-all-component-germs` とその系。三次元接点の全族は `elliptic_tangent_windows.tex:thm:maximal-tangent-global-components`、量子閉極限の全有限窓は `finite_quantum_planar_fibers.tex:cor:finite-quantum-full-fiber-components`。中央二重曲線の非有限境界を含む全流入は `finite_torus_slices.tex:thm:double-middle-full-orbit-fibers`。非量子閉極限の三型還元は `finite_window_semistability.tex:thm:finite-nonquantum-closed-limit-reduction`。二平面型の全有限流入は `split_repeated_surface.tex:thm:split-repeated-exceptional-full-fibers` でWalshへ含めた。0123型も `simple_weight_finite_windows.tex:thm:simple-weight-closed-limit-gate` で全有限流入を被覆した。0112型の零中央枝排除と負重根枝の全有限流入は `double_middle_finite_windows.tex:thm:double-middle-closed-boundary-gates`。正重根族の全母数縮約と極端重量の例外は同節 `prop:double-middle-positive-extreme-weights`。全接次元65/77と有限流入の必要例外は同節 `thm:double-middle-positive-all-tangent-gate`。等比二点族の閉極限三母数への縮約と反対角への全有限流入は同節 `thm:double-middle-equal-closed-gate`。等比例外曲面の外での全接次元69以下と流入排除は同節 `thm:double-middle-equal-off-divisor-gate`。二例外底の全母数W所属は同節 `thm:double-middle-exceptional-bases-in-walsh`、二つの特殊表示を含む正重根族への全流入は同節 `thm:double-middle-positive-full-fibers`。等比例外曲面への全流入は同節 `thm:double-middle-equal-full-fibers`、全非安定有限窓の二成分被覆は同節 `cor:all-nonstable-finite-two-component-cover`。安定有限AS補集合と非有限AS域は課題カードを参照する。

安定補集合の入口で、`thm:reduced-finite-edge-invertible-gram` はGram核が零または可逆形式の一線であるという二分であり、非零性を保証しない。`thm:elliptic-edge-curve-quartic-entire-pencil` は一般の楕円三つ組を入力とし、任意辺の楕円認識を与えない。これらのstatementと直接証明は選択的に既読。さらに同節 `prop:finite-as-all-edge-gram-zero` はWの一般安定AS点でも四核が零となると証明した。非零Gramを一般ASへ強制する路線は採らない。未知成分が被約辺を含むことも未証明であり、非被約だけの成分やGram零を省かない。

非零Gramを持つ非両対称有限辺について、既知表示以外の補完が存在するかを一問にする。まず上のGramの定理と、同じ節の `cor:edge-double-curve-quartic-pencil`、補完表示の定理を読む。仮定が一致することを確認してから、自分が証明する残りの部分を定める。

楕円曲線の例外パラメータを具体的に扱う段階で、[elliptic_octic_curve_determinant_pencil.tex](../../sections/elliptic_octic_curve_determinant_pencil.tex)を追加する。曲線の復元や既知鉛筆の認証を使う場合は、それぞれの正本へ進む。この例は読込の開始範囲であり、完全な依存閉包ではない。

全体の枝の現状は機械可読の枝レコードを検索する。ファイル名によるモジュール分けを、数学的な分類木と混同しない。

滑らかな三文字切断からの補完は [finite_determinantal_marked_slice.tex](../../sections/finite_determinantal_marked_slice.tex) の `thm:k3-common-pencil-lagrangian-boundary` を入口とする。共通鉛筆はHilbertスキーム内のLagrange交叉で、非被約基底にも形式的臨界表示がある。最小Picard格子の非有限基底は固定因子l/hの二つの七次元像で尽き、固定l像は全点で退化行列の階数6/5となる。未除去の期待余次元を補完の有限性に使わない。有限基底を持つ交叉からのFrobenius認識、AS性、全補完像の既約性、未知成分での一般切断の滑らかさは別の義務である。

同節 `thm:k3-pencil-koszul-boundary-discriminant` と `computations/verify_k3_common_pencil_boundary.py` は24座標のKoszul複体から全切断の乗法を作る。固定l境界の一般点はnormal rank13で局所的に境界だけとなり、一般切断の階数5超平面は全56被約点である。全28小行列式・無限遠・辞書式平方自由性を厳密検算し、期待余次元から有限エタール持上げを証明した。境界rank6の全点が滑らかであるとはせず、残余全補完像は未分類。

同節 `thm:k3-boundary-all-pencil-open` は一般固定因子上の全残余鉛筆を同時にnormal13とする。`verify_k3_boundary_all_pencils.py` は二つの全三次小行列式係数行列224×56、224×165の全列階数を認証する。第一の条件は固定因子に依存せず、一般切断の全固定l境界のrank5表示は56点×Gr(2,4)と分かる。残余補完像の課題は `k3-common-pencil-residual` に保存し、全未知成分のK3切断を仮定しない。

周期1接点では `terminal_image_reductions.tex:thm:tn-all-parameter-smooth-walsh` が非分解三交差TN1の全vを滑らかなWalsh点とする。`four_cycle_quantum_component_germs.tex:lem:four-cycle-fourier-quotient` と外部入力検証器は四次巡回商を70/60/66/60行の四指標へ分ける。TN1は定数単元消去だけで余核7/3/7/3を得る。有限辺・被約性は不要。`terminal_image_reductions.tex:thm:en-all-parameter-smooth-walsh` はEN2全zとEN3両表示も含め、全点で唯一の通過成分Wを与える。EN2は一変数加群の積恒等式と行列式の最大公約数1で全特殊値を含む。`terminal_image_reductions.tex:thm:fsc-all-parameter-smooth-walsh` はFSCの全r!=0,1・全Wを同じ結論へ加える。単元消去後の第三指標は二変数辞書式消去、最後の指標は全5950二次小行列式で認証する。表示外の全AS境界は別義務。固定出典と入力再構成はBASELINEの対応二節。

`four_cycle_quantum_component_germs.tex:prop:four-cycle-character-tangent` は通常CY接次元11+c1を与える。同節 `cor:cy-character-separation` は滑らかなCY領域の指標を局所定数とし、異なる指標を持つ源の通常テンソル閉包交点をindexed特異点に限定する。`terminal_image_reductions.tex:cor:cross-ordinary-cy-smooth-germs` により非分解全表示域は通常18次元、FDC試験点は20次元で、双方のindexed周囲成分は76次元Walshとなる。FDC全AS域の通常CY滑らかさは下記で確定し、indexed滑らかさは未了。

`four_cycle_quantum_component_germs.tex:lem:four-cycle-rational-blocks` は有理係数の指標i,-iを120行192列へまとめる。`terminal_image_reductions.tex:prop:fdc-full-domain-rank-drop-gate` はFDC全域の四余核下界9/3/5/3と、indexed特異集合V(J1J2J3)、通常CY特異集合V(J1)を決定する。J1=(1)は下記で証明し、J2=J3=(1)は未証明であり、滑らかさの判定への還元と判定の完了を区別する。

`terminal_image_reductions.tex:thm:fdc-global-as-pencil` は全FDC域を失わない一次ペンシルを与える。同節 `cor:fdc-entire-singular-pencil-base` は全特異ファイバーの基礎を真の閉集合に限定し、その外の特異点数を236以下にする。`prop:fdc-smooth-entire-pencil` は基礎(2,1,1)の全AS直線を滑らかなWalsh点と認証する。全基礎の特異点不在は未証明。

同節 `prop:fdc-global-reduced-pencils` は全域の残余階数を9/16/17へ縮約する。`lem:univariate-localized-bounded-bezout` と `cor:fdc-full-pencil-finite-base-test` は全AS直線の滑らかさを37/65/69行の基礎係数行列の階数条件へ移す。全基礎での根基包含は未決であり、一本の全点認証を基礎開近傍へ自動延長しない。

`prop:fdc-cy-singular-codimension` はFDC通常CY特異逆像の余次元>=2と一般基礎の全AS直線の通常CY滑らかさを与える。全indexed特異性とは別である。選択10小行列式だけの被覆には滑らかな許容共通零点があるため、同じ単位イデアル計算を再開せず課題カードの追加chartへ進む。

`lem:fdc-delta-divisor-coordinates` と `thm:fdc-delta-divisor-smooth` によりFDCのDelta=0全AS域と四位置飽和像は滑らかなWalsh点と確定した。補集合の第一・第三をさらに縮約し、`cor:fdc-delta-open-closed-test` の全ファイバー判定は25/65/49行、特異点数上界は34/6となる。この三判定の第一は下記で完了する。

`cor:fdc-global-torus-coordinate` は削除二点による全基礎の座標同型を与える。`thm:fdc-all-ordinary-cy-smooth` はFDC全域の第一階数61と通常CYの滑らかさ・唯一成分を認証する。`thm:fdc-all-third-block-maximal` は因子集合排除と四つの例外グラフの階数認証から第三階数61を全点で証明する。`cor:fdc-indexed-two-block-test` の現行判定では中央の65行一条件だけが残り、全特異ファイバー外の点数上界は16である。全target被覆と区別する。
