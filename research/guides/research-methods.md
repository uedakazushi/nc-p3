# 認識・局所計算を再利用する際の方法上の注意

2026-12-04 / 現行版。

必要な対象を扱うときに読む方法と障害の入口である。課題の優先順位や未解決の一覧はSTATEを正本とし、本書の道具をすべて実行する指示とはしない。正確な仮定・記法・証明はリンク先にあり、証明の記載と今回の検証は別状態である。全体の主張規約は [claim-conventions](claim-conventions.md)、数学的な設計は [classification-methods](classification-methods.md) を参照する。

## 二窓と全次数AS認識

[二窓のExt表示](../../sections/two_window_ext.tex) と [点加群によるSerre検査](../notes/point_serre_test.tex) の右加群規約では、大域次元3以下の切断代数 `B` に対し

\[
F=(\nu_B[-3])^{-1}=\mathbf R\operatorname{Hom}_B(DB,-)[3].
\]

純粋性を保つ段階で `M_0=B`、`M_{m+1}=Ext_B^3(DB,M_m)` とすると、全次数条件は各 `m>=0` の `Ext_B^q(DB,M_m)=0` (`q=0,1,2`) に帰着する。途中の反復が純粋であることを確認する前に、通常の加群の行を次の導来反復へ代入しない。

- [head前処理](../../sections/head_linear_resolutions.tex) は縮約Ext表示を使用する条件を確認する。失敗はAS延長の障害であり、成功だけではAS十分条件にならない。
- 実装 [head_reduced_ext.py](../../computations/head_reduced_ext.py) の `HeadReducedExt.verify()` を省略しない。符号・左右・始点を既知の対照入力と揃える。
- [有限四辺の五次正確性](../../sections/finite_quintic_exactness.tex) では五次H3の自動消滅とH2を区別する。H2縮約行列の列数は反対対の同定に依存し、一律24列ではない。五次までの正確性を全次数正則性へ拡張しない。
- 有限次元性、パラメータ空間の有限型性、四周期性から一様有限判定次数は従わない。有限次数の正確性が与える開集合の下降列はNoether性だけでは安定しない。正確な議論は [研究ノート](../notes_ja.tex) の `sec:as-constructible-cutoff` にある。

既知の量子・対称CI・Ore族、非Koszul境界は規約と実装の対照入力になる。七次を超える伝播を具体的に検討するときの一つの候補は内部次数8の二回戻り成分だが、検査次数の増加自体を目的にしない。

## 有限証明書と動く加群族

[有限型フィルトレーション](../notes/finite_type_filtration.tex)、[動く族の証明書](../notes/moving_family_certificates.tex)、[導来Koszul証明書](../notes/derived_koszul_certificate.tex) は入力と閉性の条件が異なる。ある証明書のクラスが一つの枝を覆うことと、全AS対象にそのクラスの証明書があることは別の義務である。

[楕円商の障害](../../sections/elliptic_quotient_filtration_obstruction.tex) と [斜Koszulの障害](../notes/elliptic_skew_certificate_obstruction.tex) では、楕円曲線上の無限軌道を持つ点加群が固定有限集合による認証を妨げる。この障害をAS性そのものの否定にせず、必要なら点加群が動く族へ入力を拡張する。`Sigma_s`、`Lambda_r`、`Q_r`、`K_r`等の認証クラスの間の包含・一致は、それぞれの定義と証明で確認する。

[フィルトレーションの成長グラフ](../notes/filtration_growth_graph.tex) の層と、単に有限個の加群を書き並べたデータを区別する。証明書の生成集合を変えるときは、反復・完全列・成長を閉じる条件も更新する。

## 有限辺の補完と例外層

[有限辺補完のノート](../notes/finite_edge_completion_search.tex) の巡回チャートを使う場合、固有値が相異なることを追加仮定しない。六行九列の必要条件、非零小行列、物理座標と元の添字を保持する。`P`を先に選ぶ方法も同じ階数降下を解く必要があり、一般 `P` の無制約探索に置き換えない。

固定 `F` の `rank Z1` では、等核平面の必要作用素と中央可換対の全中心化環を使う。個々の中央行列が巡回であるチャートの変数数を、非巡回境界へ流用しない。指定した非可換対の不存在は、枝全体の不存在ではない。

[平方零中央代数の排除](../../sections/rank_z_one_square_zero_exclusion.tex) と [rank Z1境界](../../sections/rank_z_one_boundary.tex) は、適用する入力と成長商を明示して再利用する。一般係数で割った小行列式や分母の零集合は残余へ戻す。ある点を通る全アフィン直線の排除を、非線型変形の排除へ強めない。

一般の被覆では、所属条件の添字保持同型不変性と親を覆うことを別に示す。点・線スキームや低い費用の不変量は同型候補を絞る道具であり、復元定理なしに完全不変量にはならない。

## 局所幾何で保持する入力

三次核・導手・二十印の計算は、実窓の反対根の十成分独立、整八次、指定二十印、四窓条件をそれぞれ入力にする。階数一軌跡と指定二十印、実因子と線型同値、正規化上の切断と原対象への導手降下を混同しない。

重根、無限遠中心、零母数の衝突、同母数での非同次jet、非被約繊維を残す。単一のpinch模型の欠損、二重直線のサイクル、固定列の被約性だけでは全配置を排除できない。正規性・三本目の関係・完全交叉の高さ・生成・可逆性・直像を仮定する判定は入力ごとに確認する。

[同母数の留数条件](../../sections/sectional_seventeen_cubic_cone_genus_two_joint_coincident_residue.tex) では値接合と一次jetの接合を区別する。[動くjetの幾何](../notes/cubic_cone_genus_two_moving_jet_geometry.tex) の反例は、スカラー模型から一般接合へ条件を移す際の対照になる。

### 四次式の上界と特殊化

[三生成台を含む四次上界](../../sections/finite_quartic_high_generator_bound.tex) と [二次曲線上の印と四次支持](../../sections/finite_conic_marks_and_quartic_support.tex) では、非巡回像上の印数 `m_2` と三生成台の像上の印数 `m_3` を別に数える。正確な幾何学的仮定の下で用いる上界は

\[
\dim I_4\le m_3+\max(5,m_2),\qquad
\dim V\le\operatorname{rank}j_C^1+m_3+\sigma(m_2),
\]

\[
\sigma(m_2)=
\begin{cases}
0 & m_2\le5,\\
1 & 6\le m_2\le8,\\
m_2-7 & m_2\ge9.
\end{cases}
\]

純射影先四次式の不存在には整八次像を用いる。高次関係が未確定の原始模型では全次数三生成台への包含を使い、実窓における一致には低次表示の補題を使う。

原四次核の五次元部分空間のヤコビアン従属性はGrassmann多様体上の閉条件として扱う。固有射で特殊化するのは「そのような部分空間の存在」であり、一般枠の独立性そのものではない。全四次空間のjet階数四上界へ強める議論には有理数上の反例があり、[研究ノート](../notes_ja.tex)に保存されている。

### 残余二次式の座標条件

[有限残余根](../../sections/sectional_seventeen_cubic_cone_genus_two_ramified_residual_roots.tex) の原始模型で、節点 `epsilon=1`、尖点 `epsilon=2` とする。残余式を `q(z)=z^2-mz+n` と書くと、二次までの階数一台を支配する条件には `m=P=0` が現れ、

\[
P=(n+\tau^{2\varepsilon}v)^2+n\tau^{2\varepsilon}(u-w)^2
 =\operatorname{Res}_z(z^2+n,z^2+\tau^\varepsilon(u-w)z-\tau^{2\varepsilon}v).
\]

節点では `v=uw-r/tau`、尖点では `r=1`、`w=1-1/tau-u` の入力を使う。これらを独立な一般母数と扱わない。残余根・分母の例外値、原一次・二次枠と全関係の区別は [再現ガイド](reproduction.md) と対応節で確認する。

### 共同二重中心と二自由鎖

[共同二重中心の原入力](../../sections/sectional_seventeen_cubic_cone_genus_two_cusp_double_joint_zero_source.tex) の核は `(tU,V,t^2V,t^3V)` であり、共同単純点の核で代用しない。後続単純中心数 `n_0` に対し `d=2-n_0/2` とすると、原有限双対と逆形式は

\[
\theta=t^d/R_d(s,t),\qquad R_d(1,t)t^{-d}dt\wedge dU.
\]

`n_0=0` の通常タクノードでは共通母数 `u=tU` に関する二つのRosenlicht条件を分ける。先頭二重極が強制する相反鉛筆 `〈U^2+aV^2,UV〉` (`a!=0`) の条件は、付着点の分岐条件と異なる。一次下降は `(B_1,C_1)^t=J(A_0,B_0)^t`、`A_1`は自由で、第二留数は `j_12+j_21=-rho-tau` または `-2rho` を与える。各記号と七チャートは正本を参照する。

[二自由鎖の末端条件](../../sections/sectional_seventeen_cubic_cone_genus_two_cusp_double_joint_free_terminal.tex) では `n_0=2,4`、`xy(x-y)(x+y)!=0` を保持する。値接合の `beta=y/x` は自由母数ではない。原次係数差

\[
D(z)=C_y(\alpha/\delta-\beta z)-\beta^2C_x(z)
=(d_0+d_1z)A+(e_0+e_1z)B
\]

に対する第二留数は

\[
d_1/\delta+e_0=\beta(1-\beta)R'(0)/R(0)
\]

である。両鎖長の原係数と束因子から得る条件であり、衛星型へそのまま移さない。

[衛星型六切断の射影](../../sections/sectional_seventeen_cubic_cone_genus_two_cusp_double_joint_satellite_two_six_projection.tex) では中心が `P^5` の直線である。五切断の点中心向け上界を直接適用しない。linear型の正規性とsquare型の非正規性を区別し、正規性を仮定する基準を後者へ移すときは追加の証明が必要である。これらの模型の記載は、当該枝が現在未解決だという表示ではない。

## 既知族・特殊化を比較する方法

特定の倍率・水準・剰余での認証と全母数の定理を区別する。階数15族の全通常点を扱う際は [全通常点の正則性](../../sections/rank_fifteen_all_ordinary.tex) を先に確認し、個々の素数・円板・付値領域の計算を現在の未処理課題として再列挙しない。極の模型の正本は [pole fibers](../../sections/rank_fifteen_pole_fibers.tex) にある。

一般に、付値不等式の厳密不等号領域・等号境界、剰余標数、座標単元性、選んだ中心単項式の基底を分けて扱う。固定した列が一つの特殊ファイバーで失敗しても、座標交換や別の単元小行列式が使える場合がある。基底の変更を無断で全特殊化へ延長せず、適用域と残余因子を記録する。

量子族・Clifford点・Ore族・対称枝・非対称枝のパラメータ数、同型類の像の次元、接空間次元、既約成分次元は別である。必要な同型条件、低次一致、点スキームの一致を十分条件へ強めない。正規形の局所チャートから全被覆へ進むときは、分母ゼロ・非半単純・非被約・例外の重複を独立な義務として保持する。
