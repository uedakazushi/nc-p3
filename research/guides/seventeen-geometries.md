# 17成分の圏と古典幾何

2026-12-28 / 命名第1版。[名称・記号と由来](../../sections/component_names.tex)は主稿第1節に従う。Gaussian型とEisenstein型の添字は正則微分の倍率で、反対代数への移行で逆数になる。

[GEOM-015](../results/tasks.json) の成分別の見取り図である。
[成分表](../../sections/global_as_orbits.tex) の順に、複素数上の全AS点で
構造層・シフト・例外列を指定しない共変線型アーベル圏同値を考える。
添字付き同型の被覆と判定は17成分で得られている。表の次元は一般の有理商の次元で、
零でも境界の類数が一とは限らない。[全域の周期](../../sections/all_component_periods.tex)、
[交叉](../../sections/component_nerve.tex) と [標準対象の復元](../../sections/intrinsic_category.tex) を併用する。
[全域の両側Noether性と整域性](../../sections/category_domains.tex) により、複素点では全行で圏同値は起点を忘れた添字保持同型に一致する。
[任意の可換 Noether 複素代数上の標準 AS 族の両側 Noether 性](../../sections/affine_noetherian_all.tex) により、底変更後の尾部の圏もアーベル圏になる。
従って周期1の行では添字保持類そのものが戻る。各成分の所属と交叉も圏から決まる。
圏の欄で「全域」は幾何点に関する証明がある範囲を指す。査読や独立監査は含意しない。
候補や作業稿はその旨を記した。座標の一致だけで幾何からの逆構成を済ませない。

[十七成分の往復と貼合せ](../../sections/geometric_classification.tex)に各行の許容条件、同一視と証明への入口をまとめた。以下の表の幾何には参照先の条件が付く。
複素点の分類は全行で境界を含む。最後の二列では今後比較する問題とその優先度を示す。
成分名のリンクから、幾何的な復元の条件や交叉の証明をたどれる。
有界導来圏の共変な複素線型三角同値が存在する条件もこの表で判定できる。
各関手の決定や、任意の底上の族の分類は別の問題である。[局所環上の復元と微小変形](seventeen-geometries.md#局所環上の復元と微小変形) も参照。

## 17成分に共通する使い方

* [主稿の成分表](../../sections/geometric_dictionary.tex) には一般の自己同値群の次元と全ての最小周期を記した。移動量零の群を取り、自然同型で割っている。
* 各行のデータから圏を作り直し、交叉で別の行のデータと比較するには [偏極 K3 と種数 11 の曲線の入射](../../sections/product_links.tex) を使える。[抽象的な弱 Fano 多様体一つ](../../sections/product_weak_fano_recovery_four.tex) でも比較できる。
* [閉じた部分族の比較](../../sections/geometric_dictionary_subsets.tex) には、一般型曲面と種数 181 の曲線のモジュライ空間を使える。対応する既約成分の次元差は 153 で、閉包に含まれる圏から元の部分族が復元される。モジュライ空間への包含を残す。
* [十七次元多様体への埋込み](seventeen-geometries.md#非可換射影三空間の導来圏の埋込み) では起点を保つ圏と多様体の変形が一致する。[二束を交換するフロップ](seventeen-geometries.md#二束の交換とフロップ) で逆向きの圏も比較できる。
* [有界導来同値の判定](../../sections/derived_all_components.tex) と [同値関手、整数移動と障害類](../../sections/geometric_stack.tex) では対象とする射が異なる。前者は全ての導来同値関手の記述までは与えない。
* [曲線と点を全て除いたアーベル圏](../../sections/divisor_class_equivalence.tex) には移動も階数も指定しなくてよい。元の圏の同値とその間の自然同型がそのまま戻る。
* [次元一以下を除いた三角商と反標準移動の正冪](../../sections/octad_hartogs_inverse_class.tex) だけでも、全十七成分で元の無標識アーベル圏の同値類が決まる。[復元は合成を保つ](../../sections/octad_absfun_law.tex)。
* [全 PI 点の無標識の圏](../../sections/divisor_brauer_class.tex) は射影中心と関数体上の Brauer 類で分類できる。[対数 Fano 性と全単射の証明](seventeen-geometries.md#余次元一の圏と直線) を参照。

## 十七成分の評価

| 成分 | 次元・添字付き分類の手掛かり | 圏の到達点 | 幾何データと残る本質的な問題 | 価値・優先度 |
|---|---|---|---|---|
| $\mathrm{Tet}$ [四面体型](seventeen-geometries.md#四面体型と対数表示) | 3、量子閉軌道と対数型の退化 | 周期1。閉代表、貼合せと可換点上の全類 | [閉代表の種数 23 の偏極 K3](seventeen-geometries.md#量子鉛筆と十四成分の境界)、長さ四の双対スキーム、平面七点。[偏極を忘れた一般の K3 と可除環](../../sections/quantum_period_inverse_category.tex)。[PI の量子多項式型は中心と分岐のトーリック性](../../sections/divisor_toric_class.tex)。[対数型の七点と自己双対偏極](../../sections/plane_node_cuspspin_class.tex)、[実乗法と種数二曲線](../../sections/septic_two_realcurve_theta.tex)、[三成分の交叉と二捩れの貼り合わせ](../../sections/septic_two_join_exchange.tex)。非閉類での双有理判定 | 高。K3と双有理変換を結ぶ |
| $\mathrm{QC}$ [二次錐型](seventeen-geometries.md#二次錐と切断) | 3、三係数の量子壁とその閉包 | 周期1。共鳴と可換点を含む | [三切断の種数 3 の K3](../../sections/ore_quartic_class.tex)、[六つのWeierstrass点の順序](../../sections/ore_markedsix_bijection.tex) と[合流での逆構成](../../sections/ore_sixcollision.tex)。[三次曲面の八圏](../../sections/ore_eightclasses_count.tex) と[二偶シータ標数](../../sections/ore_eventheta_cubic.tex)。[固定母線の三型](../../sections/ore_fixedmark.tex) と [二つの楕円商を持つ種数二曲線](../../sections/ore_biquotient_curve.tex)。[II型は一面](../../sections/ore_endselect_intrinsic.tex)、[III型は印なし](../../sections/ore_outer_recovery.tex) で固定母線第一型を復元。固定点の合流でも [II型の対](../../sections/ore_parapair_class.tex) と [III型の一枚の有理曲面](../../sections/ore_paracap_surface.tex) が内在的。複数の境界を通る族 | 高。二捩れ点付き楕円四次型・楕円八次被覆型・七次の幾何との関係 |
| $\mathrm{Sk}$ Sklyanin型 | 2、安定域と量子・可換の二境界型 | 周期1。[全域で添字保持類と一致](../../papers/elliptic-equivalences.tex)。[完全交叉と一般Jacobi多様体で全域](../../sections/square_picard.tex) | 種数一の偏極曲線と非零点、または平面と直線、空の指定。[正規化の吹上げと交叉の族](seventeen-geometries.md#純平方の極限と楕円八次被覆型)。三枝の貼合せを越える圏の族の降下が課題 | 中。反転との交叉が二捩れで読める |
| $\mathrm{CP}$ [三次曲面鉛筆型](seventeen-geometries.md#三次曲面鉛筆型と古典曲面) | 7、[巡回三次と中心一次拡大](../../sections/all_component_periods.tex) | 周期1。[全域の圏と八交叉](../../sections/cubic_boundary.tex) | 三重曲線、二十七直線、E6。[特異な接触曲線の楕円商](../../sections/cubic_four_singular.tex)、[可約で二圏が残る一点](../../sections/cubic_four_splitmark_class.tex)、[エタール正規化で圏は一つ](../../sections/cubic_four_etalezero_class.tex)。[点付き正規化からの復元](../../sections/cubic_normal_split_all.tex)、[二十七直線の写像](../../sections/cubic_direction_map_inverse.tex)。[正規化と交点対応には高々三圏](../../sections/cubic_incidence_kernel_class.tex)、[楕円三点のモジュライ](../../sections/cubic_incidence_moduli.tex)。[連結なら写像から復元](../../sections/cubic_incidence_orbit_inverse.tex)、[巡回三次と楕円曲線の一点](../../sections/cubic_four_division_point.tex)。[一点と二次微分による圏の分類](../../sections/cubic_four_form_class.tex)、[三等分の四方向](../../sections/cubic_four_tate_curve.tex)。[節点の複比](../../sections/cubic_four_node_category.tex)、[巡回形の全退化](../../sections/cubic_four_sign_summary.tex)。非巡回形での分岐値からの復元 | 高。楕円曲線と接触配置を比較 |
| $\mathrm{P}_{7}$ [平面七点型](seventeen-geometries.md#平面七点と二重平面) | 6、[三変数の二次導分](../../sections/polynomial_pullback_component.tex) | 周期1。[全域と固定因子の逆構成](../../sections/plane_seven_category.tex) | 長さ七の平面スキームと固定因子。次数2の del Pezzo、[既約節点の接触直線](../../sections/plane_node_contact_inverse.tex)、[一尖点の奇シータ標数と非零二捩れ](../../sections/plane_node_cuspmark_class.tex)、[二枝の合流](../../sections/plane_node_cusplimit_flat.tex)。特異曲線のPrymと標数の比較 | 高。E7と種数三の幾何 |
| $\mathrm{Exc}$ [例外型](seventeen-geometries.md#例外型の境界) | 0、例外稠密軌道と一母数族を含む境界 | 周期1。[有理正規曲線、平面、中央で全域](../../sections/exceptional_curves.tex) | ねじれ三次と切断、種数一・二の曲線、平面と中心的な境界。異なる成分からの退化を比較 | 中。例外軌道からの特殊化 |
| $\mathrm{Q}_{30}$ [30節点四次三様体型](seventeen-geometries.md#30節点四次三様体型と偏極k3) | 15、中心四次と二重被覆を含む | 周期1,2,4。中心とBrauer類で全域 | [偏極 K3 と Weyl 軌道](../../sections/walsh_adeinverse_class.tex)。[楕円五次の合流と二曲線](../../sections/walsh_twinsopen_total.tex)、[取替えを許す圏の楕円曲線](../../sections/walsh_twinsgauss_classes.tex)、[モジュラー曲線](../../sections/walsh_twinslevel_modular.tex)。有理曲線を含む場合の同時復元 | 高。周期の特殊化 |
| $\mathrm{O}_{8}$ [楕円八次被覆型](seventeen-geometries.md#楕円八次被覆型と二次式商) | 14、反対階数8と6 | 周期1,2。反対階数別に全域で復元 | 種数一の完全交叉と二束、Enriques曲面と偏極。[被約商は全五型](../../sections/octad_all.tex)で[導来同値も同じ分類](../../sections/octad_entire.tex)。[底を忘れた完全複体で非被約まで](../../sections/octad_abscenter_class.tex)、[一般点だけなら高々三類](../../sections/octad_galadd_counts.tex)。整な有限位数なら[一つの Brauer 類付き Fano 三次元多様体](../../sections/octad_fanoclass_result.tex)。[各同値による全二次式商の一斉移送](../../sections/octad_absaction.tex)。[二三角形の十の商を同時に実現](../../sections/divisor_switchmark_quotient.tex)。余次元一で消える自己同値の群 | 高。[安定非有理性](../../sections/octad_unramified_simple.tex) と圏の比較 |
| $\mathrm{Q}_{4,2}$ [二捩れ点付き楕円四次型](seventeen-geometries.md#二捩れ点付き楕円四次型の七層) | 4、二移動と七種の閉代表 | 周期1,2。[全域で起点の偶奇を除き分類](../../papers/elliptic-equivalences.tex) | 楕円四次、安定種数二曲線、Kummer曲面とBrauer類。[楕円域と四次切断の対応](../../sections/divisor_negativeline.tex)、[最小周期一の四捩れ](../../sections/ore_fourtorsion_category.tex) と [種数二のレベル四](../../sections/ore_levelcover_jacobian.tex)。異なる退化の族での同一視 | 中。七層の比較から族へ |
| $\mathrm{H}_{6}$ 調和六直線型 | 1、母数 m と二交点 | 周期1。[全域で全同値まで復元](../../sections/mixed_category.tex) | 調和な四点を含む六直線と二線束。閉路の輸送から母数が戻る。三重点が二つなら複比六直線型の曲線と一致する。[一般点では母数の平方](../../sections/bell_mixed_division_sign.tex) が残る。[PI 域の分岐付き中心からの認識](../../sections/divisor_sixlines_class.tex) と [体積だけで決まる中心](../../sections/divisor_bellvolume.tex)。PI 点から無限位数への変化 | 中。二つの交点が他の幾何を結ぶ |
| $\mathrm{X}_{6}$ 複比六直線型 | 1、b と逆数、境界の二類 | 周期1,2。[全域で曲線と全同値を復元](../../sections/extra_category.tex) | 二本の直線と四本の結線。複比の和は二、起点は二つの二捩れ点の一方。[種数一の二重被覆と多角形](seventeen-geometries.md#複比六直線型の中心と分岐)。[双有理分類](../../sections/bell_division_inverse.tex) で二境界が合流。圏の自己同値と可除代数の自己同型の差 | 中。楕円曲線と Brauer 類を結ぶ |
| $\mathrm{Eq}_{5}$ 等調和五直線型 | 0、閉軌道一つ | 周期1。[全域で五直線から復元](../../sections/isolated_category.tex) | 三捩れと二つの等調和点。どちらか一つの横断方向で失った一関係を回復できる。横断方向の選択を比較。[等調和曲線の二鉛筆からも復元](../../sections/isolated_grid_pencils.tex) | 後続。被約化の限界と復元を証明 |
| $\mathrm{Bi}_{7}$ [双楕円七次曲線型](seventeen-geometries.md#双楕円七次曲線型と二次同種写像) | 5、二つの中心の交換 | 周期1,2。[全域で全同値まで復元](../../sections/septic_category.tex) | 種数一曲線、二捩れと切断、二点付き種数五の標準曲線。[正準次数 44 の割線曲面と一点](../../sections/septic_secant_category.tex)。[二節点の三百六十類のモノドロミー](../../sections/divisor_signs_group.tex) と [三十二直線](../../sections/divisor_kuquad_action.tex)。特異Prymでの標識の復元 | 高。Sklyanin型と楕円八次被覆型の共通部分への全射、調和六直線型との交叉 |
| $\mathrm{G}_{-i}$ Gaussian型 | 0、閉・開各一類 | 周期1。[全域で全同値まで復元](../../sections/elliptic_fixed_curves.tex) | 位数4の自己同型の二固定点を結ぶ二次曲線と楕円曲線。二直線への退化が分裂。積を独立に特殊化したときの余分な点を除く条件 | 中。拡大を接線から復元 |
| $\mathrm{G}_{i}$ Gaussian型 | 0、閉・開各一類 | 周期1。[全域で前行の共役な倍率](../../sections/elliptic_fixed_curves.tex) | 三次偏極と二次曲線。二取付点の接線から頂点を復元。共役な族と比較 | 中。複素共役で変わる幾何 |
| $\mathrm{Ei}_{\omega^2}$ Eisenstein型 | 0、閉一類 | 周期1。[全域で全同値まで復元](../../sections/elliptic_fixed_curves.tex) | 位数3の自己同型の三固定点から共通の頂点への結線。種数三の可約曲線と線束。標識忘却の対称性。[三圏を結ぶ次数二と三の線束](../../sections/isolated_grid_three.tex) | 後続。全域で往復 |
| $\mathrm{Ei}_{\omega}$ Eisenstein型 | 0、閉一類 | 周期1。[全域で前行の共役な倍率](../../sections/elliptic_fixed_curves.tex) | 三次偏極、位数3の自己同型と三直線を持つ曲線。固定点は非共線。共役な配置と比較。[共通の一般点を持つ三類](../../sections/isolated_triangle_full.tex) | 後続。前行と同じ証明 |

末尾四行の符号と原始根の対応は固定していない。[内在的な四成分](../../sections/intrinsic_elliptic_splits.tex)と
[位数の比較](../../sections/ternary_direct_cover.tex)が与えるのは各位数で順序のない二成分である。

## 独立稿を使う範囲

* Sklyanin型と二捩れ点付き楕円四次型では [楕円稿](../../papers/elliptic-equivalences.tex) の `th:pure`、`th:negative`、`th:all-classes` を区別する。楕円域の二束の商を境界にそのまま適用できない。特に負の二平面と割線の上では非閉類に連続母数が残る。
* Walshの [同値定理](../../papers/walsh-equivalences.tex) `th:main` は実現する中心とBrauer類の比較である。[逆構成](../../papers/walsh-geometry.tex) `th:stack` では正規K3、平方4の偏極、標準スタック上の類に条件を課す。切断を選び直す同一視を含む。`th:bare` のPicard群の仮定を全切断には課さない。
* 反転の [分類](../../papers/reflection.tex) `t:classification` は可約・非被約も含む。[八点稿](../../papers/octads.tex) `t:orbit` と `t:period` の対象は二次式商の曲面である。八点の同値を三空間の同値と読み替えない。

## 研究対象の選択

[変形論からの方針案](../notes/deformation-strategy.md)では、五つの捩れ同変圏を通る成分、孤立五成分の排除、二つの量子点での高次障害の違いを検討する。現行の課題と検証状態は [研究方針](../plan_ja.tex) と課題カードによる。

優先度は、標識を忘れることで見える古典幾何、特殊化で複数の圏が現れる可能性、他成分に移せる復元法を重視して付けた。[復元手順と計算例](geometric-categories.md) は個別の幾何と共通の比較の双方を扱う。

導来同値では、複数の軌道でどのような捻りとその間の関係が現れるか、点の間の拡大から各成分で何が復元できるかが問題である。幾何では、成分の交叉や退化が切断の曲線・曲面のどの性質で特徴付くか、反転で可約な曲線上の八点の圏から三次元の圏がどこまで戻るかが問題である。ここでの全域の分類は任意の底上で圏の族の同値を分類したという主張を含まない。

## 余次元一の圏と直線

[捩れなし対象の持上げ](../../sections/divisor_line.tex) で [全成分の直線](../../sections/divisor_line_exists.tex) を構成する。[余次元一の心](../../sections/divisor_line_order.tex) からは移動の指定なしで階数と次数差が戻る。 [点の双対](../../sections/divisor_dual.tex) から [点だけを除いた拡大の有限性](../../sections/divisor_dual_ext.tex) が従う。 [関係の射影曲線](../../sections/divisor_span.tex) を動かすと [余次元一の拡大は無限次元](../../sections/divisor_span_infinite.tex) となる。 [直線の一次係数](../../sections/divisor_defect.tex) が保たれ、[二次の数値が一定](../../sections/divisor_defect_constant.tex) となる。 [項数](../../sections/divisor_monad.tex) と [次数の分離](../../sections/divisor_monad_gap.tex) から [モナドの一様有界性](../../sections/divisor_monad_bounded.tex) を得る。 [生成](../../sections/divisor_class.tex) と [射の一様な上界](../../sections/divisor_class_growth.tex) によって [移動の指定なしで元の圏と同値を復元](../../sections/divisor_class_equivalence.tex) できる。 [二つの順序](../../sections/divisor_open.tex) で [任意の曲線と点を除いた商](../../sections/divisor_open_extend.tex) にも延びる。

[余次元一の三角商の双対](../../sections/divisor_perverse.tex) では [コホモロジーの有限長部分](../../sections/divisor_perverse_edge.tex) が一つずれる。 [サイクルの特殊化](../../sections/divisor_edge.tex) で [商の分母を含む射の正則性](../../sections/divisor_edge_regular.tex) を確保する。 [連結射の像は有限長](../../sections/divisor_triangle.tex) で、[各次数の階数が一定](../../sections/divisor_triangle_linear.tex) となり、[格子への作用](../../sections/divisor_triangle_lattice.tex) を制限する。 [単純対象の自己射](../../sections/divisor_generic.tex) と [一般点での完全性](../../sections/divisor_generic_exact.tex) により [一般点の斜体を回収](../../sections/divisor_generic_recover.tex) できる。 [二方向の切断の比較](../../sections/divisor_mixed.tex) と [二次係数](../../sections/divisor_mixed_degree.tex) で捩れなし商の次数も読める。

[両端の随伴](../../sections/divisor_extremal.tex) で心のずれを調べる。[単純対象の組](../../sections/divisor_extremal_pairs.tex) が必要で、[双対側でも](../../sections/divisor_extremal_dual.tex) 有限性を満たす。 一方で [有限長対象への消滅](../../sections/divisor_split.tex) があれば [三角商による分類](../../sections/divisor_split_equivalence.tex) も従う。 [分母ごとの上界](../../sections/divisor_growth.tex) と [自己射の増大](../../sections/divisor_growth_simple.tex) で消滅を検査できる。 特に [中心上有限な表示](../../sections/divisor_finite.tex) が一方にあれば [復元が成立](../../sections/divisor_finite_class.tex) する。

[斉次分数環](../../sections/divisor_fraction.tex) に [四次の基本類](../../sections/divisor_fraction_cycle.tex) が残る。 [異なる中心作用での消滅](../../sections/divisor_central.tex) と合わせ [四移動は一般点の中心を固定](../../sections/divisor_central_fix.tex) し、[超越次数三なら中心上有限](../../sections/divisor_central_size.tex) となる。 独立な二元がある場合も [一次の上界](../../sections/divisor_linear.tex)、[左右乗法](../../sections/divisor_linear_rank.tex)、[超越元の排除](../../sections/divisor_linear_transcendence.tex) を使える。 [直交冪等元の数](../../sections/divisor_orthogonal.tex) を抑えて [有限性](../../sections/divisor_orthogonal_finite.tex) を得る。 従って [中心の超越次数は 0、1、3](../../sections/divisor_pi.tex) であり、3 の場合は [三角商だけから復元](../../sections/divisor_pi_recover.tex) できる。

[PI点の射影中心とBrauer類](../../sections/divisor_model.tex) を [整環の表示](../../sections/divisor_model_order.tex) と [台の次元](../../sections/divisor_model_support.tex) で調べる。 各素因子で格子は [射影的](../../sections/divisor_local.tex) かつ [自由](../../sections/divisor_local_free.tex) であり、[極大整環は共役](../../sections/divisor_local_maximal.tex) になる。 [整環の選択](../../sections/divisor_brauer.tex) を [余次元一で消去](../../sections/divisor_brauer_morita.tex) し、[全PI点で対の同型と無標識の圏同値が同値](../../sections/divisor_brauer_class.tex) となる。 [格子の自己射層](../../sections/divisor_optimal.tex) の [Hilbert 多項式の極値](../../sections/divisor_optimal_bound.tex) を用いて [対から圏を直接構成](../../sections/divisor_optimal_recover.tex) する。

逆向きには [単純対象の拡大](../../sections/divisor_space.tex) から [射影中心の構造層](../../sections/divisor_space_sheaf.tex) と [関数体の類](../../sections/divisor_space_class.tex) が戻る。 [格子の四項](../../sections/divisor_helix.tex) から [周期三と四](../../sections/divisor_helix_step.tex)、[三次の増大](../../sections/divisor_helix_cubic.tex) で重複度が決まる。 [高次消滅](../../sections/divisor_realize.tex) と [左右の解消](../../sections/divisor_realize_as.tex) が [対の実現に必要十分な条件](../../sections/divisor_realize_pair.tex) を与える。 [極値格子の一意性](../../sections/divisor_intrinsic.tex) によって [格子の選択も除ける](../../sections/divisor_intrinsic_test.tex)。

射影中心では [Weil 因子が整数移動](../../sections/divisor_picard.tex) を与える。[因子類群の捩れ](../../sections/divisor_picard_size.tex) は有限で、[Picard 群は無限巡回](../../sections/divisor_picard_line.tex) となる。 [根基の冪](../../sections/divisor_ramify.tex) で [分岐指数と跡双対](../../sections/divisor_ramify_trace.tex) を記述し、[指数で割った移動量](../../sections/divisor_ramify_degree.tex) も整数になる。 [跡の符号](../../sections/divisor_serre.tex) を揃えると [心の反標準環が標準四周期の中心](../../sections/divisor_serre_center.tex) となる。 [標準両側格子](../../sections/divisor_log.tex) から分岐付き反標準類の [豊富性と体積](../../sections/divisor_log_volume.tex)、[切断環](../../sections/divisor_log_ring.tex) が決まる。

[跡と微分](../../sections/divisor_form.tex) を用いると、錐に [重み一の体積形式](../../sections/divisor_form_trace.tex) があり、[どの因子的付値でも極を生じない](../../sections/divisor_form_regular.tex)。 [有理因子での付値](../../sections/divisor_klt.tex) を計算すると [対数Fano性](../../sections/divisor_klt_pair.tex) と [反標準錐の標準特異点](../../sections/divisor_klt_cone.tex) が従う。

[中心を保つ自己同値](../../sections/divisor_kernel.tex) は [可逆両側格子](../../sections/divisor_kernel_invertible.tex) で表せる。[分岐付き因子類群の完全列](../../sections/divisor_kernel_exact.tex) を得る。 [中心と整数移動](../../sections/divisor_torsion.tex) を固定した [有限群](../../sections/divisor_torsion_size.tex) が上界に達すると [整環は固有層に分解](../../sections/divisor_torsion_form.tex) する。

[分岐を制限した最大アーベル被覆](../../sections/divisor_cover.tex) の [対数反標準体積は64以下](../../sections/divisor_cover_volume.tex) である。 [被覆上の整環](../../sections/divisor_descent.tex) の [同変層からの復元](../../sections/divisor_descent_equivalence.tex) と [行列環の分解](../../sections/divisor_descent_global.tex) が得られる。

等号では [行列環の分裂](../../sections/divisor_equal.tex)、[標準対象の局所自由性](../../sections/divisor_equal_bundle.tex)、[直線束と射影表現の分離](../../sections/divisor_equal_line.tex) が従う。 [偏極の次数](../../sections/divisor_projective.tex) から [被覆は射影三空間](../../sections/divisor_projective_space.tex) と分かり、[全頂点の交代形式](../../sections/divisor_projective_data.tex) が決まる。 逆は [関数体での指数](../../sections/divisor_action.tex) と [連続四項](../../sections/divisor_action_helix.tex) から [同変層の圏の実現](../../sections/divisor_action_realize.tex) を示す。 [分岐上でも作用が戻り](../../sections/divisor_recover.tex)、[自然な全単射](../../sections/divisor_recover_class.tex) と [全アーベル圏同値](../../sections/divisor_recover_functor.tex) を得る。 [射影作用の二型](../../sections/divisor_alternate.tex) は [量子多項式のPI点](../../sections/divisor_alternate_quantum.tex) と [ただ一つの井草四次の圏](../../sections/divisor_alternate_class.tex) である。

[四境界と極](../../sections/divisor_toric.tex) から [対角被覆](../../sections/divisor_toric_quotient.tex) を取り出すと、[量子型の判定は射影中心と分岐のトーリック性](../../sections/divisor_toric_class.tex) となる。 [対の実現条件](../../sections/divisor_lattice.tex) と [全自己同型の作用](../../sections/divisor_lattice_group.tex) は指標格子で読める。 [固定した対の上の全類](../../sections/divisor_fiber.tex) と [各分岐指数](../../sections/divisor_fiber_inertia.tex) が決まり、[同一中心で分岐なしの圏が任意に多数](../../sections/divisor_fiber_example.tex) となる。

[最大被覆上の拡大](../../sections/divisor_blocks.tex) と [各項の重複度](../../sections/divisor_blocks_volume.tex) は [四組の充満強例外列と一般点の指数](../../sections/divisor_blocks_exceptional.tex) を与える。 [被覆に移した根基](../../sections/divisor_residue.tex) と [相対跡](../../sections/divisor_residue_trace.tex) で [全頂点での跡双対の長さ](../../sections/divisor_residue_end.tex) が分かる。 分裂時には [格子列の安定化環](../../sections/divisor_chain.tex) と [行格子](../../sections/divisor_chain_rows.tex) で [残る分母](../../sections/divisor_chain_degree.tex) を制限できる。 [因子類の主等質空間](../../sections/divisor_row.tex) と [線型系の全ての積](../../sections/divisor_row_paths.tex)、[反標準類の移動](../../sections/divisor_row_serre.tex) が得られる。

[格子の安定群](../../sections/divisor_orbit.tex) から [最小軌道](../../sections/divisor_orbit_minimum.tex) を求め、[標準列を与える軌道](../../sections/divisor_orbit_optimal.tex) を識別する。 [四組の差による生成](../../sections/divisor_invariant.tex) と [不変な捩れの作用](../../sections/divisor_invariant_translate.tex) により [体積32の二つの場合](../../sections/divisor_invariant_two.tex) を得る。 不変な捩れが推移的なら [中心拡大の被覆](../../sections/divisor_tower.tex) と [線型系](../../sections/divisor_tower_paths.tex) から [射影三空間](../../sections/divisor_tower_space.tex) が戻る。 一般の有限被覆でも [根基で拡げた整環](../../sections/divisor_saturate.tex) は [余次元一でAzumaya](../../sections/divisor_saturate_azumaya.tex) となり、[射影三空間では倍率が決まる](../../sections/divisor_saturate_split.tex)。

射影三空間の有限群商では [非退化な倍率](../../sections/divisor_finitegroup.tex) から [逆構成](../../sections/divisor_finitegroup_realize.tex) を行い、[全分岐と行列環](../../sections/divisor_finitegroup_inertia.tex) を回復する。 [全有限被覆での最大性](../../sections/divisor_uniform.tex) により [作用と倍率の剰余類による全単射](../../sections/divisor_uniform_class.tex) と [各同値](../../sections/divisor_uniform_functor.tex) が決まる。

体積32の有限群商では [指数二の可換部分群](../../sections/divisor_commutator.tex) と [固定二直線](../../sections/divisor_commutator_plane.tex) があり、[位数16を超える場合の線型化](../../sections/divisor_commutator_dichotomy.tex) が従う。 [倍率の延長](../../sections/divisor_indextwo.tex) と [誘導表現](../../sections/divisor_indextwo_action.tex) を使い、[二平面で分岐する非可換な無限族](../../sections/divisor_indextwo_family.tex) が得られる。

[捩れ群環で六関係を計算](../../sections/divisor_mixedcover.tex) すると、この無限族は [調和六直線型の偶数位数の点](../../sections/divisor_mixedcover_even.tex) になる。 [両交点](../../sections/divisor_mixedcover_odd.tex) と奇数部分の積で [調和六直線型の全PI点](../../sections/divisor_mixedcover_all.tex) を覆う。

線型化できる作用は [半直積](../../sections/divisor_twolinear.tex) と [二交点](../../sections/divisor_twolinear_small.tex) および [その奇数部分との積](../../sections/divisor_twolinear_product.tex) に限る。 [半直積](../../sections/divisor_sixlines.tex) と [二交点](../../sections/divisor_sixlines_small.tex) の倍率を決めると、[調和六直線型への所属は分岐付き中心で判定](../../sections/divisor_sixlines_class.tex) でき、[各対上の圏の個数](../../sections/divisor_sixlines_count.tex) も決まる。

中心は [二平面と四元群](../../sections/divisor_bellbase.tex) または [三成分と対合、四成分の分岐](../../sections/divisor_bellbase_odd.tex) を持つ重み付き射影空間から得られる。 この成分内では [通常の反標準体積が中心と分岐の同型類を決める](../../sections/divisor_bellvolume.tex)。

体積32の [位数16での二群と倍率](../../sections/divisor_exception.tex) から、[線型化できない商は分岐因子を持たない一つ](../../sections/divisor_exception_unique.tex) と分かる。 [六関係](../../sections/divisor_noflip.tex) は [楕円八次被覆型と30節点四次三様体型の二成分が通る閉軌道](../../sections/divisor_noflip_member.tex) を与える。[反標準写像は四超平面で分岐する二重被覆](../../sections/divisor_noflip_ring.tex) であり、[体積32で射影三空間被覆を持つ圏の分類](../../sections/divisor_noflip_result.tex) が閉じる。

この交点の [反標準切断](../../sections/divisor_ruling.tex) を解消すると [楕円 K3 曲面](../../sections/divisor_ruling_kthree.tex) と [四次偏極に直交する根](../../sections/divisor_ruling_sections.tex) が得られる。 [無限遠の高さ一の切断](../../sections/divisor_height.tex) と [階数十七の原始格子](../../sections/divisor_height_lattice.tex) により [三次元の周期像と非常に一般の切断群](../../sections/divisor_height_period.tex) が分かる。

[直交補の交点を半分にした偶格子](../../sections/divisor_half.tex) の [判別形式](../../sections/divisor_half_discriminant.tex) には二つの非零等方元がある。 [二つの拡大](../../sections/divisor_neighbors.tex) は主偏極の原始格子型になるが、[Kummer 性は判別群で排除](../../sections/divisor_neighbors_kummer.tex) できる。 [Richelot 同種写像](../../sections/divisor_richelot.tex) で結ばれる [種数二曲線の順序のない組が抽象 K3 曲面を分類](../../sections/divisor_richelot_inverse.tex) する。 [四面体型で現れた別の格子型との関係](../../sections/divisor_richelot_incidence.tex) は [三対八](../../sections/divisor_richelot_incidence_count.tex) となる。

[六切断の移送](../../sections/divisor_return.tex) と [相対線型系](../../sections/divisor_return_system.tex) により、[全ての辺が一つの射影中心上で実現する](../../sections/divisor_return_graphs.tex)。 [中心の自己同型](../../sections/divisor_extend.tex) への [偏極同型の延長](../../sections/divisor_extend_hyperplane.tex) から [圏の切断と六切断の配置が対応](../../sections/divisor_extend_class.tex) する。

[判別形式の三点集合](../../sections/divisor_three.tex) への [豊富錐の安定群の作用](../../sections/divisor_three_cone.tex) がある。 [二成分の半和](../../sections/divisor_threecuts.tex) と [配置の安定群](../../sections/divisor_threecuts_stabilizer.tex) によって、[各辺はちょうど三つの切断軌道を持つ](../../sections/divisor_threecuts_degree.tex)。 [同種写像の核の三つの非零元](../../sections/divisor_pairmark.tex) から、[Weierstrass 点の一対を印とする分類](../../sections/divisor_pairmark_category.tex) が得られる。 [四つの量子側の格子の分裂](../../sections/divisor_pairlift.tex) で [印の二点を交換](../../sections/divisor_pairlift_mark.tex) すれば、[二曲面から元の切断を復元](../../sections/divisor_pairlift_inverse.tex) できる。

[十二点の安定群](../../sections/divisor_symaction.tex) は [滑らかな四次 K3 曲面のシンプレクティック作用](../../sections/divisor_symaction_cover.tex) から得られる。 [例外鎖での制限](../../sections/divisor_link.tex) と [持上げの符号](../../sections/divisor_link_table.tex) が Brauer 類の計算を与える。 [超越類の例外曲線表示](../../sections/divisor_twist.tex) による [位数二の公式](../../sections/divisor_twist_formula.tex) は偏極に依存しない。[捻りを残しても三軌道が合流する](../../sections/divisor_twist_forget.tex)。 [捻った核からの復元](../../sections/divisor_ker.tex) により [量子側との指数二の埋込み](../../sections/divisor_ker_incidence.tex) と [積分変換による同値の分類](../../sections/divisor_ker_transform.tex) を得る。

[有限列の畳込み](../../sections/divisor_kernelproof.tex) と [振幅の一様な評価](../../sections/divisor_kernelproof_bound.tex) から [零次元の層の像を保つ核](../../sections/divisor_kernelproof_point.tex) が得られる。 [非分裂拡大での検査](../../sections/divisor_pointtest.tex) で [この核は同値を与える](../../sections/divisor_pointtest_equivalence.tex)。従って [捻ったアーベル圏と三角圏の分類はともに印を忘れた辺](../../sections/divisor_pointtest_richelot.tex) になる。

四次被覆では [整数二次サイクルの指数](../../sections/divisor_transfer.tex) を [二つの倍率](../../sections/divisor_transfer_mark.tex) で決定し、[印を検出する核](../../sections/divisor_transfer_image.tex) を得る。 [不変格子と像の双対](../../sections/divisor_above.tex) から [引戻しの四分の一による整数等長](../../sections/divisor_above_unimodular.tex) が従い、[同じ解消の三軌道を四次被覆が区別する](../../sections/divisor_above_distinct.tex)。

逆に [分裂二次空間の九点](../../sections/divisor_grid.tex) と [拡大からの印の復元](../../sections/divisor_grid_extension.tex) により [同じ四次被覆に戻る切断は九軌道](../../sections/divisor_grid_nine.tex) となる。 [六つの偶拡大](../../sections/divisor_sixcurves.tex) は [六曲線の完全二部グラフ](../../sections/divisor_sixcurves_graph.tex) を作り、[片側の二曲線で被覆が決まる](../../sections/divisor_sixcurves_recover.tex)。 [長さ二の道](../../sections/divisor_common.tex) の [共通隣接頂点の個数](../../sections/divisor_common_count.tex) から [任意の四辺の閉路が唯一の完全二部グラフに延びる](../../sections/divisor_common_unique.tex)。 [各頂点の三つの核](../../sections/divisor_pointpair.tex) が [切断の印を決める](../../sections/divisor_pointpair_mark.tex) ので、[軌道は部分グラフとその一辺で分類される](../../sections/divisor_pointpair_incidence.tex)。

[二段の同種写像](../../sections/divisor_twoform.tex) で [二つの三元集合](../../sections/divisor_twoform_quotients.tex) が生じ、[型 (1,2) の偏極曲面を双対化で割ると四次被覆が戻る](../../sections/divisor_twoform_sides.tex)。 [超越格子の偶部分](../../sections/divisor_evenpart.tex) により [Kummer曲面からも同じ双対の組を復元できる](../../sections/divisor_evenpart_kummer.tex)。

七次で現れた [二組の三点](../../sections/divisor_spin.tex) から [二つの偶シータ標数を持つ種数二曲線](../../sections/divisor_spin_two.tex) が得られ、[第一標数が反転の二三角形の圏](../../sections/divisor_spin_triangles.tex) を与える。 [二捩れ点付き楕円四次型の楕円域の圏は切断の上の二点を除いた直線](../../sections/divisor_negativeline.tex) を動き、[二標数の交換](../../sections/divisor_negativeline_swap.tex) はその商直線を保つ。

[商直線の特別な二点と周期](../../sections/divisor_septic.tex) で [二節点の七次の圏から切断への対応](../../sections/divisor_septic_inverse.tex) が決まる。[一般の四次被覆には三十六類](../../sections/divisor_septic_degree.tex) が対応する。 [十分一般の種数二曲線](../../sections/divisor_branched.tex) の上の [七次の圏は三百六十類](../../sections/divisor_branched_count.tex) で、[印付き正規化のモノドロミー](../../sections/divisor_branched_action.tex) は六文字対称群である。

[貼合せの二項式](../../sections/divisor_binomial.tex) の [既約因子の軌道](../../sections/divisor_binomial_orbit.tex) は [四十五の四辺形](../../sections/divisor_binomial_cycle.tex) を与える。 [四つの積](../../sections/divisor_fourproduct.tex) と [曲線の二捩れの単射](../../sections/divisor_fourproduct_cuts.tex) により [独立な交換は百三十九](../../sections/divisor_fourproduct_rank.tex) と分かる。 [六根での微分](../../sections/divisor_signs.tex) と [積の符号](../../sections/divisor_signs_choice.tex) により [三百六十類のモノドロミー全体](../../sections/divisor_signs_group.tex) を決定する。 [非分裂な商群](../../sections/divisor_heisenberg.tex) は [外積の交換子](../../sections/divisor_heisenberg_exterior.tex) により [二倍のシータ系の平行移動群の正規化群](../../sections/divisor_heisenberg_theta.tex) となる。

[三つの対角二次式のK3曲面](../../sections/divisor_kuquad.tex) の [三十二本の直線](../../sections/divisor_kuquad_lines.tex) を [この商群が動かす](../../sections/divisor_kuquad_action.tex)。 [二倍写像での平方根](../../sections/divisor_kujac.tex) から [Kummer曲面との同型](../../sections/divisor_kujac_isom.tex) を作ると [十六の例外曲線と十六のシータ曲線](../../sections/divisor_kujac_tropes.tex) になる。

[三つの符号を替える自由対合](../../sections/divisor_switch.tex) の [十六の差の格子](../../sections/divisor_switch_roots.tex) から [位数四の印](../../sections/divisor_switch_glue.tex) を得る。 [二捩れの座標](../../sections/divisor_switchmark.tex) と [一行の指示関数](../../sections/divisor_switchmark_row.tex) によって [十の三点分割の商を一つのKummer曲面上で実現](../../sections/divisor_switchmark_quotient.tex) する。

[三二次式の網の同時対角化](../../sections/divisor_recnet.tex) と [判別直線と分岐直線のGale双対](../../sections/divisor_recnet_gale.tex) により、[一本でも直線があれば六接線と三十二直線が戻る](../../sections/divisor_recnet_line.tex)。 [十の自由対合と十五の積](../../sections/divisor_signpair.tex) のうち [一対合で反転の二三角形、二対合と商の一点で負の滑らかな六点の圏](../../sections/divisor_signpair_abelian.tex) を復元し、[二対合から切断の軌道](../../sections/divisor_signpair_cut.tex) も得る。

## 局所環上の復元と微小変形

剰余体が複素数の可換 Noether 局所環では [平坦な標準列](../../sections/relative_category_lift.tex) と [線型アーベル圏同値の自然同型類](../../sections/relative_category_functors.tex) が復元できる。

### アフィン底と標準対象

アフィン底では [次数付き Noether 性の帰着](../../sections/affine_spread.tex) と [曲線族の切断環](../../sections/affine_spread_curves.tex) を使う。
反転では [評価核の傾きによる一様性](../../sections/affine_reflection_kernels.tex) が必要になる。二色の場合は [飽和の最小次数](../../sections/affine_split.tex) で同じ問題を解く。
[表示変更の有限性](../../sections/affine_marks.tex) は [曲面](../../sections/affine_marks_linear.tex) と [四次の印](../../sections/affine_marks_quartic.tex) を開集合上に広げるのに使う。
[圏の中心](../../sections/affine_category.tex) がアフィン底を決める。
[底上の標準対象](../../sections/affine_category_lines.tex) には底の直線束の自由度がある。[全同値と自然同型](../../sections/affine_equivalence.tex) から [安定束の同型への射影](../../sections/affine_equivalence_frames.tex) は全射で、各ファイバーを Pic(S) が分類する。
[射影三空間と隣接二束](../../sections/affine_brauer.tex) には [独立な三つの障害](../../sections/affine_brauer_independence.tex) がある。
[起点を取った普遍圏](../../sections/affine_gerbe_origin.tex) は構成でき、[圏の形式](../../sections/affine_gerbe_twists.tex) の違いは標準対象の gerbe が表す。
[起点を忘れる障害](../../sections/affine_shift.tex) があり、[普遍圏の降下](../../sections/affine_shift_universal.tex) には四段の移動が必要になる。
各点は可換でも [節点を一周する族](../../sections/affine_nodal_family.tex) に同じ障害が現れる。
起点と Azumaya 代数があれば [標準対象の有限直和での表示](../../sections/affine_matrix.tex) を使える。
[大域切断圏の同値の復元](../../sections/affine_forms_recovery.tex) により、この範囲では安定束の幾何と一つの Brauer 類を同時に移動して分類する。

### 表示を指定しない微小変形

Artin 局所環では [消去条件](../../sections/relative_deformation.tex) の下で、表示を指定しない [圏の変形そのもの](../../sections/relative_deformation_equivalence.tex) が全て安定束と整数移動の商で分類される。
可換点の一次変形は、剰余との同定の下で [五枚の K3 または三本の種数 11 の曲線](../../sections/relative_periods_inverse.tex) の抽象変形から復元できる。[高次の復元](../../sections/relative_formal_inverse.tex) では一辺と各切断を規格化する。K3 では [十個の楕円束のうち任意の九つの周期](../../sections/relative_lines_periods.tex) で足りる。切断を自由に動かしても [圏が自明になる最大の閉部分](../../sections/relative_fixed_locus.tex) は交換の持上げから分かる。一般の一次変形は倍率を除き [種数 21 の半標準曲線](../../sections/relative_spin_inverse.tex) からも復元でき、[二次まで延長できない](../../sections/relative_spin_obstruction.tex)。

### Sklyanin型の極限と楕円八次被覆型

[対角イデアルの作用素](../../sections/square_diagonal_kernel.tex) と[鉛筆の行列式の微分](../../sections/square_diagonal_smooth.tex) で滑らかな完全交叉の六関係を復元する。 [輸送を固定した特殊化](../../sections/square_transport_family.tex) により、[同じ式は五つの輪でも逆構成](../../sections/square_transport_inverse.tex) を与える。

[第一位置を固定](../../sections/square_relative.tex) して、[相対 Picard からの射](../../sections/square_relative_extension.tex) を非被約完全交叉にも延ばす。 [零切断の微分から鉛筆が戻り](../../sections/square_linear_plucker.tex)、[加法群の十四類](../../sections/square_linear_additive.tex) でも圏の対応が一致する。

[正規化のうち完全交叉の範囲](../../sections/square_normal_open.tex) は相対 Picard から零切断を除いたもの。輸送 −1 の四角形で三つの巡回順序が残る。 [三枝の貼合せ](../../sections/square_pinch_conductor.tex) はこの被約軌道に沿う。

[判別四次から作る三次曲線の群](../../sections/square_weierstrass.tex) は[完全交叉の相対 Picard](../../sections/square_weierstrass_picard.tex) を全ての鉛筆に延長する。 これが[正規化の可換点での吹上げ](../../sections/square_blowup_model.tex) であり、[二つの操作](../../sections/square_blowup_classes.tex) で平面と直線も含む全域を得る。

[正規化の反標準環](../../sections/square_weighted_canonical.tex) は原始偏極の次数 1430 の[射影模型](../../sections/square_weighted_model.tex) を与える。 [特異標点の境界](../../sections/square_quotient_boundary.tex) の半安定部分が[非 AS 商点の逆像](../../sections/square_quotient_image.tex) となる。

[二点付き種数一安定曲線の粗モジュライ](../../sections/square_marked_surface.tex) は正規化した射影商の可換点の重み (2,3) の吹上げである。 一つの弧で[最大の接触次数とその極限](../../sections/square_contact_maximum.tex)、[それ未満の全ての次数と極限](../../sections/square_contact_all.tex) を決定できる。

[順序の反転による固定スキーム](../../sections/square_reversal_fixed.tex) を使うと、[楕円八次被覆型との交叉](../../sections/square_reversal_scheme.tex) は非自明二捩れの被約な部分になる。 [二次同種写像の双対との交換](../../sections/square_fricke_dual.tex) は五つの輪の商点と非 AS 商点を交換し、[二曲線が同型になる四圏](../../sections/square_fricke_fixed.tex) を特定できる。

[二次被覆の反不変な層と積](../../sections/square_cover_inverse.tex) で、滑らかな曲線と五つの輪の交叉を一様に復元できる。 [族の同値](../../sections/square_norm_inverse.tex) ではノルムを指定した二つの偏極の選択を残す。

純平方の滑らかな鉛筆では [割線曲面](../../sections/relative_secants.tex) の [完全線型系が全ての極限を与える](../../sections/relative_secants_limit.tex)。[半標準極限から鉛筆と法方向へ戻す](../../sections/relative_limit_inverse.tex)。[同じ曲線に四つの偏極が現れる](../../sections/relative_limit_roots.tex)。[次数六の楕円商](../../sections/relative_abel.tex) を介し、[一般の極限でこの四つに尽きる](../../sections/relative_abel_four.tex)。分解可能な法方向では [楕円八次被覆型に由来する第五の半標準束](../../sections/relative_trace.tex) と [四次超曲面の鉛筆](../../sections/relative_trace_branches.tex) が現れる。

### 楕円鉛筆と四つの Enriques 曲面

二点の曲線の [モノドロミーの閉包](../../sections/relative_braid_group.tex) は楕円部分の直交補で全シンプレクティック群となる。[抽象曲線からの楕円鉛筆の復元](../../sections/relative_hurwitz_inverse.tex) により [偏極を指定しない楕円八次被覆型の分類](../../sections/relative_hurwitz_reflection.tex) を得る。分岐値の [四つの偏極 Enriques 曲面](../../sections/relative_quartet_inverse.tex) は一般に相異なり、二つを固定すると鉛筆の候補は有限になる。標準被覆の四つの直交群は二点の曲線の二つの因子とも [モノドロミーで独立](../../sections/relative_orthogonal_product.tex) になる。

## 一般型曲面からの復元

[K3 上の五次被覆](../../sections/product_quintic_surface.tex) では抽象的な一般型曲面から [種数十一の族](../../sections/product_quintic_surface_pencil.tex) が戻る。
[Hodge 束](../../sections/product_quintic_hodge.tex) の一部が残余系を与え、二つの向きの一方を選べば [二偏極 K3](../../sections/product_quintic_hodge_inverse.tex) が戻る。
[二重被覆](../../sections/product_quintic_double_recovery.tex) を使えば印のない双有理類一つから起点付きの類が決まる。
各起点の [一般型曲面の軌跡](../../sections/product_quintic_moduli_locus.tex) を合わせた [被約閉部分](../../sections/product_quintic_moduli_period.tex) と無標識の圏は一対一に対応する。
既約成分数は最小周期である。

滑らかな特殊化で両端が構成の範囲なら [線型系](../../sections/product_quintic_limit.tex) と [対合と分岐](../../sections/product_quintic_limit_quotient.tex) が延びる。
[閉包との両立](../../sections/product_quintic_closure_order.tex) により [特殊化順序](../../sections/product_quintic_closure_cycle.tex) が閉部分の包含で分かる。
[標準偏極曲面のスタックへの局所閉埋込み](../../sections/product_quintic_stack_immersion.tex) は [Artin 局所環上の同型](../../sections/product_quintic_stack_rigidity.tex) を含む。
[十七成分と交叉](../../sections/product_quintic_components.tex) が同じ形で現れ、消去条件を満たす [圏の変形](../../sections/product_quintic_components_formal.tex) は一枚の曲面の変形で実現できる。

[被覆対合の延長](../../sections/product_quintic_anti_involution.tex) は軌跡を外れる微小変形にも成り立つ。
全変形の [接次元の上界](../../sections/product_quintic_tangent_branch.tex) は 271 である。
[五空間を動かす](../../sections/product_quintic_grassmann.tex) と等号を達成する。
十七成分は [同じ 271 次元の単有理な成分](../../sections/product_quintic_grassmann_versal.tex) に入る。
[五空間の全分裂型](../../sections/product_quintic_moving_euler.tex) で対合が延びる。
[三つの射の持上げ](../../sections/product_quintic_open.tex) により動く五空間の族全体がスタックの開部分になる。

[線型包による圏の復元](../../sections/product_quintic_span_categories.tex) が相対次元 241 の族まで延び、全ての圏で [第二の Segre 多様体](../../sections/product_quintic_span_trilinear.tex) の逆像を使える。
[乗法の余階数四](../../sections/product_quintic_determinant_k3.tex) が共通の K3 の存在を検出する。
[七つの分裂型](../../sections/product_quintic_roots.tex) のうち余階数二で [六十の二重点と二十の三重点](../../sections/product_quintic_roots_points.tex) が現れる。

## 曲線と Jacobi 多様体からの復元

余階数三の [四重曲線](../../sections/product_quintic_fourfold.tex) の上には [種数 101 の曲線](../../sections/product_quintic_fourfold_monodromy.tex) がある。
[唯一の最小鉛筆](../../sections/product_quintic_torelli.tex) の押し出しで [転置を除く復元](../../sections/product_quintic_torelli_inverse.tex) ができる。
[二次曲面切断](../../sections/product_quintic_orientation.tex) を使った [種数 241 の抽象曲線](../../sections/product_quintic_orientation_product.tex) では順序まで戻る。
曲線または主偏極 Jacobi 多様体の [軌跡の閉包](../../sections/product_quintic_curves.tex) は、各成分が単有理で成分数が最小周期に等しい。

[八次被覆の族](../../sections/product_quintic_hurwitz.tex) の [同型の復元](../../sections/product_quintic_hurwitz_maps.tex) は微小変形にも成り立つ。
[行先の良還元](../../sections/product_quintic_reduction.tex) では分岐の合流も許す。
[中間商と鉛筆の同時延長](../../sections/product_quintic_curve_limit.tex) により、曲線のスタックへの局所閉埋込みを得る。
[十七成分と交叉](../../sections/product_quintic_curve_components.tex) を保ち、消去条件の下で [圏と曲線と曲面の同時変形](../../sections/product_quintic_curve_components_formal.tex) ができる。

### 二重曲線と被覆

もう一つの余階数三の型では [終結式曲面](../../sections/product_quintic_resultant.tex) の二重曲線の [正規化](../../sections/product_quintic_resultant_normal.tex) が種数 181 を持つ。[導手の正規化](../../sections/product_quintic_conductor.tex) は種数 421 である。

### 種数 181 の曲線と三乗根

二つの Segre 多様体の [結合の線型切断](../../sections/product_cubic_join.tex) は [標準束の三乗根と二つの分解](../../sections/product_cubic_join_ring.tex) を与える。
[二次式の一次関係](../../sections/product_cubic_relations.tex) が 36 本と 9 本の二組を区別する。
[両偏極の復元](../../sections/product_cubic_inverse.tex) と [内在的判定](../../sections/product_cubic_inverse_test.tex) により転置を除いて逆構成できる。
[単連結曲面](../../sections/product_cubic_pencil.tex) の [鉛筆の節点](../../sections/product_cubic_pencil_cycles.tex) は 1464 個で、可換の場合に対をなす。
[方向の生成](../../sections/product_cubic_transvections.tex) により [三捩れの群](../../sections/product_cubic_transvections_group.tex) は非可換では全シンプレクティック群、可換では正負二群の直積になる。
[テータ因子](../../sections/product_cubic_theta.tex) と [Prym 多様体](../../sections/product_cubic_theta_prym.tex) を使い、各非零軌道に非有効な三乗根を得る。
各圏で一般の切断の [有効な三乗根の一意性](../../sections/product_cubic_unique.tex) が従い、抽象曲線で転置を除いて復元できる。

### 空間曲線の節点と向き

非可換の場合、[射影の二点の族](../../sections/product_cubic_pairs.tex) で [一方だけが同じ像を持つ対](../../sections/product_cubic_pairs_base.tex) を選べる。
[割線からの射影](../../sections/product_cubic_secant.tex) と [二点の爆発](../../sections/product_cubic_secant_surface.tex) で、この対を通る切断でも三乗根の一意性が従う。
[他の割線](../../sections/product_cubic_one_node.tex) を排除し、[一つの節点](../../sections/product_cubic_one_node_order.tex) で二つの束の順序を指定できる。
可換の場合には [交換対合で対応する二つの節点](../../sections/product_cubic_exchange.tex) を持たせられる。
[一節点の族](../../sections/product_cubic_divisor.tex) は [相対 Cartier 因子](../../sections/product_cubic_divisor_scheme.tex) で、起点付きの圏の上で滑らかである。
[種数 181 の曲線または主偏極 Jacobi 多様体の閉部分](../../sections/product_cubic_classes.tex) が全十七成分の共変同値類を分類する。
[一次関係の変形](../../sections/product_cubic_stack.tex) と [三乗根の延長](../../sections/product_cubic_stack_limit.tex) で、二束の順序が局所閉部分上のエタール二重被覆となる。
[閉部分の包含](../../sections/product_cubic_order.tex) で圏の特殊化を読み、[十七成分と変形](../../sections/product_cubic_order_components.tex) を得る。

### 可換点の節点と不変超平面

[可換点の共法線](../../sections/product_cubic_gap.tex) から [節点条件の差](../../sections/product_cubic_gap_normal.tex) を圏の一次変形上の線型形式として求める。
[不変超平面](../../sections/product_cubic_plane.tex) を検出し、[五点](../../sections/product_cubic_plane_frame.tex) で一次変形全体を復元する。
[二族の像の一致](../../sections/product_cubic_rulings.tex) は [十五本の節点条件](../../sections/product_cubic_rulings_nodes.tex) から高次でも復元できる。
[四点の入射](../../sections/product_cubic_axes.tex) で量子形、[第五点の節点](../../sections/product_cubic_axes_quantum.tex) で圏の自明変形を判定する。

### 二族の交叉と量子形

[全域の二族の交叉](../../sections/product_cubic_global.tex) の線型包が [量子形の特徴付け](../../sections/product_cubic_global_quantum.tex) を与える。
[量子形の共通部分](../../sections/product_cubic_triangles.tex) は四点、直線と二点、全空間の三種で、[射影枠](../../sections/product_cubic_triangles_frame.tex) は可換点を検出する。

### 二曲線が交わる因子

[種数 11 の二曲線が交わる因子](../../sections/product_meeting.tex) は [両次数が 40](../../sections/product_meeting_degree.tex) の有理多様体である。
[二つの完全線型系](../../sections/product_meeting_intrinsic.tex) と [次元 9 の対応](../../sections/product_meeting_intrinsic_dual.tex) を因子から復元する。
[射影三空間と安定束](../../sections/product_meeting_recovery.tex) を戻せるので、[抽象因子の非交和](../../sections/product_meeting_recovery_unmarked.tex) が全圏を分類する。

### 弱 Fano 八次元多様体と四次超曲面

[弱 Fano 八次元多様体](../../sections/product_weak_fano.tex) は [行列式四次の解消](../../sections/product_weak_fano_exceptional.tex) で、非可換の全点で小さい。
[射影束の復元](../../sections/product_weak_fano_recovery.tex) と [積の一意性](../../sections/product_weak_fano_recovery_four.tex) から、滑らかな弱 Fano 三十二次元多様体の抽象同型類が全圏を分類する。
[二つの小解消](../../sections/product_weak_fano_flop.tex) はフロップで結ばれ、[反標準模型](../../sections/product_weak_fano_flop_cycle.tex) は一辺の転置まで圏を記憶する。
[生成系](../../sections/product_weak_fano_kernel.tex) と [射の直像](../../sections/product_weak_fano_kernel_hom.tex) を計算し、[ファイバー積の核](../../sections/product_weak_fano_kernel_equivalence.tex) による導来同値を得る。
[反標準環](../../sections/product_weak_fano_partners.tex) から [積の全ての滑らかな射影導来同値先](../../sections/product_weak_fano_partners_all.tex) を決定する。
[全点の計数](../../sections/product_weak_fano_count.tex) で [一般点の個数](../../sections/product_weak_fano_count_general.tex) は七成分で 1、九成分で 5、Walsh で 16 となる。

全十七成分を含む弱 Fano の [積の変形](../../sections/product_weak_fano_families.tex) は安定束の変形と因子の置換で記述できる。
[相対位相は圏の商位相](../../sections/product_weak_fano_topology.tex) となる。
圏の間の真の特殊化の先では [像は局所閉にならない](../../sections/product_weak_fano_topology_mixed.tex)。

[点と超平面の旗で四位置を結ぶ](../../sections/product_weak_fano_flags.tex) と、得られた弱 Fano 四十四次元多様体の [全同型](../../sections/product_weak_fano_flags_recovery.tex) が圏同値関手を自然同型と標準の四移動で割ったものになる。[全微小変形](../../sections/product_weak_fano_linked.tex) は四つの線型系を動かして得られる。[一つの束の第一コホモロジー](../../sections/product_weak_fano_jump.tex) の跳びと開条件で [十七成分と交叉を局所閉部分として復元](../../sections/product_weak_fano_jump_stack.tex) する。

[四つの三次行列式](../../sections/product_weak_fano_cubics.tex) の完全交叉が反標準模型となり、[各辺の核を選ぶ 16 通りの小解消](../../sections/product_weak_fano_cubics_models.tex) を持つ。[フロップの同値](../../sections/product_weak_fano_edges.tex) で全てが結ばれ、これらが [滑らかな射影導来同値先](../../sections/product_weak_fano_edges_all.tex) を尽くす。
[模型の反転](../../sections/product_weak_fano_dihedral.tex) は [圏の反変導来同値](../../sections/product_weak_fano_dihedral_reverse.tex) と対応し、[同値先の同型類](../../sections/product_weak_fano_dihedral_number.tex) は各成分の一般点で 4、5、6、7、16 個のいずれかである。

### 非可換射影三空間の導来圏の埋込み

[八次元多様体上での三対象の実現](../../sections/product_weak_fano_host.tex) では次の射が [点スキームの上で退化](../../sections/product_weak_fano_host_points.tex) する。全十七成分で [滑らかな有理射影多様体の許容部分圏として導来圏を実現](../../sections/product_weak_fano_embedding.tex) し、[多様体から部分圏を復元](../../sections/product_weak_fano_embedding_complement.tex) できる。次元は 18 に点スキームの次元を加えた値で足り、左右の直交補は例外列で生成される。[補助切断の自由度](../../sections/product_weak_fano_extension.tex) と [全ての切断を使った実現の自己同型群](../../sections/product_weak_fano_extension_full.tex) も決まる。
[隣接する二束の Ext](../../sections/product_weak_fano_seventeen.tex) を使うと、全成分で [十七次元の自然な実現](../../sections/product_weak_fano_seventeen_recovery.tex) が得られ、抽象多様体から起点付きの類と四項が戻る。自己同型群は移動量零の群に一致する。[起点を忘れた圏に対する四因子の積](../../sections/product_weak_fano_seventeen_four.tex) では、四つの像が構造層で生成される一項を共有する。

### 多様体と圏の変形

[普遍拡張の延長](../../sections/product_weak_fano_seventeen_deformations.tex) を通じて、起点付きの射影枠の商は [滑らかな十七次元多様体の開部分](../../sections/product_weak_fano_seventeen_deformations_stack.tex) となる。無限小変形まで一致する。
[多様体、結合代数、アーベル圏の変形の同値](../../sections/product_weak_fano_seventeen_algebra.tex) は四項の自己準同型環を取る操作で与えられる。[接層と Hochschild コホモロジーの同型](../../sections/product_weak_fano_seventeen_obstruction.tex) は [小拡大の障害類](../../sections/product_weak_fano_seventeen_obstruction_class.tex) を一致させる。

### 二束の交換とフロップ

[二束の交換によるフロップ](../../sections/product_weak_fano_segre.tex) の [収縮先の抽象同型類](../../sections/product_weak_fano_segre_inverse.tex) は、順序を忘れた隣接二束を復元する。[グラフによる導来同値](../../sections/product_weak_fano_segre_kernel.tex) で [互いに反対の二つの像](../../sections/product_weak_fano_segre_kernel_pair.tex) が四本矢の Kronecker 箙の導来圏で交わる。
[共通の二項を除く](../../sections/product_weak_fano_segre_residual.tex) と、[残余圏の三角同値類で反転の軸を検出](../../sections/product_weak_fano_segre_residual_invariant.tex) できる。
[収縮先の全変形は局所自明](../../sections/product_weak_fano_segre_stack.tex) で、[解消の選択が有限エタール二重被覆](../../sections/product_weak_fano_segre_stack_open.tex) となる。

### ホロノミーとテンソル積の一意分解

[射影因子の持上げ](../../sections/product_weak_fano_holonomy.tex) と [ホロノミーの分類](../../sections/product_weak_fano_holonomy_six.tex) で、傾き安定な六次元の表現は可換点で普遍商の対称二乗、それ以外で全射影ユニタリ群となる。
[任意個の Steiner 束のテンソル積の一意分解](../../sections/product_weak_fano_holonomy_tensor.tex) により、[特異部分の台と余法束](../../sections/product_weak_fano_holonomy_tensor_proof.tex) だけから収縮先が決まる。[積の安定性と部分トレース](../../sections/product_weak_fano_holonomy_factors.tex) に加え、[特殊化での各行列代数の一意性](../../sections/product_weak_fano_holonomy_factors_limit.tex) を得る。[相異なる傾き安定因子の組は積で局所閉埋込み](../../sections/product_weak_fano_holonomy_immersion.tex) を与え、[二束の隣接は階数 36 の安定束のコホモロジー条件](../../sections/product_weak_fano_holonomy_immersion_graph.tex) で扱える。[第一無限小近傍](../../sections/product_weak_fano_segre_neighbourhood.tex) で積の射影同型が決まり、[第二近傍の同型](../../sections/product_weak_fano_segre_neighbourhood_second.tex) は全て収縮先に一意に延長する。[向かい合う二位置を結ぶ切断](../../sections/product_weak_fano_segre_opposite.tex) を特異部分へ制限すると [双一次式の線型系](../../sections/product_weak_fano_segre_opposite_linear.tex) が戻る。

### 量子鉛筆と十四成分の境界

[量子閉代表での十四成分と Cremona 変換](../../sections/product_quantum_cremona.tex) から [二つの四次模型を持つ K3 鉛筆](../../sections/product_quantum_cremona_k3.tex) が得られ、各々の節点数は 16 から反対階数を引いた値となる。[節点四面体の復元](../../sections/product_quantum_tetrahedron.tex) によって、[母数を固定した一般の K3 曲面と一つの準偏極](../../sections/product_quantum_tetrahedron_polarized.tex) だけで全量子閉代表を分類できる。[四面体境界の重心細分](../../sections/product_quantum_kulikov.tex) を双対複体とする [III型退化](../../sections/product_quantum_kulikov_model.tex) に八枚の次数 6 と六枚の次数 4 の曲面が現れる。[四つの六角形の直線束](../../sections/product_quantum_hexagons.tex) と [平滑化の一次の切断](../../sections/product_quantum_hexagons_smoothing.tex) により、退化上でも圏を復元できる。

[二十の相異なる臨界値](../../sections/product_quantum_lefschetz.tex) があるとき、[一般 K3 曲面の Picard 格子](../../sections/product_quantum_lefschetz_picard.tex) は境界曲線が生成する階数 11 の格子となる。[全係数での特異値の上界](../../sections/product_quantum_complex.tex) により、[複素数上の一枚の準偏極 K3 曲面](../../sections/product_quantum_complex_intrinsic.tex) からも全量子閉代表を復元できる。[対数 Hessian の階数](../../sections/product_quantum_fixed.tex) から、実母数を 13 に固定しても [A 型の有理二重点だけを許す正規 K3 模型の平坦族](../../sections/product_quantum_fixed_singularities.tex) が得られる。

[種数 23 の偏極](../../sections/product_quantum_genus_twenty_three.tex) 一つから二射影が戻り、[固定母数での全量子閉代表との一対一対応](../../sections/product_quantum_genus_twenty_three_moduli.tex) となる。[非被約な底での偏極同型](../../sections/product_quantum_genus_stack.tex) と [像の相対的な条件](../../sections/product_quantum_genus_stack_image.tex) も得られる。[位数 2 の Brauer 障害](../../sections/product_quantum_genus_brauer.tex) を消す [種数 39 の普遍直線束](../../sections/product_quantum_genus_brauer_open.tex) でも同じ分類になる。

### K3 自己同型と十節点への特殊化

[三つの四次表示](../../sections/product_weak_fano_k3.tex) から [固定点を持たない K3 自己同型](../../sections/product_weak_fano_k3_map.tex) を得る。
[解消の導来同値の制限](../../sections/product_weak_fano_twists.tex) は可換点で交換と十個の逆球面捻りを与える。
[節点補正後の作用](../../sections/product_weak_fano_nodes_action.tex) は二偏極の直交補で −1 となる。
[自己同型の型](../../sections/product_weak_fano_entropy_types.tex) は節点 0〜7 個で双曲型、8 個で放物型、10 個で Enriques 対合となる。
[双曲型の周期曲線](../../sections/product_weak_fano_periodic.tex) は節点を通る平面と二次曲面で検出できる。

### 節点空間と収縮直線による圏の分類

[節点出現の因子](../../sections/product_weak_fano_chow_sections.tex) は各非可換点で次数 20 となり、点対応の曲面部分が次数 2 なら 10 と 10 に分かれる。
[五次元の節点空間](../../sections/product_weak_fano_trisecants_inverse.tex) の抽象同型類から向きを除き一辺が戻る。
[収縮直線の抽象五次元空間](../../sections/product_weak_fano_lines_inverse.tex) からは向きも戻る。
[相異なる直線空間の非交和](../../sections/product_weak_fano_unmarked.tex) は起点なしの圏を分類し、連結成分数が最小周期を与える。

### 可換点での平坦極限と変形

[可換点での平坦極限](../../sections/product_weak_fano_blowup.tex) は最初の非零法方向で決まる五次元の因子である。
[極限の抽象同型](../../sections/product_weak_fano_direction_inverse.tex) から一次変形の方向が射影変換を除いて一意に戻る。
[五次元空間の変形](../../sections/product_weak_fano_sheaf_artin.tex) は底を固定すると障害を持たず接空間は 45 次元である。
[境界の局所モジュライ](../../sections/product_weak_fano_slice_moduli.tex) では評価核が定数となる条件が例外因子を与える。
[六成分からの極限](../../sections/product_weak_fano_poisson_arcs.tex) を、復元された Poisson 構造とその成分で判定できる。

### 半標準曲線と中間 Jacobi 多様体

[滑らかな直線空間](../../sections/product_weak_fano_spin.tex) には種数 21 の半標準曲線が対応し、[二つの残余線型系](../../sections/product_weak_fano_spin_classes.tex) を持つ。
[一次元の場合の起点付き分類](../../sections/product_weak_fano_ruling_inverse.tex) は半標準束と一つの全次数零の線束で非被約な曲線にも及ぶ。
[滑らかな五次元空間の中間 Jacobi 多様体](../../sections/product_weak_fano_jacobian.tex) は主偏極込みでその曲線の Jacobi 多様体となる。
[内在的な三次式](../../sections/product_weak_fano_cycle.tex) の Abel–Jacobi 像は線束の差となり、[標識付きの復元](../../sections/product_weak_fano_cycle_torelli.tex) に使える。

## 成分別の証明と交叉

### 複比六直線型の中心と分岐

[第三の分割と中心](../../sections/bell_center_finite.tex)。[二色の四元数代数](../../sections/bell_quaternion_center.tex)。[種数一の二重被覆と二つの多角形](../../sections/bell_cover_inverse.tex) で全域。[分岐四次曲面による復元](../../sections/bell_ruled_inverse.tex)。 [二色の次数](../../sections/bell_birational.tex) で [二つの四元数](../../sections/bell_birational_symbols.tex) に分解できる。[二つの境界の可除代数](../../sections/bell_birational_boundary.tex) は双有理に一致する。 [二段の分岐](../../sections/bell_valuation.tex) で [曲面の閉点の上](../../sections/bell_valuation_curve.tex) を除き、[一変数の零と極](../../sections/bell_valuation_horizontal.tex) から楕円曲線と二重被覆を得る。 他の付値からの候補は [二つの平方類](../../sections/bell_vertical.tex) と [母数の比](../../sections/bell_vertical_ratio.tex) により [三つの中間曲線への被覆](../../sections/bell_vertical_curves.tex) になる。 [座標の交点](../../sections/bell_division.tex) と [三つの中間曲線の分岐](../../sections/bell_division_axis.tex) を調べると、[一般点の可除代数](../../sections/bell_division_inverse.tex) は滑らかな範囲で圏を復元し、二つの境界だけを同一視する。 付値を固定すると [四点](../../sections/bell_residue_symmetry.tex) への [可除代数の作用](../../sections/bell_residue_symmetry_lift.tex) に対し [圏からの作用](../../sections/bell_residue_symmetry_abelian.tex) は指数二または四になる。

### 調和六直線型の双有理分類

[四元群の二対合](../../sections/bell_mixed_field.tex) から [先頭項の付値と中心](../../sections/bell_mixed_field_center.tex) を求める。[埋込みの行列式](../../sections/bell_mixed_field_norm.tex) は奇数になる。 [四乗根を吸収](../../sections/bell_mixed_division.tex) することで [一般点が保つ六直線の母数の平方](../../sections/bell_mixed_division_sign.tex) を得る。[両 Bell 成分に共通する双有理類](../../sections/bell_mixed_division_meeting.tex) には三類の圏がある。 [非捩れの中心の射](../../sections/bell_mixed_line.tex) から [三点の置換と圏の作用の差](../../sections/bell_mixed_line_action.tex) を得る。[量子トーラスへの埋込み](../../sections/bell_mixed_line_exclusion.tex) は全母数で存在しない。

### 等調和五直線型の一般点と三捩れ

Eisenstein型の二成分にも、[非固定の変曲点](../../sections/elliptic_nine.tex) と [第三 Veronese の中心](../../sections/elliptic_nine_center.tex) を通じて [等調和三次への三重被覆](../../sections/elliptic_nine_cubic.tex) が現れる。 [跡の行列式](../../sections/elliptic_nine_order.tex) と [巡回剰余体](../../sections/elliptic_nine_order_local.tex) から、[完備化](../../sections/elliptic_nine_order_places.tex) を通じて [作用付きのBrauer類](../../sections/elliptic_nine_order_symbol.tex) まで一致する。 [巡回積](../../sections/elliptic_nine_field.tex) を戻すと [三成分の分数体が同型](../../sections/elliptic_nine_field_identity.tex) になるが、[二付値での一次の次元](../../sections/elliptic_nine_field_centers.tex) が (1,3)、(3,1)、(2,2) と分かれる。[三つの圏の復元](../../sections/elliptic_nine_field_classes.tex) は二付値の非空部分集合と一対一である。

[二つの量子平面](../../sections/isolated_division.tex) と [中心式](../../sections/isolated_division_forms.tex) から [有理中心上の次数九の可除環](../../sections/isolated_division_center.tex) を得る。 [周期三の類](../../sections/isolated_branch.tex) から [三重被覆](../../sections/isolated_branch_residue.tex) を取ると [等調和楕円曲線と三捩れ](../../sections/isolated_branch_curve.tex) が現れる。 [残る類](../../sections/isolated_places.tex) と [曲線体上の記号](../../sections/isolated_places_curve.tex) で [縦の付値](../../sections/isolated_places_vertical.tex) を除き [二つの付値を内在的に特徴付ける](../../sections/isolated_places_intrinsic.tex)。 [正則微分の倍率](../../sections/isolated_transport.tex) と [三結線の貼合せ](../../sections/isolated_transport_curve.tex) が [二つの横断方向を含む逆構成](../../sections/isolated_transport_inverse.tex) を与える。 [四元の交換関係](../../sections/isolated_pairs.tex) と [曲線への特殊化](../../sections/isolated_pairs_symbol.tex) で [五成分](../../sections/isolated_pairs_closed.tex) を区別する。 [負の反交換](../../sections/isolated_index.tex) と [中心上の次数](../../sections/isolated_index_finite.tex) でさらに五成分と反転の反対階数六を除く。 [有限作用](../../sections/isolated_cubic.tex) と [中心一次の商](../../sections/isolated_cubic_elliptic.tex) から位数四の二成分と中央の滑らかな点三次も除く。 [反転鉛筆での次数の偶奇](../../sections/reflection_norm_degree.tex) により反転も全て除く。 [剰余可除環](../../sections/isolated_tame.tex) には [巡回群で保たれる分岐付値](../../sections/isolated_tame_fixed.tex) という制約もある。 三次曲面鉛筆型の [固定点と三角形への分岐](../../sections/isolated_triangle.tex) 及び [三角形の回転](../../sections/isolated_triangle_torus.tex) で残りを除き、[全十七成分を通じたちょうど三つの圏](../../sections/isolated_triangle_full.tex) を得る。

三圏は [一つの滑らかな (2,2) 曲線](../../sections/isolated_grid.tex) と [二つの回転](../../sections/isolated_grid_rotations.tex) からも作れる。[二鉛筆の積](../../sections/isolated_grid_pencils.tex) は等調和五直線型を与え、[片方を三次偏極にする操作](../../sections/isolated_grid_three.tex) はEisenstein型の二成分を与える。 [対角環](../../sections/isolated_diagonal.tex) の [二次曲面模型](../../sections/isolated_diagonal_order.tex) で [分岐曲線は三捩れ移動による商](../../sections/isolated_diagonal_cover.tex) となり、[平面との比較](../../sections/isolated_diagonal_class.tex) ができる。 三圏の [二付値による分解](../../sections/isolated_open.tex) と [局所化](../../sections/isolated_open_laurent.tex) は [トーラス作用付きで同じ開部分](../../sections/isolated_open_model.tex) を与える。

[二曲面の層化](../../sections/isolated_surface_order.tex) で [三角行列](../../sections/isolated_surface_order_local.tex) の局所形が分岐に現れ、[加群圏を比較](../../sections/isolated_surface_order_morita.tex) できる。 [分岐上の吹上げ](../../sections/isolated_blowup.tex) と [一点の核](../../sections/isolated_blowup_perfect.tex) から [一つの例外対象](../../sections/isolated_blowup_sod.tex) が加わり、[次数七の del Pezzo 曲面上の二つの半直交分解](../../sections/isolated_blowup_link.tex) を得る。 [例外対象](../../sections/isolated_five.tex) と [三重被覆の点での評価](../../sections/isolated_five_plane.tex) で [五頂点の箙](../../sections/isolated_five_quiver.tex) を記述し、[二組の三つの代数](../../sections/isolated_five_classes.tex) を得る。 [Serre 関手](../../sections/isolated_sign.tex) から [曲面と一般点の類](../../sections/isolated_sign_reconstruction.tex) が戻るため、[二点を区別する分岐](../../sections/isolated_sign_surface.tex) で [導来二類と反対代数の交換](../../sections/isolated_sign_classes.tex) が分かる。 曲面の [単純の巡回](../../sections/isolated_heart.tex) から [一つのシフト](../../sections/isolated_heart_shift.tex) と [可逆両側加群](../../sections/isolated_heart_bimodule.tex) で導来同値を記述する。 [二つの完全列](../../sections/isolated_picard.tex) により [三重被覆への持上げ](../../sections/isolated_picard_base.tex) と [両側加群の行列式](../../sections/isolated_picard_degree.tex) が自己同値を区別する。 [平面の群](../../sections/isolated_picard_groups.tex) と [二次曲面の群](../../sections/isolated_picard_groups_quadric.tex) は半直積で、[次数七の群](../../sections/isolated_picard_groups_seven.tex) は自由アーベル群になる。 [共通の開部分から得る直線](../../sections/isolated_line_bundles.tex) では束が全て分裂し、幾何的な箙は六角形となる。

### 四面体型と対数表示

周期1。[二偏極](../../sections/quantum_picard.tex)と[長さ四と平面のデータ](../../sections/log_four_scheme.tex)で全域を復元。[量子閉代表を二点付き巡回四次で復元](../../sections/quantum_cyclic_category.tex)し[二重被覆と特異点で交叉を判定](../../sections/quantum_cyclic_incidence.tex)。[ガウス整数の鉛筆と二捩れ点付き楕円四次型の Kummer 曲面](../../sections/quantum_gaussian_kummer.tex)、[レベル四と同型群による分類](../../sections/quantum_modular_category.tex)。[中間楕円曲線を固定すると二十曲線を除く開 K3 とその有限商](../../sections/quantum_diagonal_category.tex)。[二本のグラフと六節点で分岐する二重被覆](../../sections/quantum_kummer_branch.tex)、[複素乗法なしでは抽象 K3 の整数周期から中間楕円曲線を復元](../../sections/quantum_transcendental_abstract.tex)。[調和な場合は三つの K3 と二捩れ点付き楕円四次型の Brauer 類](../../sections/quantum_harmonic_middle.tex)。[等調和では二次曲面の対角線と四尖点曲線の補集合](../../sections/quantum_equianharmonic_category.tex)。[その三重被覆は二次同種の積の Kummer](../../sections/quantum_cuspidal_kummer.tex)。[複素乗法での復元の全ファイバー](../../sections/quantum_cm_classification.tex)。[二単位面の部分解消と非閉類](../../sections/quantum_crepant_category.tex)。[安定群次元三の幾何商と特殊化](../../sections/quantum_geometric_quotient.tex)。[相異なる七点での交叉は印のない二次曲線の対で復元](../../sections/log_cayley_category.tex)。[可換点の四面値の方向から七点に特殊化](../../sections/log_direction_arc.tex)。[四直線分岐での三表示の貼合せ](../../sections/log_arrangement_glue.tex)。[被約七点までの分離的な幾何商](../../sections/log_quotient_separated.tex)。[無限遠二点の差と二点の K3 の境界](../../sections/log_elliptic_difference.tex)。[固定直線を加えると中間楕円曲線の原点以外の全ての点](../../sections/log_fixed_line_elliptic.tex)。[二重平面への二段階の方向と留数比](../../sections/log_double_directions.tex)。[極大な分離的幾何商](../../sections/log_proper_category.tex)と[節点三次曲線の二捩れ点での吹上げ](../../sections/log_proper_surface.tex)。[フロップの三直線と二組の合流の非分離性](../../sections/log_flop_limits.tex)。[三平面の合流](../../sections/log_triple.tex)と[四本の曲線の逆フリップ](../../sections/log_triple_flip.tex)。[三重点を含む第二の分離的幾何商](../../sections/log_second_category.tex)。[二つの長さ三の点を加えて得る固有な商](../../sections/log_endpoint_category.tex)。[分離的な幾何商を持つ開集合を二つの極大な選択で分類](../../sections/log_maximal_two.tex)。[Cayley三次の商と尖点を持つ反標準曲線](../../sections/log_exchange_cusp.tex)。

四面体の辺の乗法的輸送と二重直線の一次の貼合せ。可換類に流入するときは双対空間の長さ四と汎関数、平面七点では完全四辺形。両側を結ぶ族の幾何には余地。

[六辺の一次ホモロジーの向き](../../sections/quantum_birational.tex) を使い [生成元の変換](../../sections/quantum_birational_triples.tex) から [全ての量子閉代表の双有理類](../../sections/quantum_birational_field.tex) を輸送の像と第三外積で判定する。 [同じ一般点を与える種数23の偏極 K3](../../sections/quantum_birational_k3.tex) は非捩れの場合に稠密となる。[二射影の交換](../../sections/quantum_birational_k3_opposite.tex) は第三外積の符号を変える。[両 Bell 成分との分離](../../sections/quantum_birational_k3_bell.tex) は全母数で成り立つ。

[種数23の一変数の判別式](../../sections/quantum_period_branch.tex) と [節点での射影周期](../../sections/quantum_period_branch_cycle.tex) により [分岐を保つ平行移動](../../sections/quantum_period_branch_shift.tex) を排除する。 [位数48の全対称群](../../sections/quantum_period_group.tex) だけで [有限被覆による周期の一致](../../sections/quantum_period_group_cover.tex) と [非常に一般の有理超越 Hodge 構造の比較](../../sections/quantum_period_group_hodge.tex) が決まる。 [輸送の像の共通部分](../../sections/quantum_period_inverse.tex) と [可除環の埋込み](../../sections/quantum_period_inverse_inclusion.tex) を使い、解析的に非常に一般の圏を [偏極なしの K3 と一般点で復元](../../sections/quantum_period_inverse_category.tex) する。

[六つの二次式の完全交叉](../../sections/quantum_critical_surface.tex) と [六十四直線での射影接錐](../../sections/quantum_critical_surface_cone.tex) から、[判別因子の既約性と一般の節点の一意性](../../sections/quantum_critical_surface_branch.tex) を得る。 [アフィン部分の滑らかさ](../../sections/quantum_critical_canonical.tex) と [十八点を通る二次式](../../sections/quantum_critical_canonical_points.tex) により [順序付きの分岐因子の標準模型](../../sections/quantum_critical_canonical_model.tex) を得る。標準類の平方 504、幾何種数 93。

母数を 13 に固定し、[全空間のトーラス部分](../../sections/quantum_fixed_picard.tex) と [二重曲線の近くの小トーラス](../../sections/quantum_fixed_picard_boundary.tex) から [十四本による一般 Picard 群の生成](../../sections/quantum_fixed_picard_lattice.tex) を整数係数で得る。 [消滅球面の張る空間](../../sections/quantum_fixed_monodromy.tex) と [根の連結性](../../sections/quantum_fixed_monodromy_roots.tex) から [モノドロミーの閉包](../../sections/quantum_fixed_monodromy_group.tex) は直交群全体となる。 [同時モノドロミー](../../sections/quantum_joint_period.tex) と [Hodge 群](../../sections/quantum_joint_period_circle.tex) は [一つの双有理類での有限個の選択](../../sections/quantum_joint_period_inverse.tex) で独立に動く。 [直交群の不変量](../../sections/quantum_hodge_cycles.tex) により [各曲面十個までの積の有理 Hodge 予想](../../sections/quantum_hodge_cycles_product.tex) が従う。[十一個では最高外積](../../sections/quantum_hodge_cycles_det.tex) が加わる。

[頂点の置換](../../sections/quantum_critical_quotient.tex) と [十八本の例外曲線の作用](../../sections/quantum_critical_quotient_elliptic.tex) を調べると [圏のモジュライの判別曲面](../../sections/quantum_critical_quotient_model.tex) は標準類の平方 21、幾何種数 7 の一般型になる。 [三つの対合](../../sections/quantum_critical_inversion.tex) を使って [二射影の交換まで許した商](../../sections/quantum_critical_inversion_field.tex) を求めると [楕円曲線の鉛筆](../../sections/quantum_critical_inversion_pencil.tex) が現れる。 [これは楕円 K3](../../sections/quantum_critical_elliptic.tex) で、[切断の高さ](../../sections/quantum_critical_elliptic_height.tex) の最小値 2/3 と [階数15の原始部分格子](../../sections/quantum_critical_elliptic_section.tex) を得る。

[判別因子の全同種写像での既約性](../../sections/quantum_critical_cover.tex) から [非常に一般の判別点の復元](../../sections/quantum_critical_cover_orbit.tex) を得る。同じ可除環の上で [特異な K3 の圏は一つ](../../sections/quantum_critical_cover_inverse.tex) である。

[交換の商の三切断](../../sections/quantum_critical_sections.tex) と [最短切断の一意性](../../sections/quantum_critical_sections_minimal.tex) から [判別式128の原始格子](../../sections/quantum_critical_sections_lattice.tex) を得る。 [二つの良い還元](../../sections/quantum_critical_reduction.tex) での [跡](../../sections/quantum_critical_reduction_trace.tex) と判別式の比較から、これが [Picard群の全体](../../sections/quantum_critical_reduction_rank.tex) である。

[四つの偶拡大](../../sections/quantum_critical_overlattice.tex) から一つを内在的に選び、[法2の平面](../../sections/quantum_critical_overlattice_plane.tex) で元の格子に戻す。[選択は二十通り](../../sections/quantum_critical_overlattice_reverse.tex) である。 [主偏極の構成](../../sections/quantum_critical_jacobian.tex) と [等長写像の持上げ](../../sections/quantum_critical_jacobian_lift.tex) で [種数二の曲線](../../sections/quantum_critical_jacobian_curve.tex) が定まる。

[六点のマッチング](../../sections/quantum_critical_matchings.tex) による [九辺の分解](../../sections/quantum_critical_matchings_graph.tex) も残せば、[種数二曲線から判別曲面の商と同じ格子を持つK3を復元](../../sections/quantum_critical_matchings_inverse.tex) できる。 [Richelot同種写像](../../sections/quantum_critical_richelot.tex) は [他の三つの拡大](../../sections/quantum_critical_richelot_three.tex) を与え、[四曲線は互いに異なる](../../sections/quantum_critical_richelot_distinct.tex)。 [二つの商からの復元](../../sections/quantum_critical_four_curves.tex) を使って [三曲線の順序のない集合で分類](../../sections/quantum_critical_four_curves_unmarked.tex) できる。[中心を固定すると二十曲面](../../sections/quantum_critical_four_curves_twenty.tex) となる。

[トーラス周期](../../sections/quantum_torus_period.tex) の [三、四、六次の係数](../../sections/quantum_torus_period_cycles.tex) だけで [全量子閉代表を二射影の交換まで復元](../../sections/quantum_torus_period_inverse.tex) できる。 [周期の一次変化](../../sections/quantum_period_volume.tex) から作る [二重被覆で順序も復元](../../sections/quantum_period_volume_double.tex) でき、[重根と二組の逆数対](../../sections/quantum_period_volume_opposite.tex) で分岐する。

[周期の値の重み](../../sections/quantum_period_blowup.tex) と [二単位面を表す直線](../../sections/quantum_period_blowup_axis.tex) を使い [極大な分離的幾何商を二段の吹上げで得る](../../sections/quantum_period_blowup_moduli.tex)。 [二次曲線束](../../sections/quantum_period_conic.tex) で [貼合せと留数](../../sections/quantum_period_conic_transport.tex) を測り、[第一段を省いた時の合流](../../sections/quantum_period_conic_loss.tex) を説明する。

[非閉類の平坦な延長](../../sections/quantum_period_extension.tex) は [三変数を固定](../../sections/quantum_period_extension_lattice.tex) しても一意でなく、[別の特殊圏](../../sections/quantum_period_extension_zero.tex) が現れる。 [一項の主部](../../sections/quantum_period_limits.tex) も含めて [三つまたは四つの特殊圏](../../sections/quantum_period_limits_count.tex) があり、[有理第一積分](../../sections/quantum_period_limits_integral.tex) が変化する。

全域で往復。二次曲面との交叉を比較できる。

### 二次錐と切断

周期1。[二次錐](../../sections/ore_cone.tex)、[共鳴の二次因子](../../sections/ore_cone_boundary.tex)、[全域での往復](../../sections/ore_ruled_incidence.tex)。[反復切断の二捩れ点付き楕円曲線四つで一般に復元](../../sections/ore_iterates_four.tex)。[調和と衝突を避ける六回での復元と五回の反例](../../sections/ore_iterates_six.tex)。[四曲線の関係を保つ局所写像の剛性](../../sections/ore_powers_maps.tex)。[印と順序を忘れた四因子の積の同種類で非常に一般の圏を復元](../../sections/ore_elliptic_product_inverse.tex)、[三曲線の同型類の組なら一般に三百二十四圏](../../sections/ore_elliptic_product_three.tex)。[中央と負の交叉で奇数三回の積から復元](../../sections/ore_odd_product.tex)。[Walsh の交叉を位数四で識別](../../sections/ore_odd_walsh.tex)。

三切断と二本の固定母線を使う [種数 3 の K3 曲面](../../sections/ore_cover_polar.tex) では [複比で中央の切断を検出](../../sections/ore_cover_image.tex) できる。 [非調和で固定点を避ければ重根を含めて束付き K3 で圏を分類](../../sections/ore_quartic_class.tex) し、[楕円曲面の特異ファイバー](../../sections/ore_quartic_fibres.tex) を決定した。 [j 函数の次数が 12 なら楕円鉛筆で復元](../../sections/ore_jpencil_class.tex) でき、[次数 6 では一、二、三圏が実現](../../sections/ore_jpencil_three.tex) する。 [非常に一般の Picard 数は 16](../../sections/ore_picard_rank.tex) で [格子の判別式は 64](../../sections/ore_picard_glue.tex)。

[二本を選んだ六直線と圏の往復](../../sections/ore_six_criterion.tex) では [Gale 変換を三点での二次変換として実現](../../sections/ore_six_gale.tex) する。 [網の判別と符号商の分岐の交換](../../sections/ore_diagmark.tex) を許した [次数八の偏極と対合の積](../../sections/ore_diagmark_category.tex) でも分類できる。[直線を持つ条件](../../sections/ore_diagmark_line.tex) は底の倍率が負の一となることである。

[調和な二対を持つ種数二曲線](../../sections/ore_kleinpair.tex) は六方向が合流しても使え、[同じKummer曲面](../../sections/ore_kleinpair_plane.tex) を与える。[三対合](../../sections/ore_kleinpair_boundary.tex) で重根と二捩れ点付き楕円四次型との交叉を区別する。

[全ての対角型の偶符号商](../../sections/ore_signquot.tex) で [十五節点の原始包](../../sections/ore_signquot_code.tex) と [降りる二次元サイクル](../../sections/ore_signquot_cycles.tex) を求める。 [四分の一の引戻し](../../sections/ore_quarterpull.tex) で超越格子を比較し、[Gale双対での抽象同型](../../sections/ore_quarterpull_gale.tex) と [Picard数十六での一意な逆構成](../../sections/ore_quarterpull_recover.tex) を得る。 [半スピン表現](../../sections/ore_signclass.tex) で [偶Clifford類を解消へ延ばし](../../sections/ore_signclass_clifford.tex)、[超越格子の平方の半分の偶奇と同定](../../sections/ore_signclass_parity.tex) する。 [代数的特性元](../../sections/ore_oddcurve.tex)、[完全交叉上の奇数次数](../../sections/ore_oddcurve_up.tex)、[十五点を奇数重複度で通る奇数次の分裂曲線](../../sections/ore_oddcurve_plane.tex) は同じ消滅を判定する。

[特性元の最小の長さ](../../sections/ore_oddmin.tex) は [六接線と同値](../../sections/ore_oddmin_conic.tex) で、[調和な二対の族で周期が五次元を張る](../../sections/ore_oddmin_span.tex)。 [二次錐の三母数の周期](../../sections/ore_oddperiod.tex) と [二階微分の判定](../../sections/ore_oddperiod_span.tex) により、[Picard数十七の消滅域と非消滅域がそれぞれ解析的に稠密](../../sections/ore_oddperiod_dense.tex) となる。

[Gale双対の直積上の半スピン束](../../sections/ore_spinor.tex) は [節点で二つの楕円鉛筆に分かれ](../../sections/ore_spinor_sections.tex)、[階数五以上では安定](../../sections/ore_spinor_stable.tex) である。 [切断の外積による偶符号軌道の分離](../../sections/ore_spinpoint.tex)、[分岐](../../sections/ore_spinpoint_free.tex) と [節点での双方向](../../sections/ore_spinpoint_node.tex) の接同型を得る。 [点層の判定](../../sections/ore_spinfun.tex) で [半スピン変換](../../sections/ore_spinfun_images.tex) を調べ、[異なる軌道の像の直交性](../../sections/ore_spinfun_orthogonal.tex) を得る。 [指標間の拡大](../../sections/ore_spinext.tex) を [全次数で比較](../../sections/ore_spinext_pair.tex) して [偶符号の中心拡大による同変導来圏とGale双対の同値](../../sections/ore_spinext_equivalence.tex) を得る。 [百二十点を吹き上げて](../../sections/ore_spinblow.tex) [解消上のAzumaya代数を作り](../../sections/ore_spinblow_azumaya.tex)、[例外曲線の点を長さ二の層に移す](../../sections/ore_spinblow_kernel.tex)。 [接方向と法方向](../../sections/ore_spinmckay.tex) の比較から [解消のねじれた導来圏と完全交叉の導来同値](../../sections/ore_spinmckay_equivalence.tex) を構成した。[例外曲線は二つの楕円鉛筆の束の間の非分裂拡大](../../sections/ore_spinmckay_curve.tex) を全て与える。

[ねじれた圏から抽象曲面が戻り](../../sections/ore_spinhodge.tex)、[唯一の整数拡大](../../sections/ore_spinhodge_lattice.tex) と [超越格子の原始埋込み](../../sections/ore_spinhodge_period.tex) が得られる。 [六本の星](../../sections/ore_sixperiod.tex) から [平方負の一の壁](../../sections/ore_sixperiod_roots.tex) を特定し、[壁の外の全周期を六直線で実現](../../sections/ore_sixperiod_plane.tex) する。

[グラフの判別形式](../../sections/ore_lagrangian.tex) を使うと [三対分割が非零元、二本の印が極大等方平面](../../sections/ore_lagrangian_match.tex) になる。[各置換の二つの持上げ](../../sections/ore_lagrangian_action.tex) を区別する。 [三対の交点での二次変換](../../sections/ore_galelift.tex) による [判別群上の中心元](../../sections/ore_galelift_center.tex) で [付番した配置の双対までの復元](../../sections/ore_galelift_labels.tex) を得る。 [周期線と極大等方平面](../../sections/ore_periodpair.tex) または [抽象K3曲面と原始埋込みに同じ印](../../sections/ore_periodpair_surface.tex) を付け、[六方向の圏を双方向に構成](../../sections/ore_periodpair_category.tex) する。 [偶部分からの交代空間](../../sections/ore_lagmark.tex) を使うと、Picard数十六では [抽象K3曲面と一平面](../../sections/ore_lagmark_surface.tex)、または [ねじれた積分変換で移す一平面](../../sections/ore_lagmark_twisted.tex) だけでよい。

[三交点を通る分裂直線](../../sections/ore_matchroot.tex) と [平方負の二の根](../../sections/ore_matchroot_sign.tex) を対応させ、[指定平面で方向の合流を検出](../../sections/ore_matchroot_fibre.tex) する。 [六文字対称群の外部自己同型](../../sections/ore_rootwall.tex) により [非特性の根系は八候補](../../sections/ore_rootwall_blocks.tex) となり、[三次曲面でのEckardt点](../../sections/ore_rootwall_cubic.tex) に対応する。

[四つの最大配置](../../sections/ore_rootexamples.tex) を使い、[共通の接円錐曲線の有無を含め全十四型を実現](../../sections/ore_rootexamples_realize.tex) して、[十五通りの射影での重根数](../../sections/ore_rootexamples_marks.tex) を求めた。 [重根を含む逆構成](../../sections/ore_pairfold.tex) と [楕円鉛筆の比較](../../sections/ore_pairfold_pencil.tex) により [周期による圏の分類を重根まで拡張](../../sections/ore_pairfold_category.tex) した。

[直線付き三次曲面の復元](../../sections/ore_tritangent.tex)、[自己同型の核](../../sections/ore_tritangent_kernel.tex)、[判別五点と特異点](../../sections/ore_tritangent_singular.tex) を証明した。 [直線上の二点](../../sections/ore_cubicmark.tex) と [三組を交換する対合](../../sections/ore_cubicmark_exchange.tex) により [次数十二の非調和な圏を分類](../../sections/ore_cubicmark_category.tex) し、[調和な場合の印](../../sections/ore_cubicmark_harmonic.tex) も定めた。 [十六本の交点表](../../sections/ore_doublesix.tex) と [二十組の二重六直線](../../sections/ore_doublesix_rows.tex) を使い、[双対六点の吹上げ](../../sections/ore_doublesix_plane.tex) で [二列を区別しない選択が圏を分類](../../sections/ore_doublesix_category.tex) する。

[四次式の反転条件](../../sections/ore_cubictriangle.tex) を [別の辺の五点の対合](../../sections/ore_cubictriangle_shift.tex) に移すと、[反転の四直線の分類と同じ三角形](../../sections/ore_cubictriangle_classes.tex) が現れる。 [次数四のdel Pezzo曲面の判別五点](../../sections/ore_quintets.tex) が対称な軌跡では [一般に唯一の対合](../../sections/ore_quintets_symmetry.tex) があり、[他の二十六本では一般に対称性が消える](../../sections/ore_quintets_unique.tex)。 [指定を全て外した三次曲面の判定](../../sections/ore_eightclasses.tex) で [三次元の族の一般点に八圏](../../sections/ore_eightclasses_count.tex) が対応し、[反転の四角形への対応](../../sections/ore_eightclasses_reflection.tex) が得られる。 [一点の交換](../../sections/ore_dihedral.tex) と [二辺の交換](../../sections/ore_dihedral_swap.tex) は [二面体群によるGalois被覆](../../sections/ore_dihedral_galois.tex) の二生成元である。 [二十七直線のモノドロミー](../../sections/ore_dihedralweyl.tex) は [十六本を四つずつに分け](../../sections/ore_dihedralweyl_blocks.tex)、[位数16の核を通じて八圏に正則に作用](../../sections/ore_dihedralweyl_image.tex) する。

[調和と重根のPicard数の差](../../sections/ore_fourperiods.tex) で [中心による周期の変化](../../sections/ore_fourperiods_centre.tex) を検出し、[四つの超越部分の間に非零有理Hodge射がなく](../../sections/ore_fourperiods_hodge.tex)、[捻った導来同値も存在しない](../../sections/ore_fourperiods_twist.tex) ことを示した。 [八つの交換子群](../../sections/ore_eightfields.tex) と [指定のない三次曲面での一般点からの復元](../../sections/ore_eightfields_detect.tex) を使い、[四つのK3と二種類の対合で決まる八角形](../../sections/ore_eightfields_cycle.tex) を得た。

[三次曲面上の一点と節点四次のWeierstrass点](../../sections/ore_markbridge.tex) から、[反転の三角形と三重点](../../sections/ore_markbridge_reflection.tex) には [種数二曲線による分類](../../sections/ore_markbridge_genus.tex) も得られる。 [長さ二の点を持つ七点から反転への写像](../../sections/ore_markforget.tex) は [一般に十六枚で群はW(D5)](../../sections/ore_markforget_monodromy.tex) となり、[分岐点での極限は尖点](../../sections/ore_markforget_cusp.tex) になる。

[対合の持上げが固定する二点](../../sections/ore_markedsix.tex) により [稠密開部分を全ての順序付き六点で分類](../../sections/ore_markedsix_bijection.tex) し、[三つの複比からの往復](../../sections/ore_markedsix_ratios.tex) を得た。 [二生成元の置換](../../sections/ore_eventheta.tex) が [二偶シータ標数の安定群](../../sections/ore_eventheta_pairs.tex) となり、[指定のない三次曲面の像は二標数付き種数二のモジュライと双有理](../../sections/ore_eventheta_cubic.tex) である。

[二固定点を避ける二次因子の全域](../../sections/ore_sixcollision.tex) に [八つの衝突](../../sections/ore_sixcollision_table.tex) が現れ、[他成分との五交叉と交換](../../sections/ore_sixcollision_components.tex) を表す。 [安定六点からの写像](../../sections/ore_sixstable.tex) は [一点と四直線の吹上げ](../../sections/ore_sixstable_blowup.tex) であり、[二捩れ点付き楕円四次型の安定対との収縮の違い](../../sections/ore_sixstable_segre.tex) が分かる。

固定母線では [三型](../../sections/ore_fixedmark.tex) と [二重被覆](../../sections/ore_fixedmark_six.tex) が現れ、[六点の極限と分離性の障害](../../sections/ore_fixedmark_limit.tex) が分かる。 [対合の符号](../../sections/ore_biquotient.tex) によって [種数二曲線と一つの印](../../sections/ore_biquotient_curve.tex) から圏が戻る。滑らかな場合は [楕円曲線の接合](../../sections/ore_biquotient_elliptic.tex) に等しい。 第一型は [有理楕円曲面](../../sections/ore_half.tex) に [一つの二捩れと一ファイバー](../../sections/ore_half_class.tex) を指定すれば復元でき、[二つの商曲線](../../sections/ore_half_quotients.tex) も戻る。 [二つの星型](../../sections/ore_kulikov.tex) を持つ [II型Kulikov模型](../../sections/ore_kulikov_model.tex) の [どちらの面を選ぶかが符号](../../sections/ore_kulikov_choice.tex) である。 [接合曲線の二捩れ](../../sections/ore_endselect.tex) により [一面を選んだ抽象曲面](../../sections/ore_endselect_intrinsic.tex) が圏を分け、[二面の交換条件](../../sections/ore_endselect_unordered.tex) も得る。 二捩れ点付き楕円四次型との交叉では [底の二次変更](../../sections/ore_third.tex) により [III型の四つの有理曲面](../../sections/ore_third_model.tex) と [四三重点](../../sections/ore_third_dual.tex) を得る。 [端の特異四ファイバー](../../sections/ore_outer.tex) で [印のないIII型から復元](../../sections/ore_outer_recovery.tex) し、[Walshは調和で検出](../../sections/ore_outer_walsh.tex) できる。

[放物型を含む複比](../../sections/ore_parabolic.tex) で固定点を避ける範囲が [三次元アフィン空間](../../sections/ore_parabolic_quotient.tex) となる。[合流と恒等の場合](../../sections/ore_parabolic_limit.tex) の残る四族での極限も決まる。 放物型では [有理楕円曲面](../../sections/ore_translation.tex) 上の [複比の分岐対による復元](../../sections/ore_translation_class.tex) で [一ファイバーの指定の役割](../../sections/ore_translation_unmarked.tex) が分かる。 [重根も保つ合流](../../sections/ore_parahalf.tex) で [二星型の面](../../sections/ore_parahalf_limits.tex) を含む [II型模型](../../sections/ore_parahalf_model.tex) が得られる。 [非零二捩れの決定](../../sections/ore_parapair.tex) で [有理曲面と反標準曲線](../../sections/ore_parapair_class.tex) と [印を付けないII型](../../sections/ore_parapair_glue.tex) から圏が戻る。

放物型と負の交叉では [二切断の一致](../../sections/ore_parathird.tex) を [星型に沿い解消](../../sections/ore_parathird_resolve.tex) すると [三面のIII型](../../sections/ore_parathird_model.tex) が得られる。 [両交線が負となる一面](../../sections/ore_paracap.tex) は [印のない有理曲面](../../sections/ore_paracap_surface.tex) として十分で、[四面の型と合わせても分類](../../sections/ore_paracap_union.tex) が得られる。

[二次錐の八圏と反転・Walshの切断の一軌道](../../sections/ore_thetaorbit.tex) に [負の直線と七次の四圏](../../sections/ore_thetaorbit_counts.tex) が付き、[二つの貼合せ](../../sections/ore_thetaorbit_septic.tex) は付番後も独立である。 [負の最小周期一の二点](../../sections/ore_multiplierbridge.tex) は二次錐の倍率から決まり、[七次側の二次条件](../../sections/ore_multiplierbridge_special.tex) と [直線の降下と三つの二択](../../sections/ore_multiplierbridge_descent.tex) を得た。

[四捩れの二つの剰余類](../../sections/ore_fourtorsion.tex) と [複比の平方根](../../sections/ore_fourtorsion_evaluation.tex) により [滑らかな種数二の全域での負の最小周期一の圏](../../sections/ore_fourtorsion_category.tex) を復元した。 [四十五の四辺形](../../sections/ore_levelcover.tex) から [付番上の次数512の被覆](../../sections/ore_levelcover_ordered.tex) を得て、[百八十圏を分ける体を同時符号を除いたレベル四の体と同定](../../sections/ore_levelcover_jacobian.tex) した。

[Richelot同種写像の反対端の奇な細分](../../sections/ore_oddneighbor.tex) すなわち曲線の場合は [双対の一対からの一点](../../sections/ore_oddneighbor_mark.tex) により [負の圏を相互復元](../../sections/ore_oddneighbor_categories.tex) できる。 [端点を使う一切断と負の八圏](../../sections/ore_cutneighbor.tex)、[切断から切断への四対一](../../sections/ore_cutneighbor_four.tex)、[八圏を動かす群](../../sections/ore_cutneighbor_group.tex) と [反対端への二価対応](../../sections/ore_cutneighbor_reverse.tex) を得た。

[三点組の内外の衝突](../../sections/ore_elevenprym.tex) により、Jacobi多様体と十の偏極曲面の同時モノドロミーは [各曲面のシンプレクティック群](../../sections/ore_elevenprym_factor.tex) の [十一因子の直積に稠密](../../sections/ore_elevenprym_product.tex) となる。 [十一曲面の積のHodge類](../../sections/ore_twocutperiods.tex) と [切断百三十五軌道、解消百五、四次被覆二十五](../../sections/ore_twocutperiods_table.tex) を求め、[二つの構成を捻った導来圏でも区別](../../sections/ore_twocutperiods_derived.tex) した。

[負と七次の共通の被覆](../../sections/ore_kucommon.tex) は [三十二直線と反転の十六曲線](../../sections/ore_kucommon_lines.tex) を区別し、[同時モノドロミー](../../sections/ore_kucommon_product.tex) はその上のファイバー積になる。 [対称形式の対角による制限](../../sections/ore_levelsign.tex) は [分裂せず](../../sections/ore_levelsign_nosplit.tex)、[十五の隣接曲線の六点](../../sections/ore_levelsign_dual.tex) を同時に分けるとレベル四が得られる。

[十五のRichelot辺の交換条件](../../sections/ore_leveligusa.tex) は [井草四次の正則部分のBrauer群](../../sections/ore_leveligusa_brauer.tex) を与え、[特異直線での留数](../../sections/ore_leveligusa_residue.tex) も復元する。 [交換される隣接曲線の八・十・六](../../sections/ore_levelenriques.tex) により [Enriques商と反転の十六圏](../../sections/ore_levelenriques_bijection.tex) を復元し、[十の場合は井草型のWalsh圏](../../sections/ore_levelenriques_walsh.tex) を得る。

[十五節点と四点の忘却](../../sections/ore_ignodes.tex) で [節点の単純対象を分ける被覆](../../sections/ore_ignodes_cover.tex) は負の二択と同型であり、[一ペンタッドでレベル四の指数二の部分体](../../sections/ore_ignodes_level.tex) を得る。 [中心上の自己同値](../../sections/ore_igchoice.tex) と [単純対象の交換](../../sections/ore_igchoice_image.tex) を分離すると、[指定した圏の被覆は次数十六の六十四成分](../../sections/ore_igchoice_classes.tex) になる。 [五つの平方根](../../sections/ore_igfive.tex) の [Weyl群の全作用](../../sections/ore_igfive_weyl.tex) と [六次三次元多様体](../../sections/ore_igfive_sextic.tex) を得た。 [一本の直線の追加](../../sections/ore_igjoined.tex) で同値の前の被覆に戻り、[二ペンタッド](../../sections/ore_igjoined_pair.tex) の先の [任意の三ペンタッド](../../sections/ore_igjoined_three.tex) でレベル四を回復する。

[六十直線](../../sections/ore_igsextic.tex) の六重交点を [四直線分岐の二重平面](../../sections/ore_igsextic_points.tex) で置き換え、[標準類を保つ解消](../../sections/ore_igsextic_resolution.tex) を得た。 [標準体積6、幾何種数5](../../sections/ore_igcanonical.tex) で、[全双有理群はW(D5)](../../sections/ore_igcanonical_group.tex) となり、[六点とペンタッドの体](../../sections/ore_igcanonical_field.tex) も内在的に戻る。 [二次中間被覆](../../sections/ore_igpic.tex) と [楕円曲線の二次捩り](../../sections/ore_igpic_twist.tex) で [開部の有理Picard群の消滅](../../sections/ore_igpic_vanish.tex) を得る。 [構造層の計算](../../sections/ore_ighodge.tex) と [Euler数164](../../sections/ore_ighodge_euler.tex) から [h¹¹＝86、h²¹＝0、h³⁰＝5](../../sections/ore_ighodge_boundary.tex) と境界の全関係が従う。

四文字の指標には [十曲面の分岐](../../sections/ore_igcy.tex) から [Calabi–Yau模型](../../sections/ore_igcy_resolution.tex) を構成でき、[Kummer曲面の族で単連結](../../sections/ore_igcy_kummer.tex) である。 [分岐のEuler数と因子類](../../sections/ore_igrigid.tex) から [h¹¹＝70 の剛な三次元多様体](../../sections/ore_igrigid_hodge.tex) を得る。[六次の第三コホモロジーはこの五つの直和](../../sections/ore_igrigid_five.tex) となる。

付番を忘れるには [二符号とベクトル](../../sections/ore_igaffine.tex) に [四元体の倍率](../../sections/ore_igaffine_model.tex) を用い、[奇置換の符号](../../sections/ore_igaffine_odd.tex) を決める。 [正八面体での四群](../../sections/ore_igvector.tex) と [唯一のベクトル原点](../../sections/ore_igvector_fixed.tex) により [四軌道の大きさは2、2、30、30](../../sections/ore_igvector_orbits.tex) となる。 [符号を整合させ](../../sections/ore_igforget.tex)、[四つの空間を交代群と四群の商](../../sections/ore_igforget_quotient.tex) として [被覆自己同型](../../sections/ore_igforget_unique.tex) まで求めた。 [五乗根の例外を含む安定群](../../sections/ore_igspecial.tex) と [固定指定](../../sections/ore_igspecial_counts.tex) から [対称点での同一視](../../sections/ore_igspecial_all.tex) も分かる。

大きい方の各空間から [二次と三次の完全交叉](../../sections/ore_igpencil.tex) と [十二節点、二組の三直線](../../sections/ore_igpencil_nodes.tex) を得る。[一般ファイバーは次数六の準偏極K3曲面](../../sections/ore_igpencil_kthree.tex) に双有理である。 [標準形式](../../sections/ore_igkodaira.tex) が与える [小平次元一の飯高写像](../../sections/ore_igkodaira_klein.tex) であり、小さい方では [小平次元零でClebsch三次の二重構造](../../sections/ore_igkodaira_clebsch.tex) が現れる。 [全ての直線](../../sections/ore_igtriangles.tex) と [節点の四つの三角形](../../sections/ore_igtriangles_ratio.tex) から [準偏極K3の同型を決定](../../sections/ore_igtriangles_class.tex) できる。 大きい方は [点と三方向を持つK3曲面](../../sections/ore_igfivek.tex)、[次数十五の写像](../../sections/ore_igfivek_transfer.tex) の先の小さい方は [向き付きの五つのK3曲面](../../sections/ore_igfivek_small.tex) で一般点を分類できる。 [五次の判別式](../../sections/ore_igdecic.tex) から [標準束自明な十次模型](../../sections/ore_igdecic_model.tex) への [Clebsch三次の収縮](../../sections/ore_igdecic_collapse.tex) が分かる。 [二次元に動く別の種数二曲線](../../sections/ore_ighurwitz.tex) と [分岐一点の交代群被覆](../../sections/ore_ighurwitz_cover.tex) が [K3曲面の鉛筆に結び付く](../../sections/ore_ighurwitz_bridge.tex)。 [双対平面の共役な二方向](../../sections/ore_conjugate.tex) が [同じ二重平面を与える二圏](../../sections/ore_conjugate_partner.tex) を結ぶ。 [階数 16 で同じ型の楕円鉛筆は高々十五](../../sections/ore_fifteen_bound.tex)。 [非常に一般の抽象 K3 の上にちょうど二圏](../../sections/ore_exchange_count.tex) があり、[一般点と整超越格子を合わせると圏が戻る](../../sections/ore_exchange_hodge.tex)。 [交換は重根や調和にも延び、反転との交叉で積の Kummer が現れる](../../sections/ore_special_swap.tex)。 [調和の五点と二重被覆上の印](../../sections/ore_harmonic_six.tex)、[純平方、負、Walsh の交叉](../../sections/ore_harmonic_intersection.tex)、[定数の複比](../../sections/ore_harmonic_product.tex) も扱う。

[判別群からの六文字の作用](../../sections/ore_rootsix_action.tex) で [調和の位数四の自己同型](../../sections/ore_rootsix_quarter.tex) を調べた。 [十一軌道の楕円鉛筆](../../sections/ore_twelve_orbits.tex) から [非常に一般の調和な抽象 K3 を与える十二圏](../../sections/ore_twelve_count.tex) を決定した。 [超楕円曲線と楕円曲線の積の四次商](../../sections/ore_cyclic_surface.tex) と [定数 j の楕円鉛筆からの復元](../../sections/ore_cyclic_inverse.tex) では五点の合流も含む。 [種数 3 では Jacobi 多様体の単純性と Picard 数 16 が同値](../../sections/ore_gaussian_jump.tex) になる。 [最小 Picard 数の全域で整超越格子から曲線と四重被覆を復元](../../sections/ore_integral_torelli.tex) する。 [同変な楕円商を除いた偏極が抽象 K3 を決め](../../sections/ore_core_torelli.tex)、[階数 20 では一つの次数に帰着](../../sections/ore_core_maximum.tex) する。

[Sklyanin型と二捩れ点付き楕円四次型の二圏の種数 2 の商](../../sections/ore_reciprocal.tex) は [型 (1,2) の偏極](../../sections/ore_reciprocal_prym.tex) を与え、[Walsh との交叉で Picard 数は 18](../../sections/ore_reciprocal_walsh.tex) となる。 [五点合流との超越格子の比較と Kummer 性の排除](../../sections/ore_oddform_kummer.tex)。 [階数 18 の相反な二点では原始閉包から圏の母数を復元](../../sections/ore_lift_parameter.tex) できる。 [共通の像と三つの二重基底変換](../../sections/ore_starbase_triple.tex) で [四曲面の整周期の違い](../../sections/ore_starbase_lattices.tex) が現れる。 [位数四に不変な三つの非零二捩れ Brauer 類](../../sections/ore_threebrauer.tex) のうち [二つは種数二の曲線上の標識](../../sections/ore_threebrauer_pair.tex) で決まる。 [残る一つの核は二捩れ点で貼ったアーベル曲面の Kummer 曲面の整周期](../../sections/ore_glued_kummer.tex) になる。 [楕円 K3 の二捩れから二重切断と捻った積分変換を構成](../../sections/ore_jacobian_transform.tex) できる。 [三曲面上の種数一の鉛筆](../../sections/ore_threepartners.tex) と [指標の自己同型軌道](../../sections/ore_threepartners_orbits.tex) により [Walsh との交叉を含む四圏](../../sections/ore_threepartners_category.tex) が現れる。

[偏極も鉛筆も指定しない K3 曲面の像](../../sections/ore_recognize_image.tex) を、調和な五点とその合流の最小 Picard 数で、半分の交点形式と四次の Hodge 作用から特徴付ける。 [相反な二点では判別式 64 の K3 と別の K3 上の一指標が対応](../../sections/ore_recognizetwo_twist.tex) し、[純平方側と負側の各々で抽象曲面一つで分類](../../sections/ore_recognizetwo_abelian.tex) できる。 [調和な階数 16 の全域で鉛筆は十一軌道](../../sections/ore_eleven_action.tex) になる。 二点の比が原始三乗根になるかで [十二圏と十四圏](../../sections/ore_fourteen_count.tex) に分かれ、[十四圏の例](../../sections/ore_fourteen_example.tex) もある。

[一般点](../../sections/ore_field.tex) では切断が消え、[自己同型の二形](../../sections/ore_field_models.tex) のうち乗法型は [二つの倍率の生成群](../../sections/ore_field_quantum.tex) で分類できる。 [分数の先頭項](../../sections/ore_field_specialization.tex) により [閉代表でのスカラー交換子](../../sections/ore_field_specialization_group.tex) と [定数体の制限](../../sections/ore_field_specialization_countable.tex) が全成分で使える。 [倍率が独立](../../sections/ore_field_pair.tex) なときの [二つの対数成分](../../sections/ore_field_pair_closed.tex) での相手と、[一つの基底上の全ての圏](../../sections/ore_field_pair_inverse.tex) を決定した。 [二曲線の同種](../../sections/ore_field_isogeny.tex) の [無限遠の作用](../../sections/ore_field_isogeny_graph.tex) と [二つの比の剛性](../../sections/ore_field_isogeny_ratio.tex) を用いる。 [零因子と極因子](../../sections/ore_field_indices.tex) により、非常に一般なら [可除環と任意の二回の積の同種類](../../sections/ore_field_indices_pair.tex) で圏も回数も決まる。[一回では無限個](../../sections/ore_field_indices_one.tex) のままである。 二回の積は [Kummer曲面の超越部分](../../sections/ore_field_kummer.tex) の間の [非零のHodge射](../../sections/ore_field_kummer_factor.tex) だけで [同じ復元](../../sections/ore_field_kummer_inverse.tex) ができる。

[中心の比の特殊化](../../sections/ore_global.tex) を [Sklyanin型と楕円八次被覆型](../../sections/ore_global_center.tex) に適用し、中心が定数でスカラー交換子群が無限なら [二つの対数成分に限られる](../../sections/ore_global_support.tex) と分かる。 [二重直線の一次の差](../../sections/ore_lattice.tex) と [無限遠の最高係数](../../sections/ore_lattice_values.tex) が [二つの平行移動の復元](../../sections/ore_lattice_isomorphic.tex) を与える。 [基底付き楕円曲線](../../sections/ore_periods.tex) と [実直線の二差](../../sections/ore_periods_real.tex) に分かれ、[反対可除環との同型](../../sections/ore_periods_exchange.tex) も判定できる。 [平行移動となる切断](../../sections/ore_global_fibers.tex) と [自由階数二以上](../../sections/ore_global_fibers_quantum.tex) を含む [二条件下の全十七成分での分類](../../sections/ore_global_fibers_all.tex) を得る。

[指数行列の一意性](../../sections/ore_lattice_map.tex) から [周期の写像](../../sections/ore_lattice_map_composition.tex) と [最小の左右次数](../../sections/ore_lattice_map_degree.tex) が決まる。 [半線型行列式](../../sections/ore_wall.tex) を用いると [定数項の跳び](../../sections/ore_wall_constant.tex) は周期である。 [分数体から楕円曲線への関手](../../sections/ore_affine_curve.tex) は充満で、[部分可除環と同種対応](../../sections/ore_affine_curve_hecke.tex) と [外自己同型の全射](../../sections/ore_affine_curve_automorphism.tex) を与える。 [自己同値群](../../sections/ore_translations.tex) と [一般点での核](../../sections/ore_translations_kernel.tex) を求め、[導来自己同値も楕円曲線上では平行移動](../../sections/ore_translations_derived.tex) と示した。 その像は [半アーベル多様体](../../sections/ore_semiabelian.tex) の複素点であり [大域正則関数環](../../sections/ore_semiabelian_characters.tex) と [虚数乗法での分裂条件](../../sections/ore_semiabelian_split.tex) を得る。

[二つの倍率](../../sections/ore_wall_pair.tex) と [合成則](../../sections/ore_wall_pair_composition.tex) に対し、[壁の方程式](../../sections/ore_wall_pair_reduction.tex) で倍率の変化を測る。 [重みの有界性](../../sections/ore_wall_weights.tex) と [留数の総和](../../sections/ore_wall_weights_local.tex) が [一つの単項式での同時共役](../../sections/ore_wall_weights_jump.tex) を与える。 [単項式の埋込みへの関手](../../sections/ore_monomial.tex) により、[半直積への分裂全射](../../sections/ore_monomial_group.tex) と [圏からの作用への射影](../../sections/ore_monomial_action.tex) を得る。 線型部分を固定すると [同種の核の持上げ](../../sections/ore_monomial_fiber.tex) と [Cartier双対な核の二同種](../../sections/ore_monomial_fiber_dual.tex) から [二つの倍率を貼る平坦線束](../../sections/ore_monomial_fiber_bundle.tex) が決まる。 [積の式](../../sections/ore_monomial_product.tex) は [代数的](../../sections/ore_monomial_product_bundle.tex) で、[中間の圏からの作用による主束](../../sections/ore_monomial_product_kernel.tex) になる。

動く切断と自己同型。四点から楕円曲線と非零二捩れ点を復元。可換類上では[冪零場の商と相対接線](../../sections/ore_ruled.tex)。[平面七点と調和な対合](../../sections/plane_harmonic.tex)から[楕円曲線と四捩れ](../../sections/plane_harmonic_elliptic.tex)を復元。[Legendre族の節点と位数六の印](../../sections/harmonic_legendre_order.tex)。[有理楕円曲面と指定点を二等分する四つの生成元](../../sections/harmonic_surface_mw.tex)。[Ponceletの二次曲線対と六角形](../../sections/harmonic_poncelet_boundary.tex)。[全ての最小周期の三次曲面鉛筆型での交点数](../../sections/harmonic_polygons_count.tex)。[閉多角形のモジュラー曲線](../../sections/harmonic_modular.tex)。[全周期で相異なる三次曲面鉛筆型の圏](../../sections/harmonic_betti_count.tex)。[二つ目の射影と三点分岐](../../sections/harmonic_projection_branch.tex)。

純平方と例外の各三類は切断と場で区別。

### 三次曲面鉛筆型と古典曲面

平面切断に非零三捩れを付けると、[変曲接線と巡回三次曲面の二直線](../../sections/central_flex_order.tex) から補助的な平面の圏を構成できる。 [九線束から三項を構成](../../sections/central_triad_full.tex) すると、積は [三枚被覆上の二線束](../../sections/central_triad_curve.tex) で与えられる。 これが [位数九のSklyanin平面](../../sections/central_nine_heart.tex) を与え、[平面では位数三の部分群](../../sections/central_nine_classes.tex) が分類する。 [逆Serre関手の二シフトの三乗根](../../sections/central_ninth_roots.tex) を一つ付けると、[四生成の分裂中心拡大](../../sections/central_ninth_cones.tex) が戻る。

[del Pezzo曲面での構成](../../sections/central_del_pezzo_order.tex) と [導来圏からの復元](../../sections/central_del_pezzo_classes.tex) で、滑らかな反標準曲線に非零三捩れを付けた曲面を圏として分類する。 [楕円曲線上の六点から作る九頂点の代数](../../sections/central_quiver_arrows.tex) は三次曲面の三つ組に自己同型がなければ [一つの導来圏に52488類](../../sections/central_quiver_classes.tex) ある。 [切断を固定した三つの連結成分](../../sections/central_marking_group.tex) は被覆上の反標準類で区別できる。 [一本の一般の鉛筆](../../sections/central_line_lifts_group.tex) でも三成分はそれぞれ連結である。 [位数648の鉛筆](../../sections/central_cyclic_lifts_components.tex) では、回転に固定される三捩れのときだけ十一、七、七個に分かれる。

[種数十九の抽象曲線](../../sections/central_nineteen_classes.tex) から三捩れの部分群が戻り、[八十一枚の写像](../../sections/central_nineteen_map.tex) から偏極まで戻る。 [六次元と十八次元の偏極Prym](../../sections/central_prym_torelli_classes.tex) の双対では、次数十二と三十六でそれぞれの曲線を復元できる。 [一般型曲面による分類](../../sections/central_prym_surface_classes.tex) では平面偏極が楕円曲線の余法線束の平方根に当たる。 [二曲面を結ぶ射](../../sections/central_prym_nine_branch.tex) は次数九で、[中間曲面](../../sections/central_prym_nine_inverse.tex) からも圏と三捩れを復元できる。 [次数九と三の支配射](../../sections/central_prym_dominance_nine.tex) は終域の同型を除き一意である。

[十二次元のPrym](../../sections/central_prym_gluing_group.tex) の偏極の核を各点で固定する群が三重被覆の変換群である。[六次元因子との貼合せ](../../sections/central_prym_gluing_inverse.tex) には三捩れの全体を用いる。 [十二次元因子の周期を二次まで与える](../../sections/central_prym_jet_branch.tex) と、楕円二重被覆の全変形から分岐と三捩れが戻る。 [偏極同型類と同種類による復元](../../sections/central_prym_isogenies_generic.tex) の一般性は、接触条件を外した十二次元の族でのものである。 [接触の局所周期の復元](../../sections/central_prym_koszul_jets.tex) には、四次のKoszul関係の縮約と二階微分の対称性を使う。 [五方向の留数計算](../../sections/central_prym_ranks_example.tex) から、[二つの許容偏極を枝で見分ける](../../sections/central_prym_ranks_branches.tex) 対応を得る。 [接触の一般点での一対一性](../../sections/central_prym_generic_category.tex) には四つのうち一組の周期と底の微分の一致で足り、非常に一般には同種類を使える。 三捩れを選ばずに [四十八次元の一つの周期](../../sections/central_prym_ninefold_category.tex) にまとめられる。

[特異化での一般化Prym](../../sections/central_prym_singular_torelli.tex) は、正規化で六点以上の分岐が残れば安定化群から特異点の位置と重複を復元する。 [直線と二次式の変曲点を使う補助被覆](../../sections/central_prym_flex_category.tex) は、滑らかな底の上で零切断を含む全域の圏を区別する。 [非錐の特異三次曲面も含む分類](../../sections/central_crepant_cubic.tex) では、[収縮曲線の捻り](../../sections/central_crepant_twist.tex) が心を動かす。 [射影錐](../../sections/central_scroll_classes.tex) の側は [二つの楕円部分の貼合せ](../../sections/central_scroll_blocks.tex) になる。 [Serre関手から作る環](../../sections/central_derived_pencil.tex) を [一歩の変換の九乗で切る](../../sections/central_derived_pencil_residue.tex) と三重曲線が戻る。微分を付けた [三次曲面の導来圏での判定](../../sections/central_derived_pencil_classes.tex) は特異な一枚も許す。

[低次導分](../../sections/central_casimir.tex) と [点三次を切る式](../../sections/central_casimir_curve.tex) から、[全域で独立な二つの中心三次式](../../sections/central_casimir_lift.tex) を得る。 点三次が滑らかで移動が非捩れなら [中心](../../sections/central_fibres.tex) は重み1と3の多項式環、[各有限ファイバー](../../sections/central_fibres_surface.tex) は整域で [可除環の中心](../../sections/central_fibres_center.tex) は一変数有理関数体。 [両側イデアル](../../sections/central_valuation.tex) を使い [付値の一意性](../../sections/central_valuation_unique.tex) を示し、[楕円曲線と平行移動](../../sections/central_valuation_inverse.tex) を一般点から戻す。 [行列式](../../sections/central_simple.tex) により [一般ファイバーの単純性](../../sections/central_simple_generic.tex) と [剰余条件なしの一意性](../../sections/central_simple_places.tex) を得る。 [平面の可除環の付値](../../sections/central_residue.tex) で [一変数のOre拡大との違い](../../sections/central_residue_ore.tex) が分かり、[三重の極での剰余](../../sections/central_residue_pole.tex) を判定できる。 [有限値の核](../../sections/central_character.tex) では [一次項の制約](../../sections/central_character_rank.tex) から [錐の頂点](../../sections/central_character_cone.tex) だけが一次元表現に落ちる。 他は [二つの重み](../../sections/central_weights.tex) と [記号環](../../sections/central_weights_symbols.tex) で [剰余可除環](../../sections/central_weights_residue.tex) を記述できる。 [有限切断の付値](../../sections/central_line.tex) と [二段の付値](../../sections/central_line_flags.tex) で [無限遠と全ての有限切断の一般点](../../sections/central_line_intrinsic.tex) を復元する。錐では二点の組と圏が戻る。 さらに [有理区間の座標](../../sections/central_interval.tex) により [二点を区別](../../sections/central_interval_order.tex) でき、[全次数と一般切断の次数](../../sections/central_interval_degree.tex) も戻る。

三重曲線と切断と随伴形式、二次曲面の鉛筆、射影直線の因子。滑らかな切断では[二重被覆と二十七直線](../../sections/cubic_contacts.tex)と[楕円曲線の六乗のW(E6)商の曲線](../../sections/cubic_six_curves.tex)。[シータ因子の基点の三次元多様体による分類](../../sections/cubic_theta_category.tex)。[通常二重点6480または7290](../../sections/cubic_theta_nodes.tex)。[十二点の複比による分類](../../sections/crossratio_categories.tex)。[一圏に反転の二十四類と七点の百九十二類が対応](../../sections/reflection_square_pencil_three.tex)。[三つの分岐面と独立なW(D4)](../../sections/reflection_pencil_vertices_independence.tex)。[八点の置換群とFermat例外](../../sections/reflection_pencil_stationary_fermat.tex)。[八臨界値の超曲面からの復元](../../sections/cubic_critical_values_inverse.tex) と [正規化による全鉛筆の分類](../../sections/cubic_critical_values_degree.tex)。[八留数と超楕円曲線](../../sections/cubic_critical_residue_hyperelliptic.tex)。[三次微分で無限遠の印も復元](../../sections/cubic_critical_infinity_curve.tex)。[停留点の網から二元八次式と一点で分類](../../sections/cubic_polar_net_inverse.tex)。[Lüroth四次の偶シータ標数と五次被覆の一意性](../../sections/cubic_luroth_theta.tex)。[次数54と一般の四次で標数を忘れる復元](../../sections/cubic_luroth_degree_unique.tex)。[種数一の曲線族をK3に延ばし接束で微分を復元](../../sections/cubic_luroth_k3_bundle.tex)。[二線束からの逆構成](../../sections/cubic_luroth_polar_k3_inverse.tex)。[周期でPicard数二を示し線束を外す](../../sections/cubic_luroth_period_recovery.tex)。[Jacobianと三捩れBrauer類による分類](../../sections/cubic_luroth_jacobian_polar.tex)。[一般には順序のない二十四点から復元](../../sections/cubic_luroth_values_recovery.tex)。[超楕円曲線の商で微分を記述](../../sections/cubic_luroth_octics_marks.tex)。[種数十一から三への不分岐五次被覆](../../sections/cubic_luroth_residual.tex)。[非常に一般なら正種数への唯一の真の商](../../sections/cubic_luroth_prym_quotients.tex)。[開条件で次数五の射を直接復元](../../sections/cubic_luroth_resolvent_quotient.tex)。[Prymの周期像で階数三の八点から分岐値を復元](../../sections/cubic_luroth_trace_form_branch.tex)。[偏極付きPrymから一般の五次被覆を復元し、非常に一般なら同種性で判定](../../sections/cubic_luroth_prym_torelli_hodge.tex)。[正二十面体の射影モノドロミーを持つ階数二安定束](../../sections/cubic_luroth_icosahedral_inverse.tex)。

[種数七で圏は一般に一つ、最大二つ](../../sections/cubic_four_category.tex)。[像を正規化](../../sections/cubic_contact_moduli.tex)し、[滑らかな範囲の三群を決定](../../sections/cubic_contact_tetrahedron.tex)。

[特異な接触曲線から楕円商を復元](../../sections/cubic_four_singular.tex) し、[四つの平方根を比較](../../sections/cubic_four_singular_cover.tex) すると、[非零微分での二圏の合流](../../sections/cubic_four_singular_class.tex) が決まる。

[零微分での交換](../../sections/cubic_four_exchange.tex) は [九本の母線と三十六点](../../sections/cubic_four_exchange_involution.tex) および [四回転の十八点](../../sections/cubic_four_exchange_complete.tex) を加える。

[変曲点での符号](../../sections/cubic_four_split.tex) と [共線三点](../../sections/cubic_four_split_triples.tex) により、[被約可約な接触曲線はHesseの四三角形の十二鉛筆](../../sections/cubic_four_split_pencils.tex) で得られる。

[二つの平面の交換](../../sections/cubic_four_splitmark.tex) が [二次自己同種写像](../../sections/cubic_four_splitmark_fricke.tex) を検出し、[二圏が残る可約曲線は一つ](../../sections/cubic_four_splitmark_class.tex) である。

[正規化がエタールとなる場合](../../sections/cubic_four_etale.tex) は [四変曲点での符号](../../sections/cubic_four_etale_sign.tex) によって [Veronese曲面と二十七点](../../sections/cubic_four_etale_extra.tex) に分かれる。

[孤立点の偏極](../../sections/cubic_four_etalezero.tex) と [二つのFricke固定点](../../sections/cubic_four_etalezero_divisor.tex) を検出し、[エタール正規化で圏は一つ](../../sections/cubic_four_etalezero_class.tex) と分かる。

[正規化の重み付きの点](../../sections/cubic_normal.tex) と [微分](../../sections/cubic_normal_unique.tex) からの復元は [可換な二対合の問題](../../sections/cubic_normal_commute.tex) に帰着する。

[二組の四点](../../sections/cubic_normal_four.tex) と [跡の線束](../../sections/cubic_normal_four_trace.tex) により [反転と偏極の関係](../../sections/cubic_normal_four_square.tex) は重みで決まる。

[Weierstrass形](../../sections/cubic_normal_swap.tex) で [偏極を交換する場合](../../sections/cubic_normal_swap_line.tex) は [重みの上限](../../sections/cubic_normal_swap_bound.tex) に反する。

[重み三の点](../../sections/cubic_normal_inverse.tex) と [分岐二点の積の二倍化](../../sections/cubic_normal_inverse_double.tex) で [整な接触曲線を点付き正規化から復元](../../sections/cubic_normal_inverse_curve.tex) する。

[二成分の貼り合わせ](../../sections/cubic_normal_split.tex) と [重みと変曲点](../../sections/cubic_normal_split_weights.tex) で [全被約曲線と二重構造](../../sections/cubic_normal_split_all.tex) を扱う。

[接触方向の有理成分を縮約](../../sections/cubic_direction.tex) し [長さ二で付け直す](../../sections/cubic_direction_attach.tex) と [可約でも方向の曲線が圏を区別](../../sections/cubic_direction_category.tex) する。

[長さ三の九点](../../sections/cubic_direction_map.tex) から [無標識の写像](../../sections/cubic_direction_map_inverse.tex) を使え、[交点の三角形](../../sections/cubic_direction_map_graph.tex) でも偏極を読める。

[局所系の分岐](../../sections/cubic_direction_norm.tex) と [Euler標数](../../sections/cubic_direction_norm_euler.tex) により [正規化のJacobi多様体でのノルム公式](../../sections/cubic_direction_norm_trace.tex) を得る。

[正規化での交点対応](../../sections/cubic_incidence.tex) から [楕円部分の偏極](../../sections/cubic_incidence_dual.tex) と [有理成分の個数](../../sections/cubic_incidence_vertical.tex) を読む。

[九点のアフィン平面](../../sections/cubic_incidence_affine.tex) と [平行移動の剛性](../../sections/cubic_incidence_affine_constants.tex) で [正規化が分岐または分裂すれば圏が一意](../../sections/cubic_incidence_affine_category.tex) と分かる。

[連結エタールでの核](../../sections/cubic_incidence_lift.tex) は [四十五の三角形](../../sections/cubic_incidence_lift_period.tex) と [六点の商への持上げ](../../sections/cubic_incidence_lift_marks.tex) で調べる。

[二次同種写像とシータ環](../../sections/cubic_incidence_theta.tex) が与える [三次元の線型同型](../../sections/cubic_incidence_theta_linear.tex) により [反標準次数二から四への対応](../../sections/cubic_incidence_theta_curve.tex) を得る。

[補助鉛筆を反転で割る](../../sections/cubic_incidence_common.tex) と [三つの核で交点対応が一致](../../sections/cubic_incidence_common_graph.tex) し [持上げの像はVeronese曲面](../../sections/cubic_incidence_common_plane.tex) となる。

[双対同種写像](../../sections/cubic_incidence_kernel.tex) と [十二次因子の対分け](../../sections/cubic_incidence_kernel_glue.tex) により [同じ正規化の交点対応に高々三圏](../../sections/cubic_incidence_kernel_class.tex) を得る。

[交点対応の自己同型群](../../sections/cubic_incidence_symmetry.tex) が [零微分での合流](../../sections/cubic_incidence_symmetry_zero.tex) と [特別な因子](../../sections/cubic_incidence_symmetry_divisor.tex) を決める。

[楕円三点とHodge線束](../../sections/cubic_incidence_moduli.tex) に付き [三圏のモノドロミーは対称群](../../sections/cubic_incidence_moduli_group.tex) であり [二つの合流層](../../sections/cubic_incidence_moduli_square.tex) にも及ぶ。

[有理既約性](../../sections/cubic_incidence_forget.tex) を使い [一つの微分で交点対応](../../sections/cubic_incidence_forget_form.tex) を、[連結な正規化の写像](../../sections/cubic_incidence_forget_curve.tex) から復元する。

[鏡映の根系](../../sections/cubic_incidence_root.tex) と [三平面の置換](../../sections/cubic_incidence_root_rank.tex) を使えば [鏡映が一つあれば全Weyl群](../../sections/cubic_incidence_root_full.tex) となる。

[二つの分岐の和](../../sections/cubic_incidence_transitive.tex) と [六つの分割の検算](../../sections/cubic_incidence_transitive_count.tex) で [連結な正規化の三群](../../sections/cubic_incidence_transitive_group.tex) を示す。

[対称な十点](../../sections/cubic_incidence_orbit.tex) から [連結な写像の圏の個数](../../sections/cubic_incidence_orbit_inverse.tex) が決まり、[等差条件と一対の印](../../sections/cubic_incidence_orbit_pair.tex) で種数一を扱う。

[回転の降下](../../sections/cubic_incidence_cyclic.tex) と [三節点](../../sections/cubic_incidence_cyclic_polynomial.tex) を [種数四と七の巡回六重被覆](../../sections/cubic_incidence_cyclic_cover.tex) で結ぶ。

[三つの核の巡回](../../sections/cubic_incidence_nine.tex) と [九枚のアフィン群](../../sections/cubic_incidence_nine_group.tex) から [三つの中間曲線](../../sections/cubic_incidence_nine_flex.tex) を得る。

[四臨界値の百六十二枚](../../sections/cubic_four_values.tex) と [その九枚の商](../../sections/cubic_four_values_quotient.tex) を [巡回鉛筆](../../sections/cubic_four_values_smooth.tex) に結び付ける。

[無限遠の共役類](../../sections/cubic_four_hurwitz.tex) と [九つの組の組紐作用](../../sections/cubic_four_hurwitz_braid.tex) から [変曲点の写像での復元](../../sections/cubic_four_hurwitz_inverse.tex) を得る。

[二点間の道](../../sections/cubic_four_division.tex) で [三等分の九解](../../sections/cubic_four_division_natural.tex) と [一点付き楕円曲線](../../sections/cubic_four_division_point.tex) を結ぶ。

[平方と立方の和](../../sections/cubic_four_square.tex) で [有限点](../../sections/cubic_four_square_inverse.tex) と [二捩れ](../../sections/cubic_four_square_infinity.tex) をともに逆算する。

[射影同型](../../sections/cubic_four_form.tex) を経て [一点と二次微分で圏を分類](../../sections/cubic_four_form_class.tex) し、[二符号が合流する点](../../sections/cubic_four_form_count.tex) を求める。

[三捩れの四方向](../../sections/cubic_four_tate.tex) から [六点を除いた楕円曲線](../../sections/cubic_four_tate_curve.tex) と [特別な二つの商](../../sections/cubic_four_tate_special.tex) を得る。

[退化時の同型](../../sections/cubic_four_collision.tex)、[判別因子](../../sections/cubic_four_collision_factors.tex)、[臨界値の重複](../../sections/cubic_four_collision_types.tex) を調べる。

[節点の両枝](../../sections/cubic_four_node.tex) と無限遠の [複比](../../sections/cubic_four_node_cross.tex) に [二重極の係数](../../sections/cubic_four_node_category.tex) を加える。

[滑らかな三等分点](../../sections/cubic_four_jacobian.tex) と [一般化Jacobian](../../sections/cubic_four_jacobian_inverse.tex) での復元のほかに [四つの型](../../sections/cubic_four_jacobian_exception.tex) がある。

[合流を回る組紐](../../sections/cubic_four_sign.tex) は [九つの符号を独立に交換](../../sections/cubic_four_sign_group.tex) する。[全巡回形の判別](../../sections/cubic_four_sign_summary.tex) で逆構成を選べる。

### 平面七点と二重平面

[二重平面と階数一の層](../../sections/plane_spectral.tex)。[一点付き Cayley 八点と正次元の基点](../../sections/plane_cayley.tex) による全域分類。[正次元での再指定](../../sections/plane_cayley_poles.tex) と [三次曲面鉛筆型との交叉](../../sections/plane_cayley_central.tex)。滑らかな判別四次では [偶シータ標数と八点](../../sections/plane_cayley_theta_vertex.tex) で復元し、[Lüroth四次と五次被覆上の八つの同型](../../sections/cubic_luroth_categories_fibres.tex) で [有理な五次元の因子](../../sections/cubic_luroth_categories_rational.tex) を得る。[K3曲面の特異ファイバー](../../sections/cubic_luroth_k3_fibres.tex) を八つの三次因子から読む。[二重平面の縮約と三倍条件](../../sections/cubic_luroth_polar_k3_double.tex) も判定。[非常に一般なら二鉛筆が対合で交換される](../../sections/cubic_luroth_period_picard.tex)。[指数三の鉛筆の捻った導来同値](../../sections/cubic_luroth_jacobian_kernel.tex)。[二十四点の中の八つの三点集合を検出](../../sections/cubic_luroth_values_rank.tex)。[四つの種数三のJacobianの独立性](../../sections/cubic_luroth_octics_isogeny.tex)。[八次元のPrymと五捩れ](../../sections/cubic_luroth_residual_prym.tex)。[全シンプレクティック群と自己準同型環](../../sections/cubic_luroth_prym_monodromy.tex)。[Prymと一つの印から圏を復元](../../sections/cubic_luroth_prym_torelli_inverse.tex)。[正二十面体の束の最大部分直線束から別の七点へ](../../sections/cubic_luroth_icosahedral_categories.tex)。[被約な判別四次全域を横断二次曲線付きで種数三の安定束に移す](../../sections/plane_cayley_spin_mark.tex)。[五次の共変式で二次曲線を選び、一切断付きの線織面に対応させる](../../sections/plane_cayley_conic_intrinsic.tex)。[平面六次の共役点から二次曲線を、導手から七点を復元](../../sections/plane_cayley_sextic_conductor.tex)。[線織面の拡大類を射影中心とし、割線から部分直線束を得る](../../sections/plane_cayley_projection_centre.tex)。[五尖点と二節点を持つ六次は一般に二十一通り](../../sections/plane_cayley_cusps_choices.tex)。[種数二の余接束と次数二十一対六で対応](../../sections/plane_cayley_genus_two_incidence.tex)。[二次変換で印を替え、二十一組中のどの四組からも復元](../../sections/plane_cayley_six_recovery.tex)。[滑らかな四次全域で二次曲面の六点と種数二の余接束を往復](../../sections/plane_cayley_quadric_open.tex)。[Segre 三次の割線の第三交点に分岐六点を得る](../../sections/plane_cayley_segre_line.tex)。[極形式の対数微分で方向から正則二次微分を復元](../../sections/plane_cayley_polar_differential.tex)。[三交点の三つの標準二形式の和は零](../../sections/plane_cayley_triple_forms.tex)。[種数二の Kummer 四次と十六平面を除いて得る対応](../../sections/plane_cayley_sixteen_cover.tex)。[Gale 変換とねじれ三次から Kummer 四次の対称行列表示を得る](../../sections/plane_cayley_twisted_formula.tex)。[圏は平面四次の二捩れの対がすべて非自明な七元、余接ベクトルは二元](../../sections/plane_cayley_symplectic_pair.tex)。[三交点は三つの Prym 多様体のシータ因子を与える](../../sections/plane_cayley_prym_jacobian.tex)。[平面四次を双対 Kummer 曲面の切断として復元する](../../sections/plane_cayley_dual_section.tex)。[Abel–Prym の原点を二元の一方の引戻しで同定](../../sections/plane_cayley_abel_mark.tex)。[一般の七つの Prym の任意の四つから圏を復元し、三つでは二候補](../../sections/plane_cayley_prym_triples_four.tex)。[非常に一般なら四つの積の同種類だけで十分](../../sections/plane_cayley_prym_isogeny_product.tex)。さらに[Walsh の線型系](../../sections/plane_cayley_theta_walsh.tex) と対応させる。[階数二の例外束](../../sections/plane_cayley_bundle.tex) と [射影直線束の最小切断](../../sections/plane_cayley_bundle_sections.tex) による復元。[二十八節点と一つの指定平面を持つ Fano 三次元多様体](../../sections/plane_cayley_fano_category.tex) と全単射。[三次対合のグラフ](../../sections/plane_cayley_graph_cover.tex) と [八特異点を持つ商](../../sections/plane_cayley_graph_quotient.tex) を復元。商の吹上げから射影直線束に [フロップ](../../sections/plane_cayley_graph_flop.tex) で移る。[抽象的な商による復元](../../sections/plane_cayley_degenerate_unique.tex) は有限な八点の全退化に延びる。[標準平面の平方と三次式の停留点](../../sections/plane_cayley_critical.tex) で反転側への八重対応を得る。[置換群は全対称群](../../sections/plane_cayley_monodromy_eight.tex)。[反転の反対階数六との入射](../../sections/plane_cayley_reye_incidence.tex) により [Enriques 曲面から二重平面への次数六の写像](../../sections/plane_cayley_reye_divisor.tex) が生じる。平面の七点、直線上の因子、二次曲線と一点。[三点の衝突を許す有理曲線](../../sections/crossratio_seven.tex) から被約七点を復元。[有標射影直線の空間の中の曲面](../../sections/crossratio_intrinsic.tex) なら補助直線を外せる。[変形の次元](../../sections/crossratio_strata.tex) は六から共線三点組の数を引く。[同じ楕円曲線の軌跡を持つ曲面](../../sections/crossratio_albanese.tex) を集めると一意な反標準三次元多様体になる。[八点で忘れる印の交換](../../sections/pointed_exchange.tex) は共線三点組で補正した五次変換。[分岐四次と七双接線](../../sections/plane_geiser.tex)を[全節点四次](../../sections/plane_nodal_geiser.tex)に拡張。[重なりを含む全七点と平面対合](../../sections/plane_chord.tex)の往復。分岐が非被約なら[二次写像など四種の力学系](../../sections/plane_dynamics.tex)。

[全九型の七本組の個数](../../sections/plane_nodal_count.tex)と[被約な分岐の全表と合流数](../../sections/plane_ade_count.tex)をW(E7)で計算。一節点の分岐では[種数二曲線と六つの特異ファイバー](../../sections/plane_node_ruling.tex)から[三十二本の切断の交点](../../sections/plane_node_ruling_sections.tex)を決定。[三成分を選ぶ八十組](../../sections/plane_node_markings.tex)と[六成分に印を付ける九十六組](../../sections/plane_node_markings_double.tex)を往復。[対合付き射影直線の六点](../../sections/plane_node_involution_inverse.tex)で両型を全域分類。[二つの有理な族の共通のGalois閉包](../../sections/plane_node_moduli_group.tex)と[五つの対応](../../sections/plane_node_moduli_incidence.tex)を得る。[Prymのシータ曲線の安定極限](../../sections/plane_node_prym.tex)は[アフィン四点](../../sections/plane_node_prym_recovery.tex)または[対合で移る六点](../../sections/plane_node_prym_choices.tex)を与える。[共線三点では階数一の三群から一般に復元し、二候補の例も得る](../../sections/plane_node_affine_generic.tex)。[像の正規化](../../sections/plane_node_image_normal.tex)と[二つの枝の横断](../../sections/plane_node_image_local.tex)を決定。[非常に一般なら三群の積の同種類で十分](../../sections/plane_node_isogeny_product.tex)。[長さ二の点と五点の二次曲線](../../sections/plane_node_conic.tex)から[三次曲面の直線上の対合](../../sections/plane_node_conic_identity.tex)を復元。[固定点が五つの次数四の力学系](../../sections/plane_node_dynamics_category.tex)と[二重被覆の交換](../../sections/plane_node_dynamics_switch.tex)を得る。[三次曲面と二直線と一点](../../sections/plane_node_cubic_category.tex)で分類し、[零乗数をEckardt点で検出](../../sections/plane_node_cubic_eckardt.tex)。[五本の横断線の乗数を二次曲面と逆数に還元](../../sections/plane_node_weights_quadric.tex)。[一般の乗数で二直線付き三次曲面は順序付き十二組、交換を除き六組](../../sections/plane_node_degree_six.tex)。[周期二の乗数の二乗和で六組を分離](../../sections/plane_node_spectrum_inverse.tex)。[全反復の和](../../sections/plane_node_trace_iterate.tex)と[分岐四点の複比の積](../../sections/plane_node_trace_branch.tex)。[一本の直線の楕円曲線の同種類を加えると非常に一般には順序まで一意](../../sections/plane_node_elliptic_inverse.tex)。[二直線の順序を記録する平方根と横断線の偶奇](../../sections/plane_node_sign_order.tex)。[乗数の上の幾何的モノドロミーは六次対称群と位数二の群の直積](../../sections/plane_node_monodromy_order.tex)。[長さ二の型で階数一と滑らかな極限Prymを一つずつ与えると一般に七百二十圏](../../sections/plane_node_mixed_cover.tex)。[別の階数一のアーベル商を加えれば一意](../../sections/plane_node_pencil_inverse.tex)。[一分岐点の移動を保つ種数二の同種対応の剛性](../../sections/plane_node_vertical_rigidity.tex)。[長さ二では五次元の積](../../sections/plane_node_product_torelli.tex)、[一節点の両型では全七因子の積の同種類から非常に一般の圏を復元](../../sections/plane_node_product_all.tex)。[長さ二で拡大類を忘れると七百二十圏](../../sections/plane_node_abelian_matching.tex)、[アーベル商の積の同種類だけなら三次元の族で稠密](../../sections/plane_node_abelian_density.tex)。[非被約分岐の全交叉](../../sections/plane_dynamics_pencils.tex)も判定。

相異なる七点の[九型を極限 Prym のトーラス階数で区別](../../sections/plane_node_many.tex) する。[二つの視点からの有限復元](../../sections/plane_node_many_two.tex) と[五節点の一対一、六節点の一類](../../sections/plane_node_many_grid.tex) を得る。 [四節点の二次曲線対](../../sections/plane_node_pair.tex) では[二つの楕円曲線の二捩れを貼り](../../sections/plane_node_pair_gluing.tex)、[極限 Prym の一類と二類を区別](../../sections/plane_node_pair_fibres.tex) する。

[二節点の二つの滑らかな Prym は一般に四つの圏](../../sections/plane_node_binodal_four.tex) を与え、[二面体群が作用する](../../sections/plane_node_binodal_group.tex)。 [アーベル商の追加で二候補、拡大一つで復元](../../sections/plane_node_rectangle_two.tex) できる。二候補は[同じ分岐四次を保つ二次変換](../../sections/plane_node_rectangle_odd.tex) で移り合う。 [八点の上の種数九曲線](../../sections/plane_node_eight_curve.tex) により、[九つの楕円曲線に分かれる Jacobi 多様体](../../sections/plane_node_eight_split.tex) を得る。 [一般の一点付き曲線だけから圏が戻り](../../sections/plane_node_nine_inverse.tex)、[自由対合の Prym が四つの楕円商をつなぐ](../../sections/plane_node_nine_free.tex)。 四つの楕円商の[積の同種類の逆像は非常に一般なら三本の有理曲線](../../sections/plane_node_cycle_three.tex) となる。 拡大類を残すと[階数一の任意の三群の積の同種類で非常に一般の圏を復元](../../sections/plane_node_three_product.tex) できる。 一般の二群の同型類だけでは[144と288、計432の圏](../../sections/plane_node_two_degree.tex) があり、積の同種類なら可算無限となる。

[種数九の被覆の四次元Prym](../../sections/plane_node_glue_inverse.tex) は八辺の閉路と偏極次数二の楕円曲線から一般に印以外のデータを決める。 四楕円曲線が相異なり群自己同型が符号だけなら[十点を除いた直線が一本または二本](../../sections/plane_node_opposite_double.tex) 残る。 一般および二重値因子の一般点で[一つの五次元半アーベル多様体と商の偏極](../../sections/plane_node_mark_extension.tex) が全ての許容な印を含めて圏を決める。 このPrymは[Jacobi軌跡の外](../../sections/plane_node_schottky_curve.tex) にあり、[四つのレベル二楕円曲線のモジュライで像の二枝が横断](../../sections/plane_node_schottky_moduli.tex) する。 八点を独立にした同じ分岐型の被覆の[種数一の逆像](../../sections/plane_node_level_curve.tex) の中で[圏から来る点](../../sections/plane_node_level_point.tex) を取り出せる。

[三節点で三角形をなす場合](../../sections/plane_node_triangle.tex) は種数二曲線の三対の各々で一点を選ぶ。[七つの極限Prym](../../sections/plane_node_triangle_degree.tex) が忘れるのは一般に三対の全反転である。 [三つの楕円商はRichelot曲線のPrymの二次同種商](../../sections/plane_node_richelot_elliptic.tex) となる。 [楕円商だけなら一般に432の圏](../../sections/plane_node_gram_degree.tex) が残る。 [節点曲線の積と向き](../../sections/plane_node_hexagon.tex) からも圏が戻り、[次数六のdel Pezzo曲面](../../sections/plane_node_hexagon_surface.tex) にコンパクト化できる。 [二つの拡大の積の同種類で六個、三つなら二個](../../sections/plane_node_common_product.tex) が非常に一般に残る。

三節点で三本が一点に集まる型は[種数一曲線の自由対合と三点](../../sections/plane_node_concurrent_cover.tex) に対応し、[ノルムの二次曲線網](../../sections/plane_node_concurrent_image.tex) が現れる。 [放射状特異点と一点付き網の対応](../../sections/plane_node_net.tex) は七点の合流にも及び、残りの六点は長さ三の二重被覆になる。 [滑らかな判別三次からの逆構成](../../sections/plane_node_norm.tex) と[双対六次上の九つの接点](../../sections/plane_node_norm_sextic.tex) を得た。 [射影枠の係数の比は葉層の指数差](../../sections/plane_node_lengths_ratios.tex) であり、[二重直線と追加の節点](../../sections/plane_node_lengths_square.tex) が符号付き零和に対応する。 [四辺形の配置曲線](../../sections/plane_node_linkage.tex) で[対角線の平方から二重被覆が戻る](../../sections/plane_node_linkage_diagonal.tex)。 [F4の十二短根直線](../../sections/plane_node_f4_twelve.tex) が分岐四次の上の一般の十二類である。 [合流した四十八選択は共線三接点と一つの指定](../../sections/plane_node_sixty_line.tex) で決まり、[六十選択の共通モノドロミー](../../sections/plane_node_sixty_group.tex) は射影F4になる。 [節点三次と割線の三十一選択](../../sections/plane_node_nodal_all.tex) は合流点も含め、交点の指定、結線と非共線三接点で決まる。 [一つの短根超平面](../../sections/plane_node_wall_seven.tex) で七選択が戻り、[三十一選択のモノドロミーは対称群S4](../../sections/plane_node_wall_monodromy.tex) である。

二次曲線対の合流では[鉛筆の三特異元の順序](../../sections/plane_node_frame_order.tex) が残る。 [五節点の二つの合流型は各々レベル二構造](../../sections/plane_node_last_order.tex) となり、[六節点では二つの圏](../../sections/plane_node_last_six.tex) で尽くす。

既約な節点四次では[重み付き接触直線と三本ずつの二次式の条件](../../sections/plane_node_contact_inverse.tex) で合流を含め全ての圏が決まる。 [三節点の五十八選択](../../sections/plane_node_cube_all.tex) は正規化の双対三対の立方体で五軌道に分かれる。

二節点では[種数一の曲線上の二対](../../sections/plane_node_halves.tex) と[線束の和](../../sections/plane_node_halves_sum.tex) が接触直線を決める。 [百四選択](../../sections/plane_node_klein_all.tex) は[四次元立方体の対称群](../../sections/plane_node_klein_group.tex) の四軌道に分かれる。

一節点では[種数二の六分岐点と二捩れ](../../sections/plane_node_theta_all.tex) が八十と九十六の二軌道を与える。 相異なる七点は[型 (1,4) の偏極アーベル曲面と一点](../../sections/plane_node_kummer_inverse.tex) で分類され、[三重点を持つ四曲線](../../sections/plane_node_kummer_divisor.tex) を除く。 [三つの二次曲線の二重平面](../../sections/plane_node_sextic_model.tex) は十二節点と[四本の共通接線](../../sections/plane_node_sextic_lines.tex) を持つ。 [接線上の一本の持上げと一点](../../sections/plane_node_origin_inverse.tex) を添えると圏に戻り、[印を忘れると一般に八類](../../sections/plane_node_origin_degree.tex) が重なる。

[七次の型 (1,2) の双対Prymの鉛筆](../../sections/plane_node_five_pencil.tex) を十二特異要素で二重被覆すると、型 (1,4) の曲面上の種数五の超楕円曲線が得られ、[その二点の和](../../sections/plane_node_five_sum.tex) で圏に戻る。 [衝突時の変動](../../sections/plane_node_variation.tex) は異なり、非常に一般には[非同種](../../sections/plane_node_variation_hom.tex) で、[Kummer曲面間の支配写像も存在しない](../../sections/plane_node_variation_k3.tex)。 [十二特異要素だけで両曲面が決まり](../../sections/plane_node_free_surface.tex)、[二点付き種数五曲線を固定した圏](../../sections/plane_node_free_points.tex) は一、二、三、五類である。 [一節点から二節点への特殊化](../../sections/plane_node_transition_table.tex) では百七十六選択のうち百五十二が有限な表示を保つ。

[二組が重なる全範囲](../../sections/plane_node_overlap.tex) でも[四節点までの平面四次](../../sections/plane_node_overlap_quartic.tex) が生じ、[各分割に四選択](../../sections/plane_node_overlap_count.tex) がある。 [七次の鉛筆の二重被覆上の二点](../../sections/plane_node_sheets_inverse.tex) から節点を指定した圏を復元し、[節点の再指定](../../sections/plane_node_sheets_forget.tex) で圏そのものに戻る。 [重複付き十二点を共有する二曲面](../../sections/plane_node_weighted.tex) の例外では、[二つの正規化が巡回四次同種](../../sections/plane_node_weighted_cyclic.tex) で結ばれる。 [偏極曲面の共通因子](../../sections/plane_node_factors_common.tex) は正方格子の楕円曲線で、[準同型全体](../../sections/plane_node_factors_hom.tex) は高々可算個を除きこの因子を経る。 [二点付き曲線の上の節点付き圏](../../sections/plane_node_discriminant.tex) は重なりの数ごとに最大五、二、一、一類であり、[各層の非常に一般の曲線から元の曲面への射は定数](../../sections/plane_node_discriminant_hom.tex) になる。

[一尖点の四次曲線](../../sections/plane_node_cusp.tex) では [二乗が負二の切断と六点](../../sections/plane_node_cusp_basis.tex) が [二つの交点型](../../sections/plane_node_cusp_vectors.tex) を与える。 [奇シータ標数に非零二捩れを加えたときの偶奇](../../sections/plane_node_cuspmark.tex) が [圏を復元する印](../../sections/plane_node_cuspmark_class.tex) の長さを分け、[二つの有理な四次元空間](../../sections/plane_node_cuspmark_spaces.tex) が得られる。 [偶標数の二十切断](../../sections/plane_node_cusplines.tex) を用いると [重み付き直線の表示](../../sections/plane_node_cusplines_seven.tex) から [圏を復元](../../sections/plane_node_cusplines_class.tex) できる。 [二枝の合流](../../sections/plane_node_cusplimit.tex) では [九十と六十の候補](../../sections/plane_node_cusplimit_choices.tex) を [局所次数で実現](../../sections/plane_node_cusplimit_flat.tex) する。

一尖点で [種数三の被覆と楕円Prym](../../sections/plane_node_cuspchord.tex) を取り、[二次曲線上の八点と二直線](../../sections/plane_node_cuspchord_class.tex) で分類する。[Prymを固定した二つの三次元空間](../../sections/plane_node_cuspchord_prym.tex) は有理である。 [二つの尖点と加法群の拡大](../../sections/plane_node_cuspgroup.tex)、[Gauss写像の分岐](../../sections/plane_node_cuspgroup_gauss.tex) を使うと [一般Jacobi多様体と一平面](../../sections/plane_node_cuspgroup_inverse.tex) が圏を決める。 平面を忘れると [対合が二種類残る場合](../../sections/plane_node_cuspfibre.tex) があり、[圏は六または三](../../sections/plane_node_cuspfibre_degree.tex) で [対称性の四層](../../sections/plane_node_cuspfibre_strata.tex) に分かれる。 [Prymの二次同種写像](../../sections/plane_node_cuspfricke.tex) は [Fricke対合](../../sections/plane_node_cuspfricke_modular.tex) を与え、[二捩れ点付き楕円四次型の周期一](../../sections/plane_node_cuspfricke_negative.tex) の部分族と対応する。

二次元の層では [二つのPrymともう一つの楕円商](../../sections/plane_node_cusptriple.tex) から [八次同種写像](../../sections/plane_node_cusptriple_kernel.tex) を得て、[第三の曲線でだけ加法拡大が分裂](../../sections/plane_node_cusptriple_split.tex) する。 [各二捩れの座標](../../sections/plane_node_cuspcayley.tex) が [Cayley三次曲面](../../sections/plane_node_cuspcayley_class.tex) 上の一点を与え、[三者が非同種なら主偏極も復元](../../sections/plane_node_cuspcayley_bare.tex) できる。

[二色の五点で三点を順序付ける](../../sections/plane_node_cuspfive.tex) と二捩れ点付き楕円四次型の族になり、[三座標](../../sections/plane_node_cuspfive_surface.tex) の一致が [三成分の交叉](../../sections/plane_node_cuspfive_log.tex) を検出する。 [四節点三次](../../sections/plane_node_cuspsquare.tex) からの [射影は三点の二乗](../../sections/plane_node_cuspsquare_map.tex) になり、[一般の二次曲線対に負の二十四圏、尖点の七十二圏](../../sections/plane_node_cuspsquare_degree.tex) が対応する。

[Humbert曲線の二文字を替えた商](../../sections/plane_node_cusphumbert.tex) と [八点の分割](../../sections/plane_node_cusphumbert_inverse.tex) によって [被覆のPrymの楕円二因子と四節点の極限Prym](../../sections/plane_node_cusphumbert_prym.tex) が結び付く。 非常に一般の二乗の四逆像で [非同種な六曲線](../../sections/plane_node_cusptetra.tex) が [Jacobi多様体間の準同型](../../sections/plane_node_cusptetra_hom.tex) と [拡大への持上げ](../../sections/plane_node_cusptetra_group.tex) を決める。

[自由な四元群](../../sections/plane_node_cuspforget.tex) により [無標識の種数三の全逆像](../../sections/plane_node_cuspforget_log.tex) は一つか二つで、[第二の分割はFricke対合](../../sections/plane_node_cuspforget_exchange.tex) で得られる。 [種数二の交換](../../sections/plane_node_cusptorelli.tex) と比べると [種数二、三、五の曲線を全て共有するのは一組だけ](../../sections/plane_node_cusptorelli_pair.tex) で、[楕円曲線で区別](../../sections/plane_node_cusptorelli_resolve.tex) できる。

[二乗の四逆像は不変な偶シータ標数](../../sections/plane_node_cuspspin.tex) に対応する。七次で現れる [自己双対な偏極の二次元成分の正規化](../../sections/plane_node_cuspspin_normal.tex) の点は [相異なる七点を持つ対数型の圏](../../sections/plane_node_cuspspin_class.tex) と二色の一致を含めて対応する。 [正規化の二候補](../../sections/plane_node_cuspspinpair.tex) は [第三成分との交叉](../../sections/plane_node_cuspspinpair_exchange.tex) に現れる。[偏極と種数二または三の一曲線](../../sections/plane_node_cuspspinpair_class.tex) で横断する二次曲線対が戻る。

[平面の葉層の有理方向](../../sections/plane_field_order.tex) と微分作用素の商可除環を比較する。[次数と中心](../../sections/plane_field_order_formal.tex) および [正の次数の元の中心化代数](../../sections/plane_field_order_root.tex) を使う。 [係数体の次数が非自明](../../sections/plane_field_residue.tex) な場合と [自明](../../sections/plane_field_residue_direction.tex) な場合から、[全非可換類で一般点の同型と葉層の双有理共役が同値](../../sections/plane_field_residue_classification.tex) と分かる。

[葉層の標準束](../../sections/plane_field_canonical.tex) で [可除環から七点と圏を復元](../../sections/plane_field_canonical_inverse.tex) できる。[条件](../../sections/plane_field_canonical_general.tex) は一方の七点の単純性と正有理固有値比の除外である。

[放射状の点と不変直線三本](../../sections/plane_leaf_radial.tex) の場合は [各直線上の指数差の平方](../../sections/plane_leaf_radial_exponents.tex) が 0,1 を避けると [三点付き直線と三つの値で圏が分類](../../sections/plane_leaf_radial_inverse.tex) される。 [局所系](../../sections/plane_leaf_triangle.tex) の [三つの跡](../../sections/plane_leaf_triangle_trace.tex) で [射影モノドロミーの固定点](../../sections/plane_leaf_triangle_simple.tex) を判定する。 [二つの標準切断](../../sections/plane_leaf_pencil.tex) と [一次部](../../sections/plane_leaf_pencil_form.tex) により、非有理指数で固定点がなければ [一般点から三点の射影局所系が戻る](../../sections/plane_leaf_pencil_return.tex)。 圏から一般点への写像は [有限とアフィンの B3 型 Weyl 群による二つの商](../../sections/plane_leaf_weyl.tex) で、[指標の像](../../sections/plane_leaf_weyl_character.tex) と [対称群の変化](../../sections/plane_leaf_weyl_symmetry.tex) も分かる。

三つの非整数指数の符号付き和が −2h−1 なら [固定点の直線部分束](../../sections/plane_leaf_jacobi.tex) が [次数 h+1 の不変曲線](../../sections/plane_leaf_jacobi_plane.tex) を与え、放射状の点での接線は [Jacobi 多項式](../../sections/plane_leaf_jacobi_polynomial.tex) で決まる。 [一次部が零となる点](../../sections/plane_leaf_affine.tex) の場合には [分裂性](../../sections/plane_leaf_affine_split.tex) と [和が 1 の非整数三指数](../../sections/plane_leaf_affine_class.tex) から圏を戻す。 非有理指数では [固定点の接表現](../../sections/plane_leaf_reducible.tex) で [同じ一般点を持つ圏を全て求め](../../sections/plane_leaf_reducible_inverse.tex)、非分裂なら [不変曲線の次数に上限がない](../../sections/plane_leaf_reducible_fibers.tex)。 共役の [行列式](../../sections/plane_cremona_degree.tex) と [局所指数](../../sections/plane_cremona_degree_local.tex) から [長さ四の点への最小次数](../../sections/plane_cremona_degree_minimal.tex) も決まる。 [Jacobi 多項式を法とする逆元](../../sections/plane_cremona_jacobi.tex) を使った [二曲線の収縮](../../sections/plane_cremona_jacobi_map.tex) と [平坦な退化](../../sections/plane_cremona_jacobi_family.tex) がある。

[正有理指数の解消](../../sections/plane_leaf_orbifold.tex) により [多重標準環](../../sections/plane_leaf_orbifold_ring.tex) が三点の軌道曲線から定まり、[双曲型の三点同士](../../sections/plane_leaf_orbifold_inverse.tex) で一般点の同型が判定できる。 相手を平面成分全体にとると [局所位数と重複度](../../sections/plane_cremona_pencil.tex) が [鉛筆の次数を制限](../../sections/plane_cremona_pencil_bound.tex) し、[対数接束が分裂する](../../sections/plane_cremona_pencil_free.tex)。 [数値制約](../../sections/plane_cremona_orders.tex) と [次数一の葉層](../../sections/plane_cremona_orders_linear.tex) により [高次には位数 2 が必要](../../sections/plane_cremona_orders_inverse.tex) である。 [放物線を除き](../../sections/plane_cremona_conic.tex)、[二接点の鉛筆](../../sections/plane_cremona_conic_equation.tex) により [位数 2 なら全ての一般点で二次の模型を構成](../../sections/plane_cremona_conic_inverse.tex) する。 [尖点三次の模型](../../sections/plane_cremona_cusp.tex) には [圏の一母数](../../sections/plane_cremona_cusp_class.tex) があり、[局所位数 2 と 3 が必要十分](../../sections/plane_cremona_cusp_fiber.tex) である。 四次鉛筆の二次曲線が二直線の [交点を通る](../../sections/plane_cremona_quartic.tex) 場合と [避ける](../../sections/plane_cremona_quartic_conic.tex) 場合で [三つの配置](../../sections/plane_cremona_quartic_third.tex) になる。 [各配置の指数](../../sections/plane_cremona_four.tex) により [三つの母数直線で圏を分類](../../sections/plane_cremona_four_class.tex) し、[三次の母数と二重被覆で比較](../../sections/plane_cremona_four_cover.tex) する。

六次では [二式の微分](../../sections/plane_cremona_sextic.tex) と [一次座標](../../sections/plane_cremona_sextic_coordinate.tex) から [二次曲線の滑らかさ](../../sections/plane_cremona_sextic_split.tex) が従う。 [種数四の完全交叉](../../sections/plane_cremona_projection.tex) の [特異点からの射影](../../sections/plane_cremona_projection_form.tex) により [二重根と単根](../../sections/plane_cremona_projection_exception.tex) が現れる。 [三点の局所指数](../../sections/plane_cremona_six.tex) と [二次曲線の三解](../../sections/plane_cremona_six_solutions.tex) で [六次の模型の圏を分類](../../sections/plane_cremona_six_class.tex) する。 [七重直線の係数比較](../../sections/plane_cremona_twelve.tex) と [種数一の除外](../../sections/plane_cremona_twelve_elliptic.tex) で [三点の双曲型の上の平面成分の全ての圏](../../sections/plane_cremona_twelve_spectrum.tex) が決まる。

[放物型](../../sections/plane_leaf_parabolic.tex) でも [標準環](../../sections/plane_leaf_parabolic_model.tex) と [有理な共役](../../sections/plane_leaf_parabolic_gauge.tex) が戻る。 [三点の剛性](../../sections/plane_leaf_resonant.tex) と [平行な直線束の次数](../../sections/plane_leaf_resonant_scalar.tex) により [共鳴時の放射状模型](../../sections/plane_leaf_resonant_class.tex) を分類する。 [アフィン型](../../sections/plane_leaf_translation.tex) の [三つの平行移動量と標識](../../sections/plane_leaf_translation_residue.tex) から [一般点を取ると標識が外れる](../../sections/plane_leaf_translation_inverse.tex)。 これは [楕円曲線の二捩れ点を忘れる](../../sections/plane_leaf_modular.tex) 写像で [節点](../../sections/plane_leaf_modular_node.tex) にも延び、[三重被覆](../../sections/plane_leaf_modular_map.tex) の分岐が求まる。 [四次の分母](../../sections/plane_leaf_logarithmic.tex) と [二重極](../../sections/plane_leaf_logarithmic_limit.tex) により、節点では同じ可除環に [二重交叉と三重交叉](../../sections/plane_leaf_logarithmic_node.tex) の圏がある。 [放物型を許すと](../../sections/plane_cremona_parabolic.tex) 一部で [六次の二解が合流](../../sections/plane_cremona_parabolic_high.tex) する。[三点全てが非自明な双曲型で圏の全ファイバー](../../sections/plane_cremona_parabolic_class.tex) を求めた。 [楕円曲線の周期](../../sections/plane_leaf_period.tex) による [モジュラー群の七点](../../sections/plane_leaf_period_triangle.tex) の上には [五つの次数でそれぞれ可算無限個の圏](../../sections/plane_leaf_period_division.tex) がある。 [一般葉の種数](../../sections/plane_leaf_genus.tex) と [例外型の六次](../../sections/plane_leaf_genus_exception.tex) から、双曲型で [交叉の候補が対数二成分に限られる](../../sections/plane_leaf_genus_exclude.tex)。 [不変微分の極](../../sections/plane_leaf_invariant.tex) と [有限軌道](../../sections/plane_leaf_invariant_orbit.tex) を比較すると [二点を固定する群か三つの平行移動](../../sections/plane_leaf_invariant_group.tex) だけが残る。 [分裂型](../../sections/plane_leaf_support.tex) の [一般葉の次数](../../sections/plane_leaf_support_unique.tex) からも分母の一意性を示し、[全ての模型の所属](../../sections/plane_leaf_support_all.tex) を決定した。

有限な三位数の逆数の和が一なら [標準切断の根](../../sections/plane_leaf_elliptic.tex) を取る。[楕円曲線から鉛筆](../../sections/plane_leaf_elliptic_base.tex) が戻り、[局所系で一般点を復元](../../sections/plane_leaf_elliptic_inverse.tex) できる。 [分裂性と接作用](../../sections/plane_leaf_euclidean.tex) による九個に [正四面体群](../../sections/plane_leaf_euclidean_tetrahedron.tex) を加えた [十個](../../sections/plane_leaf_euclidean_ten.tex) に尽きる。 [並進周期](../../sections/plane_leaf_suspension.tex) を [直線束の自己拡大](../../sections/plane_leaf_suspension_bundle.tex) に対応させ、[二倍写像と束の位相](../../sections/plane_leaf_suspension_four.tex) で正四面体の例も区別できる。

[微分の等号](../../sections/plane_cremona_elliptic.tex) と [余りの表](../../sections/plane_cremona_elliptic_orders.tex) から四次以上では [平面上の六重被覆](../../sections/plane_cremona_elliptic_sextic.tex) が生じる。 [写像の格子](../../sections/plane_cremona_eisenstein.tex) を [回転の積](../../sections/plane_cremona_eisenstein_periods.tex) と [重みの分割](../../sections/plane_cremona_eisenstein_collision.tex) で記述する。 [種数二被覆の次数](../../sections/plane_cremona_eight.tex) と [組紐](../../sections/plane_cremona_eight_braid.tex) から [八次元の偶ユニモジュラー格子](../../sections/plane_cremona_eight_unimodular.tex) が得られる。 [不変周期](../../sections/plane_cremona_cycles.tex) と [原始性](../../sections/plane_cremona_cycles_primitive.tex) で [固定部分](../../sections/plane_cremona_cycles_integral.tex) が決まる。 [E8の根](../../sections/plane_cremona_roots.tex) の [面積の上限](../../sections/plane_cremona_roots_volume.tex) から [四次以上の四候補](../../sections/plane_cremona_roots_degree.tex) を得た。 [非不変成分](../../sections/plane_cremona_contact.tex) の [二つの分岐点](../../sections/plane_cremona_contact_branch.tex) で [接触の下限](../../sections/plane_cremona_contact_order.tex) を使う。 [十二次](../../sections/plane_cremona_spectrum.tex) と [十八次](../../sections/plane_cremona_spectrum_symmetry.tex) が消え、[次数は六以下](../../sections/plane_cremona_spectrum_all.tex) となる。 [符号](../../sections/plane_cremona_sign.tex) を使って [二次](../../sections/plane_cremona_sign_conic.tex) と [三次](../../sections/plane_cremona_sign_cusp.tex) の各圏を十個の一般点に対応させる。 [四次](../../sections/plane_cremona_finite.tex) と [六次](../../sections/plane_cremona_finite_conic.tex) には両方の非分裂型だけが現れ、[各一般点を持つ全ての圏](../../sections/plane_cremona_finite_class.tex) が決まった。

### 例外型の境界

ねじれ三次の切断の三点から一点付き種数一曲線を復元。[種数二の粗空間への閉埋込み](../../sections/exceptional_moduli.tex)と対合の双有理共役。[節点三次の接線](../../sections/exceptional_tangent.tex) と [レベル2の六分岐点](../../sections/exceptional_tangent_branch.tex) で復元。[三接点が切断の基底](../../sections/exceptional_tangent_sections.tex) を与え、[全シンプレクティック群](../../sections/exceptional_tangent_monodromy.tex) が現れる。[反転の二つの六枚の被覆](../../sections/exceptional_marks_theta.tex) と [弦の二端のPrym](../../sections/exceptional_marks_prym.tex) を介して [負の圏](../../sections/exceptional_marks_negative.tex) に接続。

全域で往復し、非中央の平面十六配置も区別。[反転の種数二の直線と一節点で交わる](../../sections/reflection_cayley_stable.tex)。

### 30節点四次三様体型と偏極K3

[有理二重点切断は偏極 K3 と印の Weyl 軌道](../../sections/walsh_adeinverse_class.tex)。[三十節点の成分での孤立中心と向き](../../sections/walsh_severiclass_pair.tex)。[楕円正規五次の一般横断 A₁ は合流を含め二次対称積の二重切断](../../sections/walsh_bifull_class.tex)。

[楕円五次の横断 A₃ は二つの五次同種写像で分類](../../sections/walsh_gaussian_center_inverse.tex)。[横断 A₃ から A₁ へ動く二枝の窓](../../sections/walsh_gaussian_cover_family.tex) と [共通部分で異なる二つの Brauer 類](../../sections/walsh_gaussian_cover_residue.tex)。[反転との交点での切断を種数二曲線と一つの点対で復元](../../sections/divisor_pairmark_category.tex)。

[捻った解消の導来圏は印を忘れた辺](../../sections/divisor_pointtest_richelot.tex)。[井草型の十五対象の指定で生じる六次標準模型](../../sections/ore_igcanonical.tex) と [第三コホモロジー](../../sections/ore_ighodge_boundary.tex)。[正種数の第二曲線の強制](../../sections/walsh_twins_inverse_square.tex) と [二捩れの基底と Abel 切断による二本の楕円五次の分類](../../sections/walsh_twins_class_pair.tex)。

[同じ抽象中心で一般に導来同値でも異なる二圏](../../sections/walsh_twins_class_degree.tex)。[二つの五次超曲面の補集合と十の合流](../../sections/walsh_twinsopen_total.tex)。[二本を替える位数四の四次 Cremona 変換](../../sections/walsh_twinscremona_degree.tex)。

[同一視の固定曲面](../../sections/walsh_twinsexception_surface.tex)。[二次同種な曲線の割線](../../sections/walsh_twinssecant_variety.tex) と [Calabi–Yau 解消](../../sections/walsh_twinsresolution_cy.tex) の [Hodge 数 (4,4)](../../sections/walsh_twinsdeform_hodge.tex)。

[二本の順序を残す圏](../../sections/walsh_twinsordered_moduli.tex) の分類空間には単連結な Hodge 数 (10,4) の模型がある。[取替えの二回の割線変換への分解](../../sections/walsh_twinsfactor_canonical.tex) と [二次同種による分類の対応](../../sections/walsh_twinsdual_categories.tex) は楕円曲線上の二捩れを使う。[自己同型群の四つの型](../../sections/walsh_twinsnodes_group.tex) は特異曲線に沿う対称性で分かれる。

[全有理二重点域での幾何学的商](../../sections/walsh_adecover_quotient.tex) は、切断の表示を指定して、滑らかな切断上の印の被覆を [正規化で延長](../../sections/walsh_adecover.tex) したものの Zariski 開部分である。

[全 AS 点での 30節点四次三様体型の滑らかさ](../../sections/walsh_sliceglobal_smooth.tex) は特異曲線を持つ中心にも及ぶ。全中心を持ち上げる部分で、切断を指定し枠を外すと十九次元である。 [解消から切断への周期](../../sections/walsh_adebase_mirror.tex) は例外 Weyl 群の商となる。 [切断付き窓の局所周期](../../sections/walsh_adeperiod_group.tex) は印と法 4 で直交する根の反射群による中間商である。 [切断上の恒等を誘導する有限群](../../sections/walsh_adeinertia_action.tex) は [例外格子の飽和](../../sections/walsh_adeinertia_lattice.tex) から計算する。 中心の自己同型は [一般の切断で忠実](../../sections/walsh_generalfix.tex) であり、[二重被覆](../../sections/walsh_generalfix_double.tex) でも成り立つ。 一般横断切断から [三次元中心の因子類群](../../sections/walsh_classcut_group.tex) と [Brauer 類の位数](../../sections/walsh_classcut_sign.tex) を計算できる。 [特異曲線を横切る弱 Lefschetz 単射](../../sections/walsh_tube_exact.tex) と [正則部分の整数二次](../../sections/walsh_tube_second.tex) が使える。 [管状サイクルの飽和商](../../sections/walsh_torsiontube_residue.tex) が正則部分の Brauer 群になり、[印を比較](../../sections/walsh_torsiontube_marks.tex) できる。 [最大可換被覆](../../sections/walsh_tcover.tex) が [K3 切断のシンプレクティックな群作用](../../sections/walsh_tcover_kthree.tex) を決める。 捩れの位数が十六ならば [被覆は射影三空間](../../sections/walsh_maximal_space.tex) になり、[射影表現の交換子](../../sections/walsh_maximal_form.tex) から復元する。 [二つの商](../../sections/walsh_twocovers_image.tex) では [許される交代形式](../../sections/walsh_twocovers_orbit.tex) がそれぞれ一軌道となる。 [不変四次曲面](../../sections/walsh_igusa.tex) からの [逆構成](../../sections/walsh_igusa_eval.tex) で、[最大捩れの二圏](../../sections/walsh_igusa_class.tex) を中心だけで分類する。 [中心を同定](../../sections/walsh_igmark_fixed.tex) すれば、井草四次で六つの Brauer 類が実現する。 [商スタック](../../sections/walsh_igstar.tex) の十五の三重点での単純対象の個数が [六座標の一つ](../../sections/walsh_igstar_mark.tex) を選ぶ。

井草四次の [接切断](../../sections/walsh_igtangent.tex) を [六点配置の余接平面](../../sections/walsh_igtangent_plane.tex) に射影すると、[同じ六点の Kummer 四次](../../sections/walsh_igtangent_branch.tex) が得られる。 [二倍写像](../../sections/walsh_igdouble.tex) の [Weil 対とペンタッド](../../sections/walsh_igdouble_pairing.tex) により、[単純対象一つを指定した井草型](../../sections/walsh_igdouble_class.tex) と十直線の反転を結ぶ。 [接切断の解消への Brauer 群の制限](../../sections/walsh_igbrauer_restrict.tex) は交代形式を代数的な類で割る全射である。 K3 の Picard 数 17 で [三十一の Enriques 商の非零類の引戻し](../../sections/walsh_igenriques_bijection.tex) が異なり、十直線の反転の六類が井草型に一致する。 [実乗法による消滅](../../sections/walsh_igsplit_real.tex) では、判別式五が十直線の反転の除外に対応する。 [格子埋込みの周期条件](../../sections/walsh_igwalls.tex) と [二族での引戻し](../../sections/walsh_igwalls_types.tex) は高い Picard 数にも及ぶ。 [核の実現](../../sections/walsh_igrealize_period.tex) により [六類の一致の五通り](../../sections/walsh_igrealize_table.tex) が全て起こる。 [十五の特異直線での分岐](../../sections/walsh_iglines_total.tex) だけでも六圏を特徴付け、[単純対象の二重被覆](../../sections/walsh_iglines_simple.tex) を得る。

井草型の 30節点四次三様体型内での [十五変数](../../sections/walsh_igslice_period.tex) から [変形後の捩れ](../../sections/walsh_igslice_torsion.tex) を読み取れる。 [偏極と印の法二表示](../../sections/walsh_igquadratic.tex) により [中心上の移動量と Brauer 類の位数](../../sections/walsh_igquadratic_test.tex) を判定し、[各既約成分](../../sections/walsh_igquadratic_loci.tex) を得る。 [Petersen グラフの閉路](../../sections/walsh_igpetersen.tex) に沿って [特異曲線](../../sections/walsh_igpetersen_degree.tex) が残る。 [中心の二次の変化](../../sections/walsh_igjet_line.tex) には [三重点の印](../../sections/walsh_igjet_order.tex) が現れる。 十二の五角形を変形して [楕円正規五次の特異曲線](../../sections/walsh_igpentagon_curve.tex) を得る。 [対称行列による局所表示](../../sections/walsh_igmatrix.tex) で、[ほかの五頂点の節点](../../sections/walsh_igmatrix_nodes.tex) を得る。 曲線を吹き上げると [十点で割れる円錐曲線束と五節点](../../sections/walsh_igpinch_total.tex) になる。

[割線変換](../../sections/walsh_chord.tex) は逆の基底に [楕円スクロール](../../sections/walsh_chord_scroll.tex) を持ち、[四次の中心を二次超曲面に移す](../../sections/walsh_chord_quadric.tex)。 [交線の正規化は連結エタール二重被覆](../../sections/walsh_bisecant_nodes.tex) で、[楕円曲線と五節点の二重切断から中心に戻せる](../../sections/walsh_bisecant_inverse.tex)。 [Brauer 群は位数二](../../sections/walsh_chordbrauer_group.tex) であり、[実現するもの同士の圏同値は中心だけで決まる](../../sections/walsh_chordbrauer_class.tex)。

[ノルムの二解](../../sections/walsh_bisection.tex) と [階数二、次数五の楕円曲線上の束の切断](../../sections/walsh_bisection_sections.tex) から、[十次元の二候補](../../sections/walsh_bisection_family.tex) を得る。 [二点を通る超平面](../../sections/walsh_nl.tex) を使うと、[各中心の非常に一般の K3 切断](../../sections/walsh_nl_quintic.tex) の Picard 群は階数六となる。

[有理同値で二等分した曲線](../../sections/walsh_residue_eval.tex) により、二次のコホモロジー類の評価を楕円曲線上の二捩れに移せる。 [超平面の二乗](../../sections/walsh_parity.tex) に適用すれば、[Walsh に必要なノルムの解](../../sections/walsh_parity_choice.tex) が決まる。 [井草型からの稠密性](../../sections/walsh_bispread.tex) と [全点への延長](../../sections/walsh_bispread_all.tex) で十分性も従う。 [K3 切断の印を与える式](../../sections/walsh_bimark_formula.tex) によって、[五節点型の無標識の圏と幾何の一対一対応](../../sections/walsh_bimark_class.tex) が得られる。

[割線の錐の排除](../../sections/walsh_bireg.tex) と [原始な因子類](../../sections/walsh_bireg_primitive.tex) を用いると、[四次の逆構成](../../sections/walsh_bireg_inverse.tex) は合流を許す。 [全 Brauer 群は二端点のトレースの核と二重直線の重複度で決まる](../../sections/walsh_bitrace_kernel.tex)。[分岐のない部分](../../sections/walsh_bitrace_unramified.tex) は高々位数二である。 [二重直線の寄与](../../sections/walsh_bitangent.tex) を選別すると、エタールの場合に [全 Brauer 群の階数](../../sections/walsh_bitangent_rank.tex) が得られる。 [分岐のない留数に対する分類](../../sections/walsh_binorm_class.tex) は退化点と孤立点の合流を許す。

[全 Walsh 中心の三次の交叉積は零](../../sections/walsh_isotropic_product.tex) である。[解消の三次の群](../../sections/walsh_isotropic_exceptional.tex) は例外集合への制限で検出できる。 [Prym 部分での交叉形式](../../sections/walsh_biprym_form.tex) の階数は分岐数であり、[楕円正規五次で一般横断 A₁ の全中心の像](../../sections/walsh_biprym_image.tex) を決定する。

[反対窓による五反射](../../sections/walsh_bifix.tex) の固定部分は [十次元](../../sections/walsh_bifix_ten.tex) で、[楕円正規五次曲線が残る](../../sections/walsh_bifix_curve.tex)。 [各実現から五節点型へ](../../sections/walsh_bifull.tex) 動かし、[留数をトーラスで測る](../../sections/walsh_bifull_residue.tex) と、[この特異曲線と一般横断型だけによる全圏の分類](../../sections/walsh_bifull_class.tex) を得る。

横断 A₃ では [正種数の曲線の逆像](../../sections/walsh_gaussian.tex) と [五次の外の階数三](../../sections/walsh_gaussian_rank.tex) から [余分な直線を除く](../../sections/walsh_gaussian_line.tex)。

[五捩れの作用](../../sections/walsh_gaussian_center.tex) と [中心の自己同型群](../../sections/walsh_gaussian_center_group.tex) から [次数五の商で二つの圏を区別](../../sections/walsh_gaussian_center_inverse.tex) する。

[法方向の核](../../sections/walsh_gaussian_chord.tex) から [二端の同種写像](../../sections/walsh_gaussian_chord_end.tex) を定め、[楕円スクロールの二重接触](../../sections/walsh_gaussian_chord_double.tex) を得る。

[二直線の被覆](../../sections/walsh_gaussian_quadric.tex) と [全点での横断型](../../sections/walsh_gaussian_quadric_smooth.tex) により [割線から四次を構成](../../sections/walsh_gaussian_quadric_unique.tex) する。

[二回の吹上げ](../../sections/walsh_gaussian_resolution.tex)、[三曲面の交わり](../../sections/walsh_gaussian_resolution_ends.tex)、[三次の整数格子](../../sections/walsh_gaussian_resolution_matrix.tex) を求める。

[両留数](../../sections/walsh_gaussian_brauer.tex) は [同じ二捩れ](../../sections/walsh_gaussian_brauer_pair.tex) で、[中間Jacobianに付ける第三の曲面](../../sections/walsh_gaussian_brauer_mark.tex) が二圏を分ける。

[二種類のノルム](../../sections/walsh_gaussian_limit.tex) で [接触する五点](../../sections/walsh_gaussian_limit_divisor.tex) を指定し [横断 A₁ を A₃ に特殊化](../../sections/walsh_gaussian_limit_arc.tex) する。

[二つの枝の正規化](../../sections/walsh_gaussian_norm.tex) と [交わらない法方向](../../sections/walsh_gaussian_norm_direction.tex) を [四次単数が交換する](../../sections/walsh_gaussian_norm_quotient.tex)。

[五鎖の貼合せ](../../sections/walsh_gaussian_mirror.tex) と [二移動](../../sections/walsh_gaussian_mirror_shift.tex) から [反対窓の五互換](../../sections/walsh_gaussian_mirror_even.tex) を求める。

[中心を保つ四元群](../../sections/walsh_gaussian_fixed.tex) の [二つの固定部分](../../sections/walsh_gaussian_fixed_split.tex) の交わりで [特異曲線の次数が十になる](../../sections/walsh_gaussian_fixed_degree.tex)。

[曲線を動かして正規化](../../sections/walsh_gaussian_lift.tex) し、[同じ中心と Brauer 類の上の二点](../../sections/walsh_gaussian_lift_frame.tex) を [各枝の固定部分で比較](../../sections/walsh_gaussian_lift_pair.tex) する。

[符号を戻した被覆](../../sections/walsh_gaussian_cover.tex) に [窓の解析族](../../sections/walsh_gaussian_cover_family.tex) があり、[共通部分の留数](../../sections/walsh_gaussian_cover_residue.tex) が二つの Brauer 類を分ける。

[二本目の楕円五次](../../sections/walsh_twins.tex) を構成し、[一致する場合](../../sections/walsh_twins_curve.tex) を含めて [指定を替える対合](../../sections/walsh_twins_swap.tex) を得る。

[交点の局所形](../../sections/walsh_twins_contact.tex) と [差の微分](../../sections/walsh_twins_contact_normal.tex) から [五点の完全線型系](../../sections/walsh_twins_contact_linear.tex) を得る。

[例外因子の底](../../sections/walsh_twins_brauer.tex) と [Gysin 行列](../../sections/walsh_twins_brauer_matrix.tex) で [両曲線の留数を一致させる](../../sections/walsh_twins_brauer_group.tex)。

[偏極の半分](../../sections/walsh_twins_parity.tex) と [奇数条件](../../sections/walsh_twins_parity_test.tex) で [実現する二つの類](../../sections/walsh_twins_parity_pair.tex) を選ぶ。

[大域的なデータ](../../sections/walsh_twins_global.tex) で [評価を Weil 対に同定](../../sections/walsh_twins_global_evaluation.tex) し [二つの実現の同時稠密性](../../sections/walsh_twins_global_dense.tex) を示す。

[十節点切断の格子](../../sections/walsh_twins_all.tex) で [二つの窓の極限](../../sections/walsh_twins_all_limit.tex) を取り [全てのデータで二類を実現](../../sections/walsh_twins_all_pair.tex) する。

[もう一本の正種数曲線](../../sections/walsh_twins_inverse.tex) があれば [法平面を含まず](../../sections/walsh_twins_inverse_plane.tex)、[二本とも楕円正規五次](../../sections/walsh_twins_inverse_square.tex) になる。

[二つの同型の積](../../sections/walsh_twins_class.tex) は反転となり、[二捩れの基底と切断で圏を分類](../../sections/walsh_twins_class_pair.tex) すると [同じ抽象中心に一般に二圏](../../sections/walsh_twins_class_degree.tex) がある。

[切断の第一の五次式](../../sections/walsh_twinsext.tex) の外では [安定拡大](../../sections/walsh_twinsext_open.tex) から [外積による三次と二次の逆変換](../../sections/walsh_twinsext_cubic.tex) を得る。

[二次超曲面の頂点](../../sections/walsh_twinscones.tex) と [楕円四次を通る錐](../../sections/walsh_twinscones_vertex.tex) の [二頂点を結ぶ直線](../../sections/walsh_twinscones_line.tex) が退化を決める。

[安定拡大の平面](../../sections/walsh_twinsdisc.tex) と [二次同種写像](../../sections/walsh_twinsdisc_bundle.tex) から [第二の五次式と行列式の平方](../../sections/walsh_twinsdisc_square.tex) を得る。

[二本が離れる条件](../../sections/walsh_twinsopen.tex) と [合流の十点](../../sections/walsh_twinsopen_diagonal.tex) を [二つの五次式の補集合](../../sections/walsh_twinsopen_total.tex) で統合する。

[第二曲線の四次行列](../../sections/walsh_twinsmatrix.tex) の [行列式](../../sections/walsh_twinsmatrix_det.tex) と [随伴行列の二次式](../../sections/walsh_twinsmatrix_adjugate.tex) を求める。

[反転を二乗に持つ](../../sections/walsh_twinscremona.tex) [位数四の Cremona 変換](../../sections/walsh_twinscremona_degree.tex) で [境界の引戻し](../../sections/walsh_twinscremona_boundary.tex) を求める。

[合流の四固有値](../../sections/walsh_twinspencil.tex) から [五次の鉛筆](../../sections/walsh_twinspencil_action.tex) と [三形式の符号](../../sections/walsh_twinspencil_form.tex) を決定する。

[四次単数の固定条件](../../sections/walsh_twinsexception.tex) と [固定次元](../../sections/walsh_twinsexception_dimension.tex) から [二圏が一つになる曲面](../../sections/walsh_twinsexception_surface.tex) を得る。

[二零点のスクロール](../../sections/walsh_twinsisogeny.tex) の [二次同種な楕円五次](../../sections/walsh_twinsisogeny_curve.tex) で [第一の五次の二枝](../../sections/walsh_twinsisogeny_double.tex) を読む。

[二つの固定直線](../../sections/walsh_twinssecant.tex) と [二割線に会う直線](../../sections/walsh_twinssecant_chord.tex) を用い [第二の境界を割線多様体と同定](../../sections/walsh_twinssecant_variety.tex) する。

[基底での滑らかさ](../../sections/walsh_twinscy.tex) と [法錐の三次曲線](../../sections/walsh_twinscy_cone.tex) から [二十五点だけで変わる横断型](../../sections/walsh_twinscy_twentyfive.tex) を決める。

[二度の吹上げ](../../sections/walsh_twinsresolution.tex) と [Euler 数の変化](../../sections/walsh_twinsresolution_euler.tex) から [Euler 数零の Calabi–Yau 三次元多様体](../../sections/walsh_twinsresolution_cy.tex) を得る。

[四因子の交叉行列](../../sections/walsh_twinshodge.tex) と [商束の安定性](../../sections/walsh_twinshodge_normal.tex) により [反標準系を決定](../../sections/walsh_twinshodge_pencil.tex) する。

[三次錐の変位](../../sections/walsh_twinsdeform.tex) で [吹上げの中心の変形を制限](../../sections/walsh_twinsdeform_vertical.tex) し、[二つの Hodge 数を 4 と決定](../../sections/walsh_twinsdeform_hodge.tex) する。

[五捩れの自由作用](../../sections/walsh_twinsfree.tex) と [単連結性](../../sections/walsh_twinsfree_pi.tex) から [原点を忘れる商](../../sections/walsh_twinsfree_cover.tex) を得る。

[反転の符号](../../sections/walsh_twinsfixed.tex) を追うと [種数 2 の四次](../../sections/walsh_twinsfixed_plane.tex) と [五本の射影直線が固定](../../sections/walsh_twinsfixed_locus.tex) される。

[反転商の解消](../../sections/walsh_twinsordered.tex) は [単連結](../../sections/walsh_twinsordered_group.tex) であり、[順序を残す分類空間と双有理](../../sections/walsh_twinsordered_moduli.tex) である。

[二収縮の像](../../sections/walsh_twinsfactor.tex) から [第一段の二次式](../../sections/walsh_twinsfactor_quadric.tex) を取り出し、[割線変換二回で取替えを構成](../../sections/walsh_twinsfactor_canonical.tex) する。

[双対同種](../../sections/walsh_twinsdual.tex) は [鉛筆の値を反転](../../sections/walsh_twinsdual_pencil.tex) し、[両分類を対応させる](../../sections/walsh_twinsdual_categories.tex)。

[固定平面の割線変換](../../sections/walsh_twinsplane.tex) と [四次曲線の式](../../sections/walsh_twinsplane_ratio.tex) から [取替えは超楕円対合](../../sections/walsh_twinsplane_exchange.tex) と分かる。

[常に j = 1728 の固定三次](../../sections/walsh_twinsgauss.tex) の [次数 6 の写像](../../sections/walsh_twinsgauss_map.tex) が [二本を交換できる圏](../../sections/walsh_twinsgauss_classes.tex) を分類する。

[正規化した鉛筆](../../sections/walsh_twinslevel.tex) の [分岐値](../../sections/walsh_twinslevel_sextic.tex) は [モジュラー曲線の座標](../../sections/walsh_twinslevel_modular.tex) となる。

[端での消滅因子](../../sections/walsh_twinsresidual.tex) を使って [二境界の交叉](../../sections/walsh_twinsresidual_chord.tex) と [補集合の Euler 数](../../sections/walsh_twinsresidual_euler.tex) を求める。

[Milnor 数の和](../../sections/walsh_twinsnodes.tex) で [全ての節点](../../sections/walsh_twinsnodes_list.tex) を決め、[自己同型群の四つの場合](../../sections/walsh_twinsnodes_group.tex) を区別する。

[有理二重点だけを許す全ての正規反標準切断の分類](../../sections/walsh_adeinverse_class.tex) は、最小解消の偏極と法 4 の印の例外 Weyl 軌道を使う。[三条件](../../sections/walsh_adecut.tex) から [窓と切断を復元](../../sections/walsh_adeinverse.tex) でき、[中心の滑らかな点で接した場合](../../sections/walsh_adeinverse_point.tex) も判別する。 横断切断での [積と順序付き根](../../sections/walsh_skewlift_root.tex) が切断の変形を与える。移動は偏極の加算であり、同じ中心と Brauer 類で切断を取り替えて圏同値類を得る。

孤立特異点を持つ全域では [正則部分の整数格子](../../sections/walsh_milnor.tex) から [各特異点に集まる節点の個数](../../sections/walsh_milnor_balance.tex) が分かる。 [リンクの二つの Lagrange 部分群](../../sections/walsh_link_intersection.tex) から [正則部分の Brauer 群の位数](../../sections/walsh_link_order.tex) を計算できる。 局所式 xy=f では [滑らかな高々四枝と異なる四捩れの値](../../sections/walsh_suspension_colors.tex) を得る。 [例外集合の捩れで不分岐性を判定](../../sections/walsh_unramified_test.tex) でき、[リンクの二次ホモロジーに捩れがない全域](../../sections/walsh_unramified_abstract.tex) では抽象中心と不分岐生成元が圏を分類する。 [枝を同時に分解](../../sections/walsh_chain.tex) して [小解消の鎖](../../sections/walsh_chain_resolution.tex) を得る。 [四捩れが枝の巡回順序を決め、間隔が単純の次元](../../sections/walsh_flag_weights.tex) になる。 [全枝の同時分解が局所代数の持上げの必要十分条件](../../sections/walsh_flaglift_order.tex) となる。 [局所の最大節点数の閉包](../../sections/walsh_deltalocus_nodes.tex) は滑らかで余次元は節点数に等しい。

孤立特異点を持つ全 Walsh 中心で [滑らかな反標準切断を指定した形式変形](../../sections/walsh_sliceperiod_smooth.tex) は偏極 K3 の十九次元の変形に一致する。[不分岐群が非零](../../sections/walsh_sliceperiod_finite.tex) なら窓の全変形が Walsh に留まる。 全点が xy=f 型なら [中心の分解変形と窓の変形](../../sections/walsh_patch_inverse.tex) は Artin 底で往復する。 [全変形からの三十条件は独立](../../sections/walsh_conductor_normal.tex) で [二重被覆を保つ変形は十四次元](../../sections/walsh_conductor_branch.tex) となる。

[長さ三十の部分スキームの三次評価](../../sections/walsh_polars_cubic.tex) により [合流時にも極三次式から四次中心を復元](../../sections/walsh_polars_inverse.tex) できる。 [三十節点の平坦極限](../../sections/walsh_severi_flat.tex) と [境界の欠損公式](../../sections/walsh_severi_defect.tex) を参照。

欠損が零なら [切断の Picard 群](../../sections/walsh_limitcut.tex) と [四捩れの特殊化](../../sections/walsh_limitcut_mark.tex) から [同じ切断を持つ Walsh 中心](../../sections/walsh_limitcut_model.tex) を構成できる。 [切断を固定する二つの極限の比較](../../sections/walsh_fixcut_limit.tex) を使う。 [指定した成分での孤立中心の実現条件](../../sections/walsh_severiclass.tex) は欠損零であり、[三次の捩れによる向き](../../sections/walsh_severiclass_pair.tex) を選べば無標識の圏と往復する。

[任意の滑らかな切断上の自己同型の忠実性](../../sections/walsh_constcut.tex) から [表示の取替えの分離](../../sections/walsh_constcut_proper.tex) を得る。 [実現する巡回部分群と三十節点の成分の解析的な枝](../../sections/walsh_severibranch_all.tex) が対応し、[滑らかな正規化の上で二つの向きと八つの印](../../sections/walsh_severibranch_normal.tex) が動く。 [八枚の被覆は連結でモノドロミーは二面体群](../../sections/walsh_eightcover_global.tex) である。

[滑らかな任意の切断の印付き同型が一意に延びる](../../sections/walsh_opencut.tex)。[実現する切断の開埋込み](../../sections/walsh_opencut_torsor.tex) により [候補全体の連結性](../../sections/walsh_opencut_period.tex) が分かる。

[矢の階数の下限](../../sections/walsh_smallrank.tex) により [小階数の束との Euler 数が全て正になることを排除](../../sections/walsh_smallrank_euler.tex) できる。 [四つの障害の排除](../../sections/walsh_smallwalls_two.tex) により [滑らかな全切断での四束の安定性と開部分の決定](../../sections/walsh_smallwalls_all.tex) を得る。

特異切断では [負次数の導分](../../sections/walsh_singularsep.tex) により [二次錐を含む極限の分離](../../sections/walsh_singularsep_limit.tex) ができる。 [行列式写像](../../sections/walsh_normsep.tex) を使って [窓同型にも極限を取れる](../../sections/walsh_normsep_faithful.tex)。

[反射的引戻しで全ての有理二重点を扱う](../../sections/walsh_adepull.tex) と [四頂点の局所表現が一致](../../sections/walsh_adepull_local.tex) し、[解消上に四束を移せる](../../sections/walsh_adepull_global.tex)。 [格子の三条件が必要](../../sections/walsh_adecut_necessary.tex) で、[解消上の印の一致から窓の同型](../../sections/walsh_adecut_specialize.tex) を得る。 [例外曲線の反射](../../sections/walsh_exceptional_reflect.tex) は安定な四束の基本変換になる。 [特異点での分裂の自由度](../../sections/walsh_alcove_orbit.tex) は印の Weyl 軌道で吸収できる。 [二つの評価](../../sections/walsh_adeeval_two.tex) は局所表現に欠けがあっても全射になる。

三十節点中心の [一節点を通る二十四本の直線](../../sections/walsh_branch_nodes.tex) と [標準種数四曲線](../../sections/walsh_branch_nodes_surface.tex)。[抽象的な五十三節点六次曲面から節点付き中心を復元](../../sections/walsh_branch_nodes_inverse.tex) できる。

[分岐面の偶集合](../../sections/walsh_branch_code.tex) で [節点の型](../../sections/walsh_branch_code_trace.tex) と [十二点ずつの二分割](../../sections/walsh_branch_code_size.tex) が決まる。[二十四点上の法四の印](../../sections/walsh_branch_marks.tex) と [射影の取替え](../../sections/walsh_branch_marks_inverse.tex) により、該当する無標識の圏と往復できる。

[薄い二十点を通る一意な二次式](../../sections/walsh_thin_pencil.tex) と [二十点で二次主要部が退化する四次式](../../sections/walsh_thin_pencil_degenerate.tex) が定まる。[次数十の曲線](../../sections/walsh_thin_curve.tex) は [対称行列式](../../sections/walsh_thin_curve_symmetric.tex) の階数二以下の場所である。[二重被覆](../../sections/walsh_thin_curve_unique.tex) と [算術種数六の商](../../sections/walsh_thin_curve_genus.tex) が二十点から復元される。

[偏極曲線と二次切断](../../sections/walsh_thin_torelli.tex) から [節点を指定せず圏に戻す](../../sections/walsh_thin_torelli_inverse.tex)。[二次式を止める変形](../../sections/walsh_thin_torelli_tangent.tex) により [二つの追加特異点で中心が一意](../../sections/walsh_thin_torelli_pair.tex) となり、一般点では [相対倍率も決まる](../../sections/walsh_thin_torelli_curve.tex)。[二十節点の標準曲面](../../sections/walsh_thin_morse.tex) を共有する鉛筆の [残る追加特異点](../../sections/walsh_thin_morse_member.tex) も節点になる。

[対称行列式の一般性](../../sections/walsh_thin_general.tex) により [種数六のエタール二重被覆の十次元の族と五次元の二倍標準因子族](../../sections/walsh_thin_general_moduli.tex) を得る。[二十一節点の一員](../../sections/walsh_thin_general_count.tex) は四十一個。

[対称行列からの偶Clifford代数](../../sections/walsh_clifford_square.tex) の類は [位数四のBrauer類の二倍](../../sections/walsh_clifford_square_brauer.tex) である。一般の超平面から30節点四次三様体型と楕円八次被覆型の反対階数六に共通の四次K3切断を得る。 [階数二束の対](../../sections/walsh_clifford_k3.tex) と [安定性](../../sections/walsh_clifford_k3_unique.tex) を使うと [法二の中間被覆の523776点](../../sections/walsh_clifford_k3_dominant.tex) は一般の四次曲面の対称表示に対応する。 [次数零の障害](../../sections/walsh_clifford_walls.tex) を除いて [安定束へ特殊化](../../sections/walsh_clifford_walls_stable.tex) し、[次数二の二条件](../../sections/walsh_clifford_walls_maps.tex) も除くと [全ての滑らかな四次K3で逆構成](../../sections/walsh_clifford_walls_inverse.tex) ができる。

[接空間](../../sections/walsh_clifford_tangent.tex) と [十節点の一意性](../../sections/walsh_clifford_tangent_nodes.tex) により [非常に一般の四次K3を持つ反転の523776圏](../../sections/walsh_clifford_tangent_count.tex) は重複しない。各々に30節点四次三様体型の圏が524288個対応する。[法二の印の有理商](../../sections/walsh_clifford_tangent_quotient.tex) は偏極Enriques曲面の族と十次元射影空間の積に双有理である。

Walshの切断に必要な階数二と四の非空性には [種数二と四のK3への変形](../../sections/walsh_genus_four.tex)、[単純束の延長](../../sections/walsh_genus_four_family.tex)、[傾きの調整](../../sections/walsh_genus_four_semistable.tex) による [評価束からの直接証明](../../sections/walsh_genus_four_bundle.tex) がある。

[次数二の因子の対](../../sections/walsh_clifford_octad.tex) と [階数一の射](../../sections/walsh_clifford_octad_points.tex) により [有限基点を許す表示](../../sections/walsh_clifford_octad_inverse.tex) を分類する。[零から六点と八点の各族](../../sections/walsh_clifford_octad_strata.tex) は既約である。 [八点の場合](../../sections/walsh_clifford_involution.tex) は平面対合と偶シータ標数で決まる。[辺](../../sections/walsh_clifford_involution_edges.tex) は双接線の逆像を、[基点](../../sections/walsh_clifford_involution_seven.tex) は平面七点型の例外束を与える。 [Walshへの持上げ](../../sections/walsh_clifford_lifts.tex) では [判別式12、24、28、44、76、108の六因子](../../sections/walsh_clifford_lifts_divisors.tex) で一部の印が失われる。

[八基点のときの二移動](../../sections/walsh_clifford_even.tex) は平面対合で実現される。[固定曲線の偶シータ標数](../../sections/walsh_clifford_even_pair.tex) と商の分岐曲線の偶シータ標数ごとに [128の持上げ候補](../../sections/walsh_clifford_even_marks.tex) がある。 [固定曲線への制限](../../sections/walsh_clifford_fixed.tex) で二移動の捻りがこの曲線の偶シータ標数になる。

[随伴行列](../../sections/walsh_clifford_normal.tex) の独立性と [長さ十の補間](../../sections/walsh_clifford_normal_pairs.tex) から [三次元への延長の一意性](../../sections/walsh_clifford_normal_unique.tex) を得る。 [制限の単射](../../sections/walsh_clifford_global.tex) と [束の同時変形](../../sections/walsh_clifford_global_limit.tex) により [孤立特異点の四次超曲面型の全域](../../sections/walsh_clifford_global_center.tex) でBrauer類の二倍を表す表示が存在する。

八基点の適合切断があれば [対合の延長](../../sections/walsh_double_web.tex) と [固定曲面の平方根](../../sections/walsh_double_web_theta.tex) から [二つの対称行列式の和が平方になる表示](../../sections/walsh_double_web_pair.tex) を得る。 [商のBrauer群](../../sections/walsh_double_descent.tex) と [分岐での基本変換](../../sections/walsh_double_descent_difference.tex) で、同定を保てば [二つの向きだけが残る](../../sections/walsh_double_descent_sign.tex)。

滑らかな適合切断全般で、[四束の無限小近傍への延長](../../sections/walsh_atiyah.tex) が [中心方程式の係数](../../sections/walsh_atiyah_coordinates.tex) を決める。[Atiyah類の共通核](../../sections/walsh_atiyah_direction.tex) が法方向の直線となる。 [第二近傍での全域の判定](../../sections/walsh_atlas.tex) と [二つの網での一次判定](../../sections/walsh_atlas_pair.tex) により、[二つの網を固定した六十四の延長](../../sections/walsh_atlas_count.tex) を得る。

[巡回四重被覆で一致する二標数](../../sections/walsh_fourth.tex) の上では [標準束の四乗根](../../sections/walsh_fourth_roots.tex) が六十四候補を区別し、[曲面のWeil類](../../sections/walsh_fourth_surface.tex) に延びる。 [三重点](../../sections/walsh_fourth_cubic.tex) と [射影](../../sections/walsh_fourth_cubic_relations.tex) により [四重接触する平面三次曲線](../../sections/walsh_fourth_cubic_contact.tex) が一意に戻る。 [接触から偶シータ標数を作り](../../sections/walsh_fourth_inverse.tex)、[適合性](../../sections/walsh_fourth_inverse_test.tex) を [四重被覆の分裂](../../sections/walsh_fourth_inverse_formula.tex) で判定する。 [平面三次と長さ十二の因子](../../sections/walsh_cubic_moduli.tex) から [中心と自己同型](../../sections/walsh_cubic_moduli_automorphisms.tex) を復元し、[原始四乗根を加えた四つ組](../../sections/walsh_cubic_moduli_classification.tex) で巡回型の無標識の圏を分類する。

[位数四の点を持つ楕円曲線](../../sections/walsh_cubic_elliptic.tex) の上に [次数一の del Pezzo 曲面](../../sections/walsh_cubic_elliptic_surface.tex) が現れる。[Hesse鉛筆の商](../../sections/walsh_cubic_elliptic_hesse.tex) の滑らかな一員では、基点を除き [Weil対を反転する三捩れの同型](../../sections/walsh_cubic_elliptic_torsion.tex) が得られる。[八点の吹上げ](../../sections/walsh_cubic_elliptic_rational.tex) から三次元のモジュライの有理性が従う。 [主偏極曲面の貼合せ](../../sections/walsh_cubic_jacobian.tex) と [積となる三つの例外](../../sections/walsh_cubic_jacobian_split.tex) を使い、[種数二の曲線から楕円曲線への三重被覆とPrym](../../sections/walsh_cubic_jacobian_cover.tex) で分類する。[コンパクト型の曲線](../../sections/walsh_cubic_jacobian_stable.tex) は三例も含む。 [全分岐する三例](../../sections/walsh_cubic_ramification.tex) は滑らかな種数二の側にあり、[相補被覆の式](../../sections/walsh_cubic_ramification_formula.tex) で [同時全分岐](../../sections/walsh_cubic_ramification_moduli.tex) を決められる。

[節点の向き](../../sections/walsh_cubic_boundary.tex) で [既約節点三次](../../sections/walsh_cubic_boundary_nodal.tex)、[二次曲線と直線](../../sections/walsh_cubic_boundary_conic.tex)、[三角形とKlein四次](../../sections/walsh_cubic_boundary_triangle.tex) を分類し、[自己同値群](../../sections/walsh_cubic_boundary_group.tex) を決定した。 [三重点からの射影での留数](../../sections/walsh_cubic_residue.tex) は [位数四のBrauer群と向き](../../sections/walsh_cubic_residue_sign.tex) を与える。

[不適合な根](../../sections/walsh_cubic_smoothing.tex) と [節点を避ける部分](../../sections/walsh_cubic_smoothing_free.tex) を区別し、[判別式の重複度](../../sections/walsh_cubic_smoothing_contact.tex) を決めた。[全2304根の族の既約性](../../sections/walsh_cubic_smoothing_spin.tex) を使い、巡回型全体を [種数二の被覆のある圏の特殊化](../../sections/walsh_cubic_smoothing_categories.tex) で得る。 [三つのカスプ](../../sections/walsh_cubic_cusps.tex) と [適合性の正則関数](../../sections/walsh_cubic_cusps_function.tex) で退化を識別でき、[全てのファイバー](../../sections/walsh_cubic_cusps_fibres.tex) は被約既約である。

[全域で導来同値も一致](../../papers/walsh-equivalences.tex)。[相手は全十七成分](../../sections/derived_reflexive.tex)。

中心と滑らかな部分のBrauer類。[偏極K3と切断の取替え](../../papers/walsh-geometry.tex)で逆構成あり。[全位数で四束と二つの評価を格子から判定](../../sections/walsh_lattice_classification.tex)。[短い類の四つの障害](../../sections/walsh_short_classes.tex)を除く。

[非常に一般の四次K3で圏の個数を決定](../../sections/walsh_quartic_count.tex)。[二つの中間被覆](../../sections/walsh_quartic_incidence.tex)。一軸では[二つの線型系とBrauer類](../../sections/walsh_sextic_brauer.tex)、[一般の種数一曲線](../../sections/walsh_torsor_inverse.tex)も使える。特殊な周期での切断の重複。

### 楕円八次被覆型と二次式商

[有限大域次元の二次式商の全分類](../../sections/octad_all.tex) は反対階数8で E7、E6、D6、D5、D4 の五型。反転不変な二次中心元による商を取る。 [各被約商の集合から元の圏へ戻る十一型の表](../../sections/octad_summary.tex) では、一般の鉛筆で二類が戻るのは二束の差が四以上の偶数位数のときだけである。

[動く八点の吹き上げ](../../sections/octad_total.tex) では [反標準束の平方根の基底](../../sections/octad_total_base.tex) と [全域で射になる線織](../../sections/octad_total_ruling.tex) から鉛筆の底が戻る。 [次数一の平面の収縮](../../sections/octad_total_inverse.tex) と [グラフの復元](../../sections/octad_total_inverse_graph.tex) で、非被約の場合も [二つの抽象四次元多様体の非順序対が圏を分類する](../../sections/octad_total_inverse_category.tex)。 [反標準環](../../sections/octad_halphen_ring.tex) で二束の差の位数を読み、[反標準系が基点自由であることが Walsh との交叉](../../sections/octad_halphen_walsh.tex) に一致する。 [錐の母線に現れる種数一鉛筆](../../sections/octad_cone_pencil.tex) の [一般ファイバーの指数](../../sections/octad_cone_index.tex) はその位数である。

滑らかな曲線では [八本の母線の基本変換](../../sections/octad_switch.tex) で二束を交換できる。[同じ母線上の二点](../../sections/octad_switch_pairs.tex) には鏡映を補い、[線織の二重被覆で双有理に移る](../../sections/octad_switch_family.tex)。 [線織の交替は E₈ の根の平行移動](../../sections/octad_walk.tex) で、[有限位数では種数一鉛筆の一般ファイバー上の無限位数の平行移動](../../sections/octad_walk_base.tex) を与える。 [二百四十根の周期](../../sections/octad_roots.tex) で [可約ファイバー](../../sections/octad_roots_fibers.tex) と [有理点の群](../../sections/octad_roots_group.tex) を判定できる。 [反標準曲線付き有理曲面の周期の逆構成](../../sections/octad_chamber_period.tex) は法束が自明な場合も含む。 [補空間で二形式を積分する](../../sections/octad_residue.tex) と、法束の生成部分群で割った周期が直接得られる。 有限位数なら [指定ファイバー付きJacobi曲面が補空間の双正則同型類を分類する](../../sections/octad_jacobian_period.tex)。

[八点の像の吹き上げ](../../sections/octad_norm_image.tex) によって [位数九以上の各々で全ての有理楕円曲面と滑らかな一ファイバーを実現できる](../../sections/octad_norm_lift.tex)。 [線織を動かして得る有理曲面の組の集合が八点の圏を復元する](../../sections/octad_rulings_inverse.tex)。[一つの組の逆像の最良上界は百二十](../../sections/octad_rulings_count.tex)。 [開曲面の双正則同型類の集合だけを与えたときの全逆像](../../sections/octad_analytic_cover.tex) は巡回核の生成元と分離条件で決まる。

[線織と八点の二母数を同時に忘れた有理曲面の組の集合から三次元の圏を復元する](../../sections/octad_union_three.tex)。無限位数で一意、有限位数で高々八類。 有限位数で八枚の被覆が分解できなければ [開曲面の集合から八点の像の軌跡を復元し](../../sections/octad_projected_trace.tex)、[入射を正規化して巡回商を得る](../../sections/octad_projected_normal.tex)。 [三次元の圏を有限に復元し](../../sections/octad_basechange_inverse.tex)、[一般の鉛筆なら位数も判定できる](../../sections/octad_basechange_count.tex)。 [30節点四次三様体型との交叉から得る開曲面の集合の逆像は高々七類](../../sections/octad_even_bound.tex)。 [位数二、四、八で一、二、四類となる例](../../sections/octad_seven_intersection.tex) で上限に達する。

反対階数八の全曲線型で [吹き上げの四つの束が三次元の圏を有界導来圏の許容部分圏として実現する](../../sections/octad_ambient_four.tex)。 [例外因子と相対例外対が張る圏を三次元の圏と共通商に分解する](../../sections/octad_relative_inverse.tex)。 [各ファイバーでは非被約な長さ八の中心でも二次式商の有界導来圏を得る](../../sections/octad_glue_fiber.tex)。 [射影直線上の一つの代数](../../sections/octad_sheaf_equivalence.tex) が全体と各ファイバーを記述し、[特異ファイバーに制限するだけでは得られない対象](../../sections/octad_sheaf_special.tex) を区別する。

[Gale双対を射影直線上の変異として実現](../../sections/octad_rotation_equivalence.tex) し、二つの相対部分圏を同定した。 [共通商では対角イデアルの変換](../../sections/octad_spherical_diagonal.tex)、[三次元の圏では全標準対象の一歩の移動](../../sections/octad_spherical_helix.tex) になる。 [二つの圏を貼る関手は共通商への導来制限](../../sections/octad_joining_derived.tex) である。 [一点への導来制限も対応する二次式商への制限と一致する](../../sections/octad_specialize_functor.tex)。

八点の曲面では [整な四次曲線からの任意の導来同値は共通商の対象をコホモロジーの意味で保つ](../../sections/octad_section_transport.tex)。 [点の対応](../../sections/octad_phase_simple.tex) と [全体の一シフトによる共通商の心の復元](../../sections/octad_phase_uniform.tex) が従う。 [制限の行列式から周期全体を得る](../../sections/octad_torelli_period.tex) ので、[全ての位数で導来同値とアーベル圏同値の存在は同値](../../sections/octad_torelli_class.tex) である。 [個々の三角同値の完全性を分けるのは周期零の根](../../sections/octad_exact_criterion.tex) である。 [周期零の各単純根を平面か二次曲線へ移せる](../../sections/octad_radical_descent.tex)。 [曲線外の球面単純の全拡大グラフ](../../sections/octad_dynkin_graph.tex) と [実根の鏡映の実現](../../sections/octad_dynkin_action.tex) を得る。 [二次元の双対性による高次積の消去](../../sections/octad_traceform_formal.tex) を使える。 [曲線外の有限長圏は前射影代数と滑らかな点のブロック](../../sections/octad_localmodel_blocks.tex) に分かれ、[導来圏での直交部分](../../sections/octad_localmodel_derived.tex) も決まる。 [有限部分群を作用させた平面の原点で両方の型を実現できる](../../sections/octad_mckay_equivalence.tex)。 [反標準環の局所化の随伴次数環](../../sections/octad_open_grade.tex) と [中心上有限な場合の全ての完備局所環](../../sections/octad_open_complete.tex) を求める。 [有限位数の随伴次数の中心は商曲線の次数二の錐](../../sections/octad_symbol_cone.tex) である。 [中心元を全て持ち上げ、有限位数と中心上有限性が同値と分かる](../../sections/octad_filtered_finite.tex)。 [中心の射影化は二重平面](../../sections/octad_centralmodel.tex) であり、[その上の代数で曲面の圏を記述する](../../sections/octad_centralmodel_order.tex)。 [境界の節点の上では量子平面](../../sections/octad_border_node.tex) となり、[全有理二重点は境界から離れる](../../sections/octad_border_result.tex)。 [被約ノルムで整数係数の周期を比較する](../../sections/octad_reducednorm_pair.tex)。 [有理二重点と境界の節点を含め、反標準中心は八点の周期から作る二重平面に一致する](../../sections/octad_markedcenter_result.tex)。 [一般点の Brauer 類は境界だけで分岐し位数と指数が偏極差の位数となる](../../sections/octad_residual_index.tex)。 [中心の二重平面と関数体の一つの Brauer 類](../../sections/octad_brauerpair_class.tex) が有限位数の八点の圏そのものを分類する。

三次元に戻ると、[一つの関数体上の導来圏から整な八枚被覆と二束を復元できる](../../sections/octad_generic_recover.tex)。原始性と位数の仮定は要らない。 [関数体の指定を忘れた一般ファイバーと底上の相対部分圏](../../sections/octad_unlinear_theorem.tex) も同じ分類を与える。

可約でも、[対角と余法線列](../../sections/octad_conormal.tex) から [反標準切断を内在的に取り出せる](../../sections/octad_conormal_unique.tex)。 [両側加群の射](../../sections/octad_bimodule.tex) まで一意で、[制限の射複体と単位](../../sections/octad_bimodule_cone.tex) を復元する。 [乗法の障害](../../sections/octad_multiply.tex) は [全て負次数に落ちる](../../sections/octad_multiply_apply.tex)。 [曲線の完全複体への制限](../../sections/octad_perfect.tex) と [多重次数零の周期](../../sections/octad_perfect_period.tex) が導来圏から戻り、五つの型を区別する。

環状の曲線では [有界連接複体に延長](../../sections/octad_singularity.tex) し、[各節点の枝の階数差](../../sections/octad_singularity_branches.tex) を読む。 [自己同型の境界の行列式](../../sections/octad_orient.tex) が [一般化ヤコビ多様体の符号と節点の向き](../../sections/octad_orient_degree.tex) を結ぶ。 [多重次数の計量](../../sections/octad_signs.tex) で [三角形の向き](../../sections/octad_signs_triangle.tex) と [四角形の対辺](../../sections/octad_signs_square.tex) が判別できる。 したがって [全五型でアーベル圏同値と導来同値の存在が一致](../../sections/octad_entire.tex) し、[被約商の集合の逆像](../../sections/octad_entire_set.tex) も同じになる。

可約な曲線の一つの一般ファイバーでは [高さの保存](../../sections/octad_galheight.tex) から [ガロア同変な八点の対応](../../sections/octad_galheight_match.tex) が得られる。 [関数体上の偏極曲線と八点](../../sections/octad_galcurve.tex) が戻り、[定数でない平行移動](../../sections/octad_galcurve_degree.tex) は二枚の成分だけに残る。 環状では [二値が交互に並ぶ四角形](../../sections/octad_galcycle.tex) に限り [第二の候補](../../sections/octad_galcycle_inverse.tex) があり、[二類を実現](../../sections/octad_galcycle_sharp.tex) する。 加法型では [微分の和零条件](../../sections/octad_galadd.tex) で [高々三類](../../sections/octad_galadd_counts.tex)、[三重点の二類と四重点の三類](../../sections/octad_galadd_sharp.tex) が実現する。

底上の相対圏では [全体の完全複体の階数](../../sections/octad_totalrank.tex) が [一般点の数値作用を八点の置換に制限](../../sections/octad_totalrank_frame.tex) する。 [点の類の特殊化](../../sections/octad_totalpoint.tex) が [全成分に共通の符号または倍率](../../sections/octad_totalpoint_group.tex) を決める。 [枝の向き](../../sections/octad_totalglue.tex) を使うと [曲線の被覆全体](../../sections/octad_totalglue_curve.tex) が戻る。 [二束の比較](../../sections/octad_relclass.tex) を経て、[全被約型で相対圏と三次元の圏の同値類が一対一に対応](../../sections/octad_relclass_theorem.tex) する。

底を指定しない比較では [矢を含む四移動](../../sections/octad_serre.tex) と [貼合せの逆 Serre 関手](../../sections/octad_serre_glue.tex) を使う。 [二つの係数](../../sections/octad_abszero.tex) は [特異点でも消滅](../../sections/octad_abszero_reduced.tex) し、[冪零に作用する部分](../../sections/octad_abszero_thick.tex) に曲線上の対象が入る。 [射の圏での表示](../../sections/octad_abslift.tex) と [積の持上げ](../../sections/octad_abslift_product.tex) により [曲線外の商と四移動](../../sections/octad_abslift_open.tex) を回収する。 [商からの二重双対](../../sections/octad_hartogs.tex) と [一般点に残る射](../../sections/octad_hartogs_growth.tex) を使う。 [ただ一つの次数](../../sections/octad_hartogs_inverse.tex) から [十七成分で三次元の圏が戻る](../../sections/octad_hartogs_inverse_class.tex)。

[四次中心](../../sections/octad_abscenter.tex) と [切断の制限](../../sections/octad_abscenter_value.tex) により [非被約でも商が戻り](../../sections/octad_abscenter_open.tex)、[底を忘れた完全複体の圏と三次元の圏が一対一に対応](../../sections/octad_abscenter_class.tex) する。 [二次 Veronese 環](../../sections/octad_absbase.tex) から [各点の部分圏](../../sections/octad_absbase_support.tex) も定まる。 [一点を除いた商](../../sections/octad_abschart.tex) で [底の座標を合わせ](../../sections/octad_abschart_ratio.tex)、[全ファイバーのアフィン部分に同値を得る](../../sections/octad_abschart_fiber.tex)。

[高次の射の消滅](../../sections/octad_absfun.tex) から [商の復元の合成則](../../sections/octad_absfun_law.tex) を得る。 [二つの底の同型は一致](../../sections/octad_absaction.tex) し、[自己同値群の分裂商](../../sections/octad_absaction_group.tex) を通じて全ての二次式商が一斉に移る。

整な四次曲線では[二つの二次中心元を同時に戻し、八点が重なる商も含めて中心を復元する](../../sections/octad_fold_reduction.tex)。 有限位数 `m` の[重み付き二重被覆](../../sections/octad_threecenter.tex) と[指数 `2m` の可除代数](../../sections/octad_threecenter_division.tex) が三次元の無標識の圏から決まる。 [底変更後の一般点の指数](../../sections/octad_threefiber_index.tex) は八枚被覆に奇数枚の成分があれば `m`、他は `2m` となる。 [抽象多様体の反標準写像](../../sections/octad_fanopencil_canonical.tex) と[曲線の吹上げ](../../sections/octad_fanopencil_graph.tex) で鉛筆と全ての二重平面が戻る。 [反射的な格子で森田同値を延長](../../sections/octad_order_lattice.tex) できる。 [一般ファイバーの心を作り直し](../../sections/octad_fanoclass.tex)、[抽象 Fano 三次元多様体と関数体の一つの Brauer 類](../../sections/octad_fanoclass_result.tex) だけで、有限位数の整な反転の圏を分類する。 [曲線を吹き上げたとき初めて分岐因子が現れる](../../sections/octad_exceptional_result.tex)。 [八点の偶奇から三次元での位数と指数の一致](../../sections/octad_exponent_result.tex) を得る。 [単純分岐の八枚被覆なら全ての有限位数で中心が安定非有理](../../sections/octad_unramified_simple.tex) となる。 [不分岐 Brauer 群全体](../../sections/octad_picbrauer_result.tex) は位数二である。

滑らかな楕円曲線で [完全線型系からの中心の族](../../sections/octad_linear.tex) は、[固定した境界付き四次式の重み付き射影空間](../../sections/octad_linear_weights.tex) を支配する。 [次数と基点の排除](../../sections/octad_weighted.tex) により [八点の衝突を含む全ての中心の特異点を E7 周期で分類](../../sections/octad_weighted_limits.tex) できる。 [同種写像を置換群と Weyl 群で割る図式](../../sections/octad_abelian_quotient.tex) がこの有限射を与える。 [一般の鉛筆の全空間の節点](../../sections/octad_nodalcount_threefold.tex) は 18m−8 個である。 [三次の整係数コホモロジー](../../sections/octad_hthree_integral.tex) に二捩れと楕円曲線の一次コホモロジーが現れる。 [主偏極付き中間 Jacobi 多様体](../../sections/octad_jac_hodge.tex) と [例外因子への制限](../../sections/octad_jac_boundary.tex) がもとの楕円曲線と巡回同種写像を与える。

[二点の曲線と和の射から任意の楕円八枚被覆を復元](../../sections/octad_paircurve_recover.tex) できる。 従って [算術種数 21 の曲線と二つの次数 12 の射](../../sections/octad_twomaps_class.tex) だけで滑らかな楕円四次の全域を分類する。 [共通商は動く双接線と境界の交点](../../sections/octad_join_bitangent.tex) で、[有限位数での一般の中心の抽象同型類](../../sections/octad_join_recover.tex) を決める。 また [主偏極と巡回部分群で中心が、生成元で圏が戻る](../../sections/octad_prym_cyclic.tex)。 [モノドロミーが全対称群なら、中心だけで八枚被覆と巡回部分群と四次の束の剰余が戻る](../../sections/octad_bare_converse.tex)。 [同じ中心を持つ圏は巡回群の全生成元から得られる](../../sections/octad_baremult_generator.tex)。[全ての被約商が一致する二類の差は不分岐二捩れ](../../sections/octad_baremult_example.tex) である。

共通商の導来圏では [二つの Grothendieck 群](../../sections/octad_common.tex) から [非被約の九表示](../../sections/octad_common_models.tex) を絞れる。 [高次拡大の二周期性と捻り](../../sections/octad_growth.tex) から [二重成分の数による上限](../../sections/octad_growth_orthogonal.tex) が出る。 [四重直線上の成長次数](../../sections/octad_growth_vertex.tex) と [埋込み次元三の点](../../sections/octad_growth_vertex_modules.tex) により [非被約九型の導来復元](../../sections/octad_growth_vertex_table.tex) が得られる。 共通商の [有界導来圏は抽象曲線](../../sections/octad_common_inverse.tex)、[アーベル圏は偏極曲線](../../sections/octad_common_inverse_heart.tex) に対応する。後者だけが二成分の多重次数 (3,1) と (2,2) を区別する。 [一つの二次式商への包含](../../sections/octad_normal.tex) まで用いれば、[二束の差](../../sections/octad_normal_difference.tex) も完全複体の群に現れる。 [Picard 群上の代数性](../../sections/octad_normal_inverse.tex) により、[共通商の心とこの作用](../../sections/octad_normal_inverse_pair.tex) が非被約でも順序のない二束の組に対応する。 [行列因子分解の制限](../../sections/octad_restriction.tex) で [傾斜前の心と一つの因子](../../sections/octad_restriction_untilt.tex) も復元できる。 [二つのファイバーの四関手](../../sections/octad_diagram_three.tex) から二束と鉛筆を復元し、[図式の同型類の集合](../../sections/octad_diagram_unmarked.tex) が反対階数 8 の全域で元の圏を区別する。

[節点環の共通商の全単純対象](../../sections/octad_simple_complete.tex) は、動く直線束と各鎖の層の一移動で尽きる。 [半安定極限の組](../../sections/octad_chain.tex) は[一次拡大で区別できる](../../sections/octad_chain_ext.tex)。 二移動で割ると[Walsh の頂点逆像](../../sections/octad_vertex_cover.tex) が節点も含めて戻る。 滑らかな場合、[Walsh 側の中心の二次変分は二重被覆の反不変な切断の平方](../../sections/octad_smoothing_square.tex) になる。 [交叉の法方向と楕円曲線のもう一つの鉛筆](../../sections/octad_normaltwist_normal.tex) が一対一に対応する。 [交叉の吹上げ上の二重被覆](../../sections/octad_twonew_blowup.tex) は [三十節点のうち二つの極限](../../sections/octad_twonew_thirty.tex) を与える。 [一軸の二方向を二つの束で区別](../../sections/octad_axispair_zero.tex) し、[節点の合流の四方向と比較](../../sections/octad_axispair_quadric.tex) できる。 [四単純のモノドロミーは Klein の四元群](../../sections/octad_nodegerm_pair.tex) で [二つの単純楕円特異点](../../sections/octad_nodegerm_stein.tex) が現れる。 [四枚の被覆の芽から二束を復元](../../sections/octad_germrecover_elliptic.tex) し、[接錐の楕円四次上に一鉛筆を加えて圏を分類](../../sections/octad_germrecover_pencil.tex) する。

三十節点の解消は [二成分の半安定退化](../../sections/octad_semistable_components.tex) を持ち、[二罫線の被覆](../../sections/octad_semistable_quadric.tex) は単純の被覆と一致する。 [両成分の三次格子の比較](../../sections/octad_sides_lattices.tex) では [補集合の四捩れ](../../sections/octad_sides_complements.tex) が残る。 [近傍での生成元は反転側で偶数倍だけが不分岐](../../sections/octad_plumbing_class.tex) となる。 [A3 への合流にも同時小解消](../../sections/octad_collision.tex) を使い [中心と生成元による分類](../../sections/octad_collision_classes.tex) を延ばす。 [共通商は種数一のスタック曲線の連接層](../../sections/octad_stack_curve.tex) で、[導来同値では節点の位数の和だけが残る](../../sections/octad_stack_torelli.tex)。

[加法型を含む三成分までの評価変換](../../sections/octad_contract_heart.tex) で、整曲線と (3,1) は通常の心に戻り、残りは一成分の傾斜になる。 [縮約で生じる加法型のスタック曲線](../../sections/octad_perverse_stack.tex) は、尖点または接点の上で二枝の符号商を用いる。

[偶 Clifford 代数による心の一様な表示](../../sections/octad_clifford.tex) は非被約な九型も含む。[全単純対象の次元](../../sections/octad_clifford_fibres.tex) は二次形式の階数だけで読める。 [四枝加法型と非被約二型は根スタックの平方零拡大](../../sections/octad_ribbon_cone.tex) になり、[頂点の像は根スタック上の束](../../sections/octad_ribbon_vertex.tex) である。 [四枝の複比から全単純を復元](../../sections/octad_cross_conic.tex) し、三つの衝突で[相補的な二枝の拡大](../../sections/octad_cross_limit.tex) を得る。 [全ての円錐で二移動は単純を固定し、平方零方向に微分で作用する](../../sections/octad_shear_action.tex)。

[捻れたスタック曲線による共通商](../../sections/octad_spin_global.tex) と[一般階数二の四重直線の捻れた同変圏](../../sections/octad_spin_double.tex) で非被約も被覆する。 [捻りが不可欠なのは滑らかな点が一つもない五型](../../sections/octad_twist_necessity.tex) である。[被約商の集合が一元になる鉛筆](../../sections/octad_all_constant.tex) では [四角形の複比](../../sections/octad_all_vertices.tex) が三次元の圏に残る。

[五点と四点の分岐](../../sections/octad_trace_curve.tex) は三角形と四角形で偏極の差が有限位数のとき、また三重点で、重根を許した二重被覆を与える。 三成分では [次数四の del Pezzo 曲面と節点付きの反標準曲線](../../sections/octad_quartic_branch.tex) を使い、三角形でだけ節点の一枝を取る。 四直線では [三角形付きの正規三次曲面](../../sections/octad_fricke_classes.tex) が四角形の有限位数と四重点を分類し、四角形でだけ三角形の一辺を取る。 [二次曲線が二直線に分かれる極限](../../sections/octad_edge_limit.tex) では、一枝の指定がどの辺を与えるかまで決まる。

[四重点の四つの判別式](../../sections/octad_star.tex) の像は放物線または直線である。 [非可算個の商を共有する条件](../../sections/octad_star_fibres_inverse.tex) から [一般値一、有限最大三と一母数族](../../sections/octad_star_fibres_count.tex) が得られる。

[四角形での四つの有理関数](../../sections/octad_square.tex) と [可算群による曲線の比較](../../sections/octad_square_orbit.tex) で、非可算個の商を共有する条件が分かる。 [全逆像](../../sections/octad_square_inverse_maps.tex) は [高々三母数](../../sections/octad_square_inverse_bound.tex) で、この上限に達する集合は二束の差を固定すると一つである。 [種数十七での一般値](../../sections/octad_square_general_count.tex) は二束の差が四以上の偶数位数のときのみ二で、他は一である。

[環状の全五型](../../sections/octad_cycle.tex) に共通する [分岐値からの復元](../../sections/octad_cycle_cover.tex) では、残る自由度を標的の被覆と節点の像に分けられる。 [各型での最大値](../../sections/octad_cycle_fibres.tex) は点の分配が 8、6+2、4+4、4+2+2、2+2+2+2 の順に 0、1、1、2、3。[三項式での達成](../../sections/octad_cycle_fibres_attain.tex) は二束の差の位数を問わない。 [三角形で最大となる三つの集合](../../sections/octad_cycle_extreme.tex) と [割線上の二点で無限個の圏が戻る条件](../../sections/octad_cycle_extreme_secant.tex) も分かる。

[加法群の場合の平均と中心](../../sections/octad_tangent.tex) が、[接線で一類、三重点で一類または二類](../../sections/octad_tangent_residue.tex) という差を与える。

環の三角形と割線で、[種数 145 と 2881 の固定点数](../../sections/octad_cycle_mark.tex) から [一般の鉛筆と残る二捩れ](../../sections/octad_cycle_mark_inverse.tex) が戻る。

[二頂点の二次中心](../../sections/reflection_bicenter.tex) は [偏極が一致する極限](../../sections/reflection_bicenter_clifford.tex) と [四重直線の持上げ](../../sections/reflection_bicenter_lift.tex) を用いると全鉛筆で反転不変である。 中心上有限な標準折り畳み全般に対し、[因子類群の制約](../../sections/reflection_center_curves.tex) と [中心が支配する曲線の有理性](../../sections/reflection_center_curves_rational.tex) を得る。 [中心の関数体](../../sections/reflection_center_base.tex) の中で [反転鉛筆の底が相対代数閉](../../sections/reflection_center_base_pencil.tex) になる。 [被約ノルムの等分](../../sections/reflection_norm.tex) を [冪零方向](../../sections/reflection_norm_nilpotent.tex) に持ち上げると [偏極の差の位数の二倍](../../sections/reflection_norm_degree.tex) が一般点の有限次数を割る。

[二次曲線の和](../../sections/reflection_conic_pair.tex) では [必須の二壁](../../sections/reflection_conic_pair_walls.tex) があり、[二点ずつの四点変換](../../sections/reflection_conic_pair_move.tex) と [D6の周期](../../sections/reflection_conic_pair_roots.tex) を使う。 [符号付き座標](../../sections/reflection_conic_descent.tex) で [閉路](../../sections/reflection_conic_descent_path.tex) と [片側の値が零の場合](../../sections/reflection_conic_descent_zero.tex) を調べ、[位数二、三、四以外の軌道](../../sections/reflection_conic_descent_orbit.tex) を決定した。 [双対格子](../../sections/reflection_conic_period.tex) と [最小の持上げ](../../sections/reflection_conic_period_minimal.tex) により [D6周期で無標識の圏を分類](../../sections/reflection_conic_period_classes.tex) できる。

[閉路](../../sections/reflection_conic_obstructions.tex) と [位数四の一座標](../../sections/reflection_conic_obstructions_four.tex) で [残る三つの等長写像](../../sections/reflection_conic_obstructions_moves.tex) を求め、[変換の終点の分離](../../sections/reflection_conic_obstructions_target.tex) を示した。 [射影の鉛筆](../../sections/reflection_conic_exchange.tex) と [八方向の特殊化](../../sections/reflection_conic_exchange_special.tex) から [二鏡映の積](../../sections/reflection_conic_exchange_double.tex) と [二点の同時移動](../../sections/reflection_conic_exchange_two.tex) を圏同値で実現した。 [平面射影](../../sections/reflection_conic_triangle.tex) と [核の二次曲線](../../sections/reflection_conic_triangle_kernel.tex) から [三角形の八方向](../../sections/reflection_conic_triangle_frame.tex) を得て [最後の逆評価](../../sections/reflection_conic_triangle_inverse.tex) を示した。 [全位数の一対一対応](../../sections/reflection_conic_classes.tex) のうち有限位数は [重複度の条件](../../sections/reflection_conic_classes_six.tex) を満たす [三つの標点付きの算術種数二の被覆](../../sections/reflection_conic_classes_curve.tex) で分類される。 無限位数では [二つの推移群](../../sections/reflection_conic_images.tex) と [二つの次数の比](../../sections/reflection_conic_images_ratio.tex) から [各成分での平行移動](../../sections/reflection_conic_images_compare.tex) まで戻る。 二次曲線が接する場合は [四点の平均](../../sections/reflection_conic_tangent.tex) を用いて [三次元の圏を一意に復元](../../sections/reflection_conic_tangent_unique.tex) できる。 [二節点](../../sections/reflection_conic_nodes.tex) では [六係数](../../sections/reflection_conic_nodes_normal.tex) から [商の圏の集合が同じ一母数の反例](../../sections/reflection_conic_nodes_family.tex) を得る。 [無限遠](../../sections/reflection_conic_shapes.tex) を比べると六係数の像を固定した場合の例外は [双曲線](../../sections/reflection_conic_shapes_hyperbola.tex) と [一つの次数だけの直線](../../sections/reflection_conic_shapes_line.tex) に限られる。 [有限位数](../../sections/reflection_conic_inverse.tex) と [無限位数](../../sections/reflection_conic_inverse_infinite.tex) の被約商の集合からの [三次元の圏の逆像の次元は高々一](../../sections/reflection_conic_inverse_bound.tex) である。 [十二の単純分岐](../../sections/reflection_conic_hurwitz.tex) では [四点の比](../../sections/reflection_conic_hurwitz_ratio.tex) から [種数1153、577、385](../../sections/reflection_conic_hurwitz_general.tex) に絞られ、[周期曲線を保つ平行移動](../../sections/reflection_conic_hurwitz_translation.tex) は自明である。 [鏡映の固定点](../../sections/reflection_conic_mirror.tex) で [二組の混合](../../sections/reflection_conic_mirror_compare.tex) を排除し、[二捩れと双曲線の交換で高々四類](../../sections/reflection_conic_mirror_twist.tex) を得る。 [自己同型](../../sections/reflection_conic_counts.tex) と [双曲線の行列](../../sections/reflection_conic_counts_matrix.tex) から [一般値一と最大二、四以上の偶数なら一般値二と最大四](../../sections/reflection_conic_counts_maximum.tex) を得る。

[ねじれ三次と割線](../../sections/reflection_secant_curve.tex) の六点と二点では [四点変換](../../sections/reflection_secant_curve_shift.tex) で二成分の次数が入れ替わり、[多重次数の直交補](../../sections/reflection_secant_curve_mark.tex) に周期が残る。 [三次曲面の E6](../../sections/reflection_secant_lattice.tex) で [持上げ](../../sections/reflection_secant_lattice_period.tex) と [降下の不等式](../../sections/reflection_secant_lattice_walls.tex) を得る。 [割線上で零の鉛筆](../../sections/reflection_secant_exchange.tex) を使い [二点の同時移動](../../sections/reflection_secant_exchange_heart.tex) と [その数値作用](../../sections/reflection_secant_exchange_direction.tex) を実現した。 [十一の例外の制限](../../sections/reflection_secant_classes.tex) と [二点移動の降下](../../sections/reflection_secant_classes_descent.tex) で [全位数の E6 周期による往復](../../sections/reflection_secant_classes_inverse.tex) が成立する。 有限位数では [反標準曲線](../../sections/reflection_secant_cubic.tex) と [三次曲面の接平面](../../sections/reflection_secant_cubic_model.tex) を使い [六点と二点の分離](../../sections/reflection_secant_cubic_lift.tex) を判定する。 [三十六通りの選択](../../sections/reflection_secant_types.tex) を消去し、[正規三次曲面と滑らかな一点の分類](../../sections/reflection_secant_types_cubic.tex) を特異点の型だけで判定できる。

[二次曲線と二直線、四直線](../../sections/octad_split.tex) では [多重次数零の周期](../../sections/octad_split_roots.tex) が D5 と D4 に制限される。 [分裂する二次曲線の交換](../../sections/octad_split_move.tex) でも [周期を追える](../../sections/octad_split_move_period.tex)。 [短縮を妨げる三つの場合](../../sections/octad_split_short.tex) では [二対を同時に動かす](../../sections/octad_split_short_pairs.tex)。 [六点への射影](../../sections/octad_split_double.tex) と [二段の特殊化](../../sections/octad_split_double_limit.tex) で [無標識の心の同値](../../sections/octad_split_double_heart.tex) が得られる。 [交点の向き](../../sections/octad_five.tex) と [双対格子](../../sections/octad_five_lift.tex) を合わせて [三成分の全周期での一対一対応](../../sections/octad_five_class.tex) を得る。 [四角形の対辺と三対性](../../sections/octad_four.tex) により [四直線の無標識の分類](../../sections/octad_four_class.tex) が決まる。

無限位数でも [離散な部分群](../../sections/reflection_discrete_periods.tex) では [原始類付きの平面切断](../../sections/reflection_discrete_periods_models.tex) を用いて [分岐四次または三次曲面から往復](../../sections/reflection_discrete_periods_inverse.tex) できる。 二次曲線の対での [楕円二重被覆](../../sections/reflection_discrete_prym.tex) と六点は [種数四の超楕円曲線](../../sections/reflection_discrete_prym_cover.tex) と [主偏極付き Prym の分解](../../sections/reflection_discrete_prym_split.tex) を与える。 その一般のファイバーは [二十四平面で分岐する二重被覆の商](../../sections/reflection_prym_grid.tex) で、[線織の吹上げ](../../sections/reflection_prym_grid_lines.tex) から [標準因子](../../sections/reflection_prym_grid_cover.tex) が分かる。 [線型系](../../sections/reflection_prym_volume.tex) と [二捩れの跡](../../sections/reflection_prym_volume_trace.tex) から [標準体積 90、幾何種数 14 の一般型の三次元多様体](../../sections/reflection_prym_volume_forms.tex) を得る。 [標準写像](../../sections/reflection_prym_canonical.tex) は [有理な像](../../sections/reflection_prym_canonical_rational.tex) に二対一で、[二重標準写像](../../sections/reflection_prym_canonical_double.tex) は圏を分離する。

無限位数では [反標準曲線のある有理曲面](../../sections/reflection_rational_boundary.tex) を使う。[収縮](../../sections/reflection_rational_boundary_contraction.tex) と [境界の平行移動](../../sections/reflection_rational_boundary_abel.tex) により [平面模型との比較](../../sections/reflection_rational_boundary_rigidity.tex) ができる。 [E8 の平行移動](../../sections/reflection_rational_boundary_lattice.tex) と [境界の標準化](../../sections/reflection_rational_boundary_lattice_basis.tex) で [全ての周期を実現](../../sections/reflection_rational_boundary_lattice_plane.tex) する。 [双対格子の平行移動](../../sections/reflection_rational_boundary_period.tex) と [境界の作用](../../sections/reflection_rational_boundary_period_boundary.tex) により [有理曲面の無標識の周期](../../sections/reflection_rational_boundary_period_surface.tex) を得る。 [整な特異四次](../../sections/reflection_rational_boundary_octads_two.tex) では反標準因子が二成分の曲面、[割線](../../sections/reflection_rational_boundary_octads_three.tex) では三成分の曲面を用い、三角形なら [各辺での反転](../../sections/reflection_rational_boundary_octads.tex) による二曲面の順序を忘れる。 滑らかな四次と二次曲線の対では [境界外の一連結成分](../../sections/reflection_surface_root.tex) を選び、[一根の直交補](../../sections/reflection_surface_root_lattice.tex) を通じて [圏への全射](../../sections/reflection_surface_root_extension.tex) を得る。 [重なる二点](../../sections/reflection_surface_lifts.tex) と第三点を動かして [一つの圏に対応する全ての曲面](../../sections/reflection_surface_lifts_fiber.tex) を取り、[最大八、四、二の有限集合](../../sections/reflection_surface_lifts_inverse.tex) に対応させる。 整な四次では [推移性による平均](../../sections/reflection_surface_sets.tex) と [境界外の曲線](../../sections/reflection_surface_sets_curve.tex) により [印を持たない有理曲面の任意の非可算部分から三次元の圏が復元](../../sections/reflection_surface_sets_inverse.tex) できる。 滑らかな四次では [鉛筆の対称性](../../sections/reflection_surface_deck.tex) で [一商の曲面数](../../sections/reflection_surface_deck_action.tex) が決まり、[八、四、二が全て実現](../../sections/reflection_surface_deck_examples.tex) する。

[整な種数一曲線上での有限位数の復元](../../sections/reflection_octad_all.tex) は八点の周期像を有限写像で引き戻す。[推移群の固定点](../../sections/reflection_octad_all_infinite.tex) により、[無限位数では任意の非可算部分から一意に復元](../../sections/reflection_octad_all_unique.tex) できる。分解する鉛筆や節点・尖点を許す。[四点二組の例](../../sections/reflection_octad_maximum.tex) を含め、滑らかな曲線で [全被約商を共有する類の最大数](../../sections/reflection_octad_maximum_table.tex) は無限位数で一、位数二で四、奇数で三、四以上の偶数で八となる。

[全域で二種の幾何と全単射](../../papers/reflection.tex)。[特異層全体は偏極曲面で復元](../../sections/reflection_enriques_unique.tex)。[二偏極の埋込みと七点の圏](../../sections/plane_cayley_reye.tex)。[全域での切断の入射](../../sections/plane_cayley_degenerate_fibre.tex)。[平方を持つ六次元の部分では一般に八つの七点の圏](../../sections/plane_cayley_critical_group.tex)。[非定数な鉛筆の全てで七点側へ移れる](../../sections/reflection_pencil_stationary_image.tex)。[楕円曲線と六点](../../sections/reflection_square_cubic_six.tex) から [非正規曲面の貼合せ](../../sections/reflection_square_cubic_normalization.tex) を復元。[三次曲面の根の制限](../../sections/reflection_square_roots.tex) と [偏極を忘れた曲面](../../sections/reflection_square_roots_forget.tex) で分類。像は [反標準因子](../../sections/reflection_square_roots_divisor.tex)。[転置が二重六を交換](../../sections/reflection_square_pencil_symmetric.tex)。

種数一の完全交叉、順序なし二束と鉛筆。反対階数6では偏極次数10、滑らかな場合は[Enriques曲面と平方十の数値類](../../sections/reflection_reye_inverse.tex)。[固定した曲面の全ファイバー](../../sections/reflection_reye_fibers.tex) は被覆のPicard数11で非空なら[13,056類](../../sections/reflection_reye_count.tex)。[十四の直線配置](../../sections/reflection_reye_table.tex) を全て実現。[十本で偏極を忘れた曲面から三次曲面を復元](../../sections/reflection_reye_cubic.tex)。[変形でSegre三次多様体の十節点](../../sections/reflection_reye_segre.tex)。[二つの三角形なら種数2曲線と偶シータ標数](../../sections/reflection_triangles_curve.tex) から [六点で直接構成](../../sections/reflection_triangles_identity.tex)。[Picard数17のJacobi多様体のKummer曲面で十六の圏](../../sections/reflection_jacobian_sixteen.tex)。[Hessianの周期での判定](../../sections/reflection_jacobian_period.tex)。[種数2曲線とペンタッドで特殊点まで復元](../../sections/reflection_pentads_cubic.tex)。[判別式5の実乗法と接触二次曲線](../../sections/reflection_humbert_conics.tex)。[最大三つを二曲線で除外](../../sections/reflection_humbert_pairs.tex)、[曲線ごとに1、3、4、5、6類](../../sections/reflection_humbert_counts.tex)。[正二十面体群と種数3曲線から二つの特異型を復元](../../sections/reflection_icosahedron_octics.tex)。[行列式四次の全像と一意性](../../sections/reflection_quartic_image.tex)。[正規で三重点のない場合の46型](../../sections/reflection_chain_lattices.tex)と[巡回被覆](../../sections/reflection_chain_covers.tex)。三重と五重の二曲線は[同じ二次同種写像](../../sections/reflection_fricke_isogenies.tex)で対応し、[楕円曲面上で偏極を交換](../../sections/reflection_fibers_exchange.tex)。[種数2の安定曲線族の分岐値から復元](../../sections/reflection_pentagon_moduli.tex)。[二次錐の対と安定束](../../sections/reflection_ruled_limit.tex)が純平方との交叉に現れる。

反対階数6では[留数が二捩れを復元](../../sections/derived_quaternion.tex)。[全導来自己同値群](../../sections/clifford_kernel_action.tex)に孤立した二平面ごとの自由群。[反対階数8の八点の圏の集合](../../sections/reflection_octad_inverse.tex)から[整曲線で分解不能な全鉛筆を復元](../../sections/reflection_seven_lift.tex)し、[高々二類](../../sections/reflection_seven_inverse.tex)に絞る。[最小の原始群では j=1792](../../sections/reflection_seven_minimal.tex)。[全ての原始群で母数の商を復元](../../sections/reflection_pencil_line.tex)。[四点二組の階数六で高々四類](../../sections/reflection_quartet_bound.tex)。[階数三の二型を根系で区別](../../sections/reflection_three_match.tex)。[二次同種写像を経る場合は高々二類](../../sections/reflection_isogeny_inverse.tex)。[反転で二組を交換する場合の全候補](../../sections/reflection_lifted_inverse.tex)。[任意の楕円曲線での四類](../../sections/reflection_lifted_examples_four.tex)。[二つの残余対による全被約ファイバーの比較](../../sections/reflection_residual_compare.tex)。[種数五の曲線のPrymと五つの楕円因子](../../sections/reflection_residual_curve_prym.tex)。[二束の差を固定して全被約商が同じ四類または二類](../../sections/reflection_residual_all_classes.tex)。[階数三の全位数での最大数](../../sections/reflection_residual_wall_table.tex)。[階数一と二の鉛筆と標識](../../sections/reflection_low_moduli.tex)。[階数一の六つの印と被約商の圏の集合](../../sections/reflection_six_marks_complete.tex)。[同種写像の交換と各集合の個数](../../sections/reflection_six_fibers_even.tex)。[階数二の四枚被覆と核の復元](../../sections/reflection_pair_cover_match.tex)。[定数根と対合の取り替え](../../sections/reflection_pair_period_compare.tex)。[Kummer平面と五十六の重み](../../sections/reflection_pair_kummer_plane.tex)。[平面像の次数と四回転](../../sections/reflection_pair_image_gaussian.tex)。[階数二での全被約商の一致と鋭い上限](../../sections/reflection_pair_sharp_count.tex)。[四対の全置換と符号での復元と三対性](../../sections/reflection_triality_inverse.tex)。[共役二点を持つ平面三次曲線と二捩れから圏を構成](../../sections/reflection_triality_trigonal.tex)。[母数の三次、六次の商](../../sections/reflection_triality_lifts.tex)。[三捩れを同定した二楕円曲線から複比で鉛筆を作る](../../sections/reflection_triality_crossratio.tex)。[一節点で種数二、Hessian、Cayleyanから圏を復元](../../sections/reflection_cayley_categories.tex)。

#### 楕円鉛筆と七つの被覆

[反転の楕円鉛筆](../../sections/product_weak_fano_reflection.tex) では一定の主偏極付き中間 Jacobi 多様体と [動く一点](../../sections/product_weak_fano_reflection_inverse.tex) で無標識の圏が戻る。
[四つの二捩れ点](../../sections/product_weak_fano_enriques.tex) は同じ曲線を含む四枚の Enriques 曲面の標準束の制限である。
それらが生成する [七つの非自明な被覆](../../sections/product_weak_fano_weyl.tex) は型 D₈ の根直線のモノドロミーを持つ。
七つの Prym 部分と二点の曲線の直交補の [同時変動](../../sections/product_weak_fano_signed_group.tex) は八つのシンプレクティック群の直積になる。
[中間被覆から鉛筆が戻る](../../sections/product_weak_fano_torelli_inverse.tex)。
非常に一般なら一点を指定した中間 Jacobi 多様体から主偏極を忘れてよい。

#### 十節点と有理楕円曲面

反対階数 6 の被約有限の全域では [直線を含む鉛筆の抽象曲面](../../sections/product_weak_fano_congruence_inverse.tex) から圏が戻る。
一節点を選べば [共通の接触二次曲線と二本の平面三次](../../sections/product_weak_fano_contact_inverse.tex) だけで分類できる。
[三次の鉛筆の二重底変換](../../sections/product_weak_fano_halves.tex) が標準 K3 被覆になる。
滑らかな判別三次と半ファイバーは [双対な二次同種写像](../../sections/product_weak_fano_dual.tex) で結ばれる。
六接点が異なる範囲で [偶シータ標数と六つの値](../../sections/product_weak_fano_six.tex) が分類を与え、[一節点を選んだ母数](../../sections/product_weak_fano_six_rational.tex) は有理である。

#### 偏極を忘れる写像と Weyl 群

Picard 数 11 では [高さ 4 の切断](../../sections/product_weak_fano_mordell_translation.tex) が Enriques 対合を与える。
[有理楕円曲面と二分岐値、九切断](../../sections/product_weak_fano_split_inverse.tex) だけで圏と一節点が決まる。
一つの商曲面上で [136 の種数一束に各 960 個の圏](../../sections/product_weak_fano_nine_count.tex) が現れる。
[偶な二次細分の基本系](../../sections/product_weak_fano_azygetic.tex) が圏を与える。
[平面の二次変換](../../sections/product_weak_fano_cremona.tex) を三回以内行えば任意の二圏を結べる。
[忘却の Galois 閉包](../../sections/product_weak_fano_galois.tex) の群は有限体上の八次元シンプレクティック群である。

### 二捩れ点付き楕円四次型の七層

[種数三の超楕円曲線と八次因子の分解](../../sections/negative_octic.tex) は商上の標点も含め楕円域全体を与える。[既約な因子の正規化](../../sections/negative_octic_divisor.tex) と[一般の六圏の二面体群](../../sections/negative_octic_six.tex) を計算した。 [奇標数の Prym 内の楕円曲線](../../sections/negative_octic_prym_character.tex) で因子を判定し、[二つの偶標数](../../sections/negative_octic_prym_theta.tex) を加えて圏を復元する。

[二偏極が異なる圏から七次の Humbert 曲線へ](../../sections/negative_humbert_polarization.tex) 全射があり、一般のファイバーは[二つの次数四の del Pezzo 曲面の開部分](../../sections/negative_humbert_fibers.tex) である。 [五楕円曲線の積から次数 32 の同種写像](../../sections/negative_humbert_glue_kernel.tex) があり、[六圏を三つの七次の圏に送る](../../sections/negative_humbert_glue_prym.tex)。

[七次の十五の指定](../../sections/negative_theta_kernel.tex) は、同種写像の核で四因子を使う元と対応する。 五点を補助データに入れず、[有効な偶シータ標数の差として二度現れる二捩れ](../../sections/negative_lifts_septic.tex) を指定してもよい。 [異なる二つの二次同種写像の非順序対を同時の双対化まで取る](../../sections/negative_modular_dual.tex) ことにも等しい。 [対応する被覆の Prym に二曲線が二本ずつ入り、四つの印が重なる](../../sections/negative_cycle_isogeny.tex)。 [二つの偏極曲面の共通部分](../../sections/negative_fourfold_kernel.tex) は位数四で、二軸と二対角線の交点が対応する。 [主偏極だけからの復元](../../sections/negative_torelli_prym.tex) では、[八本または十本の楕円部分群](../../sections/negative_torelli.tex) の直交関係と交点を使う。

[一度現れる差の Prym](../../sections/negative_complement_prym.tex) は対角にあり、[四点の複比で決まる](../../sections/negative_complement.tex)。 [分割付き四点は主偏極から戻る](../../sections/negative_diagonal_fiber.tex) が、五点目を動かせる。 [二点の衝突での Prym の極限](../../sections/negative_collision_prym.tex) は、交換子の辺なら他の三点上のグラフと合流後の配置だけで決まる。 [三十一被覆の像の次元は 2、1、0](../../sections/negative_complete_table.tex) であり、定数値は [四回転で固定される印の主偏極商](../../sections/negative_complete_limit.tex) である。

[安定な五極全域](../../sections/negative_cusps_surface.tex) はモジュラー曲線 X₀(2) の相異なる二点の非順序対を同時の双対化で割る。二組の重複は二つの尖点であり、一つの重複なら [印付き正規化成分](../../sections/negative_cusps_mark.tex) が圏を決める。 [半アーベル Prym とアーベル商の主偏極](../../sections/negative_semiabelian_inverse.tex) だけでも全域を復元する。一つの尖点で [拡大類は二捩れの印を保持する](../../sections/negative_semiabelian_class.tex)。 [負の二偏極の一致は二つの尖点が重なる点の吹き上げ](../../sections/negative_exceptional_blowup.tex) に現れる。[境界で極を取り替える](../../sections/negative_exceptional_boundary.tex) と一重複の七次の圏に対応する。 [滑らかな場合は元の楕円曲線に非零二捩れと偏極差を付けるだけ](../../sections/negative_universal_point.tex) で七次の圏が決まり、[二つの曲面の合流](../../sections/negative_universal_fibers.tex) も判定できる。

[滑らかな楕円四次の層](../../sections/negative_elliptic_configuration.tex) は整な安定種数2曲線と分解、商直線の一点。[滑らかな種数2曲線での二捩れと偶シータ標数](../../sections/negative_elliptic_prym.tex) からPrymの二次商として楕円四次を復元。[共鳴点上の全圏](../../sections/negative_resonant_forms.tex) は因子と二形式。[近傍の開部分](../../sections/negative_kummer.tex) は有標楕円曲線二組と反復留数。[四角形と六直線](../../sections/negative_diagonals.tex) は対角線への延長。[滑らかな二次曲面の上](../../sections/negative_contact_surface.tex) は二葉層付き弱del Pezzo。[接する二次曲線と二重曲線](../../sections/negative_tangent_clusters.tex) は接方向の二点。[二角形と整節点](../../sections/negative_five_points.tex) は接点型まで含めて五点と二次因子、二つの楕円商を持つ種数2曲線。[安定多角形](../../sections/negative_polygon_harmonic.tex) は位数4の自己同型を持つ楕円曲線の三点。判別式4のK3が二重に覆う。

七つの層で往復。[種数二で反転の三重被覆と五つの共通点](../../sections/reflection_cayley_negative.tex)。[良還元側の閉包](../../sections/negative_elliptic_torelli.tex) の抽象同型類からも有標楕円曲線を復元。[二つのPrymが固定された曲線族](../../sections/negative_prym_pencil.tex) で二つの有標楕円曲線が交換し、モノドロミーは三型。[Enriques曲面と種数二の元](../../sections/negative_enriques_categories.tex) と印で楕円域を分類。[同じ曲線の二つの偶標数で反転と接続](../../sections/reflection_triangles_negative.tex)。[抽象曲面](../../sections/negative_enriques_torelli.tex) から二つの有標曲線を復元。[安定対](../../sections/negative_stable_grid_categories.tex)で二点の衝突まで組分けを保って復元。[三点ずつの分離での尖点](../../sections/negative_split_pair_low.tex)を[四直線の二重平面に置き換え](../../sections/negative_split_tail_high.tex)、安定六点曲線を復元。[Segre三次の四つの小解消](../../sections/negative_segre_model_weights.tex)で係数の壁を記述。[三対のトーリックな商](../../sections/negative_segre_toric_equation.tex)と[二つの割当ての同一視](../../sections/negative_segre_toric_branch.tex)。[二本の線束で圏の印を射影模型へ延長](../../sections/negative_marked_bundle_space.tex)。[良い還元のAS延長](../../sections/negative_marked_reduction_open.tex)を印で判定。[周期一の二重被覆](../../sections/negative_period_cover_normal.tex)と[周期を保つ良い還元の全閉代表](../../sections/negative_period_cover_limits.tex)、[二尖点での商直線の印の制約](../../sections/negative_cusp_position_pencil.tex)、[Kummer 直線への忘却射の全域](../../sections/negative_kummer_pencil_graph.tex)、[四つの曲面ファイバーと次数二の二重平面](../../sections/negative_kummer_fibers.tex)、[標準被覆と平坦化](../../sections/negative_kummer_flattening.tex)、[多角形から追加二点への逆写像](../../sections/negative_cusp_marks.tex)、[全域の曲面族](../../sections/negative_cusp_family_graph.tex) と [二つの比による AS 延長](../../sections/negative_cusp_family_arcs.tex)、[七層の周期一の閉代表の全閉包](../../sections/negative_period_divisors_closure.tex)、[二次同種な積の種数五 Kummer 曲面による楕円域の全単射](../../sections/negative_incidence_k3_recovery.tex)、[例外の二重平面での種数一の構造と安定多角形の K3](../../sections/negative_incidence_torsor_fibers.tex)、[自己同型群が固定する一つの非零二捩れ Brauer 類](../../sections/negative_incidence_brauer_lattice.tex)、[多角形の K3 への捻った導来同値](../../sections/negative_incidence_transform_global.tex)、[三つの抽象曲面と Kummer 性](../../sections/negative_incidence_transform_surfaces.tex)。

### 双楕円七次曲線型と二次同種写像

[正準割線曲面と一点](../../sections/septic_secant_category.tex) で全 AS 域を分類できる。
[割線からの復元](../../sections/septic_secant_recovery.tex) は直線成分や冪零構造を持つ曲線に対しても有効であり、族の同型も決める。
種数五の安定な標準完全交叉のモジュライは [安定曲面のモジュライの開部分](../../sections/septic_secant_moduli.tex) となる。
その普遍曲面の中で [許容点を持つ部分](../../sections/septic_polar_locus.tex) は滑らかな五次元のスタックである。

滑らかな楕円商と偏極を固定する。二捩れを一つ選ぶと、[分岐切断の閉包](../../sections/septic_branch_join.tex) は次数 8 の四次元多様体になる。
三方向の閉包は [Atiyah 束の射影化で正規化される曲面](../../sections/septic_branch_atiyah.tex) を共有する。
[平方の切断の楕円曲線](../../sections/septic_branch_squares.tex) を分けると、他の分岐が合流しても二方向の単純な印から三角形が戻る。

同じ圏を記述する別の曲面もある。楕円商が滑らかなら [二捩れの貼合せから被覆を復元](../../sections/septic_torsion_surface.tex) でき、
分岐の合流まで [正準次数 176 の曲面と一点](../../sections/septic_marked_category.tex) が圏を決める。
標準曲線が安定なら、楕円商が輪の場合を含め [対称積の全同型](../../sections/septic_symmetry_full.tex) と
[一点付き対称積による分類](../../sections/septic_symmetry_category.tex) がある。

[種数一曲線、二捩れと切断](../../sections/septic_elliptic_inverse.tex)で全域を復元。[Sklyanin型と楕円八次被覆型の共通部分への全射](../../sections/septic_elliptic_inverse.tex) は分岐のデータを忘れて異なる圏を作る。七次自身が交わる相手は [調和六直線型のみ](../../sections/component_nerve.tex) である。[二次同種写像の先の束](../../sections/septic_elliptic_fiber.tex)と[五つの輪、Bellとの交点](../../sections/septic_elliptic_cycles.tex)が現れる。

[滑らかな曲線の像を正規化](../../sections/septic_normalization.tex)し、[全ての枝数](../../sections/septic_humbert.tex)を決定。[特異な安定曲線](../../sections/septic_stable_fibers.tex) では一、二、三、四、六類。[三角形と二次曲線](../../sections/septic_stable_conic.tex) は商が二直線のときも有効。[正規化と印](../../sections/septic_branches.tex) を整な安定曲線で全て復元。[超楕円種数三の極限](../../sections/septic_branches_three.tex) と [Prymの全シンプレクティック群](../../sections/septic_branches_prym.tex)。[偏極Prymと一般型曲面](../../sections/septic_prym_category.tex) でも滑らかな範囲で往復。[次数八で判定](../../sections/septic_prym_degree.tex)。[六分岐と型 (1,1,2) の基底曲線](../../sections/septic_six_theta_inverse.tex)。[一節点の拡大類と印付き半アーベル多様体](../../sections/septic_node_extension_category.tex)。[二節点の正規化と型 (1,2) の鉛筆](../../sections/septic_two_pencil_inverse.tex)。[四切断を持つKummer楕円曲面](../../sections/septic_two_kummer_surface.tex)。[四角形とFricke対合](../../sections/septic_two_split_moduli.tex)。[四本の切断を持つ楕円K3曲面と二節点の圏の一対一対応](../../sections/septic_two_reverse_category.tex)。[切断の高さと印の候補](../../sections/septic_two_sections_quotient.tex)。[貼合せを与える長さ二のスキーム](../../sections/septic_two_gluing_length.tex)。[二解の交換と超楕円の例外](../../sections/septic_two_sheets_generic.tex)。[一般の双対Prym上の九被覆と十八類](../../sections/septic_two_degree_count.tex)。[拡大類の曲線と十二対の双接線](../../sections/septic_two_bitangents_plane.tex)。[二節点の半アーベル多様体の逆像](../../sections/septic_two_halves.tex)と[七つの複比](../../sections/septic_two_halves_ratio.tex)。[一般の十八類を拡大類で区別](../../sections/septic_two_torelli_inverse.tex)。[二組の三点で偏極曲面](../../sections/septic_two_triples_surface.tex)、[さらに一点で四分岐被覆](../../sections/septic_two_triples_cover.tex)。[三対の交換](../../sections/septic_two_grid.tex)と[九枚のモノドロミー](../../sections/septic_two_grid_monodromy.tex)。[双対は二組を交換](../../sections/septic_two_duality_swap.tex)。[貼合せの交換と楕円曲線の平方のKummer曲面](../../sections/septic_two_gluing_class_kummer.tex)。[独立な九交換と十八類のモノドロミー](../../sections/septic_two_monodromy_group.tex)。[偏極自己同型群と反交換する対合](../../sections/septic_two_symmetry_kernel.tex)。[粗モジュライと自己双対の二成分](../../sections/septic_two_self_dual_locus.tex)。三節点では[相補楕円曲線の二捩れ点](../../sections/septic_three_complement_dual.tex)と[拡大類の逆像](../../sections/septic_three_complement_inverse.tex)。[三節点の貼合せを与える平面の二次式](../../sections/septic_three_gluing_family.tex)。[巡回四次同種写像と反転商](../../sections/septic_three_isogeny_quotient.tex)。[全許容範囲は三点を除いた射影直線](../../sections/septic_three_line_open.tex)。[三つの拡大類による一般の復元](../../sections/septic_three_torelli_inverse.tex)。[三節点全体で例外は有限](../../sections/septic_three_embedding_finite.tex)。[符号付き被覆は種数37](../../sections/septic_three_signed_branch.tex)、[合流時は21](../../sections/septic_three_signed_special.tex)。[同種写像による符号付き曲線の剛性](../../sections/septic_three_rigidity_curve.tex)。[基底を忘れた同種類から非常に一般の圏を復元](../../sections/septic_three_unmarked_isogenous.tex)、[多様体と自己準同型環](../../sections/septic_three_unmarked_variety.tex)、[実際に区別できない二圏](../../sections/septic_three_unmarked_exception.tex)。[種数七の族の節点](../../sections/septic_bigonal_marks.tex) でも印を指定。[八点の複比の軌跡](../../sections/crossratio_categories.tex) から復元。[半反標準系の鉛筆と二次錐](../../sections/interpolation_branch.tex) で平方根を判定。[八点の分裂する葉](../../sections/pointed_octad.tex) から [平面七点の圏の反標準曲線](../../sections/pointed_seven.tex) による記述を得る。

[八点と十二点の鉛筆](../../sections/interpolation_even.tex) の基底から特異点をたどり、[七次と中央の楕円曲線を復元](../../sections/interpolation_branch.tex) する。十二点では三次偏極の二乗を四つの錐で指定する。[配置空間上の大域Poisson構造](../../sections/pointed_elliptic.tex) は滑らかな範囲で有標楕円曲線と非零正則微分を記録する。[零スキーム、Casimir関数と一次項](../../sections/pointed_casimir.tex) から [両成分での圏の復元](../../sections/pointed_categories.tex) ができる。中央では [五次の楕円曲線のChow形式と六次元のPoisson多様体](../../sections/pencil_central.tex) でも分類できる。

### S(2,3) と L(1,1,1,1) の交叉における実乗法

型 (1,2) の偏極の [自己双対性](../../sections/septic_two_real.tex) を [周期の固定領域](../../sections/septic_two_real_dimension.tex) で調べると、[二次元成分は二の平方根による実乗法](../../sections/septic_two_real_criterion.tex) で特徴付けられる。

[実乗法の符号対](../../sections/septic_two_realmark.tex) が正規化の点を定める。[主偏極への変換](../../sections/septic_two_realmark_principal.tex) で [相異なる七点の対数型の圏](../../sections/septic_two_realmark_log.tex) を分類できる。

[実乗法格子](../../sections/septic_two_realbase.tex) を使うと [対角線の像](../../sections/septic_two_realbase_model.tex) を除いた [対称Hilbertモジュラー曲面](../../sections/septic_two_realbase_period.tex) が現れる。

[積主偏極は二次同種写像](../../sections/septic_two_realcurve.tex) で尽くされる。[三点組の対合による像](../../sections/septic_two_realcurve_orbit.tex) により、[実乗法を持つ種数二曲線と楕円曲線の場合](../../sections/septic_two_realcurve_theta.tex) を区別できる。

[Richelot対応の三対](../../sections/septic_two_richelot.tex) と [微分への作用](../../sections/septic_two_richelot_forms.tex) により、[双対の各対を戻す射影対合](../../sections/septic_two_richelot_mark.tex) が実乗法の印を表す。

[二次式の直交基底](../../sections/septic_two_frame.tex) と [三つの比](../../sections/septic_two_frame_values.tex) を使うと、順序付きの空間は [射影平面の四直線の補集合](../../sections/septic_two_frame_moduli.tex) となる。

[七点からの三つの比](../../sections/septic_two_labels.tex) と [二捩れによる番号の対応](../../sections/septic_two_labels_map.tex) を使い、[種数二曲線を直接復元できる](../../sections/septic_two_labels_rigid.tex)。

[分岐に直線を含む場合](../../sections/septic_two_four.tex) のうち三点が商で相異なるものは [位数四の自己同型を持つ種数二曲線](../../sections/septic_two_four_group.tex) と対応し、[四直線ではBolza曲線](../../sections/septic_two_four_bolza.tex) を得る。

[第三成分との交叉](../../sections/septic_two_bielliptic.tex) では [六分岐点の模型](../../sections/septic_two_bielliptic_model.tex) から [二次同種写像で結ばれる二つの楕円商](../../sections/septic_two_bielliptic_map.tex) が得られる。

[二捩れ点の貼り合わせ](../../sections/septic_two_join.tex) と [交叉の母数](../../sections/septic_two_join_smooth.tex) から、[貼り合わせの変更が二圏を交換する](../../sections/septic_two_join_exchange.tex) ことが積主偏極の例外を含めて従う。

[実乗法の反交換子](../../sections/septic_two_angles.tex) は [三対の共通辺](../../sections/septic_two_angles_pairs.tex) を検出し、[複数の圏に必要な四元数整環](../../sections/septic_two_angles_order.tex) を定める。

[四元数整環の主偏極](../../sections/septic_two_order.tex) で [自己準同型環を決定](../../sections/septic_two_order_end.tex) し、[同じ種数二曲線を共有する二圏と三圏](../../sections/septic_two_order_count.tex) を構成できる。

[四圏の内積表](../../sections/septic_two_bound.tex) と [四元数環の作用](../../sections/septic_two_bound_ring.tex) を用いると [判別式四十四の場合](../../sections/septic_two_bound_reduce.tex) が残る。

[格子の四つの符号対](../../sections/septic_two_maximum.tex) と [偏極自己同型群](../../sections/septic_two_maximum_group.tex) を求め、[最大値四の実現](../../sections/septic_two_maximum_model.tex) を得る。

[全自己準同型環](../../sections/septic_two_unique.tex) と [二つのイデアル類](../../sections/septic_two_unique_ideal.tex) から [最大値を取る種数二曲線の一意性](../../sections/septic_two_unique_curve.tex) が従う。

[四捩れで貼った自己積](../../sections/septic_two_minimal.tex) に [最小次数の楕円商が四つ](../../sections/septic_two_minimal_maps.tex) 現れ、[四圏を区別する](../../sections/septic_two_minimal_four.tex)。

## 全域の比較と逆構成

反転からの八点の二次式商では [特異四次ごとの実現条件](../../sections/octad_branch_types_result.tex) を得た。位数二と四の例外では二つの二次曲線が与える二捩れが印を制限する。

反転の被約二次式商で周期が有限なら [平面四次、直線、巡回同種写像](../../sections/octad_del_pezzo_mark.tex) で圏を復元する。滑らかな分岐四次では平面七点型と同じ次数二のdel Pezzo曲面が現れ、[両方の印のモノドロミーは直積](../../sections/octad_del_pezzo_line.tex) となる。

反転の反対階数8の被約二次式商は、整な四次曲線では[全ての非零周期で八点の圏を分類](../../sections/octad_triangle_period.tex)できる。位数三での [三角形の変換](../../sections/octad_triangle.tex) は、二つの三点軌道を保ち、一点を周期だけ移す。

楕円八次被覆型の被約二次式商で、整な四次曲線の八点を[二点同時に移動](../../sections/octad_coupled.tex)できる。[位数六の全周期](../../sections/octad_coupled_period.tex)でも圏を分類し、二束を三周期ずらした二つの鉛筆が全被約ファイバーで同値な商を与える。[二組の同時移動](../../sections/octad_double.tex) と [平面三次の二次曲線](../../sections/octad_double_conic.tex) により [位数二と四](../../sections/octad_double_walls.tex) でも八点を全分類する。

[反転の反対階数6](../../sections/reflection_fivefold_category.tex) の全域は、滑らかな四次元二次曲面上に楕円四次の族を持つ有理五次元多様体で分類できる。[射影直線束の二分法](../../sections/reflection_fivefold_bundles.tex) が一軸の四次元モデルと反転の五次元モデルの滑らかな切断を区別する。[判別四次とGauss写像の平方根](../../sections/reflection_gauss_inverse.tex) なら三重点や二重曲線でも同じ条件で復元できる。[楕円四次の族の j 不変量の極](../../sections/reflection_line_j_inverse.tex) は判別四次を決め、三次錐と平面の場合にだけ非零二捩れの印が要る。[特異繊維の被約軌跡](../../sections/reflection_line_reduced_inverse.tex) に替えても、極の重複度と周囲の二次曲面まで復元できる。[二次曲線の選択](../../sections/reflection_family_components_mark.tex) で例外の印と純平方の被覆を幾何的に読む。[十節点配置の上の圏](../../sections/reflection_ten_conics_fibers.tex) は十四配置中十一で一意、二配置で一次元、一配置で四次元。

[一軸の圏と有理四次元多様体の導来同値類](../../sections/walsh_fourfold_category.tex) は一対一に対応する。一般繊維の次数三のPicard曲線への交換は、特異繊維を含む [大域的な核](../../sections/walsh_fourfold_glue.tex) で実現できる。[導来同値な滑らかな射影多様体](../../sections/walsh_partners_number.tex) は最小周期2で一つ、4で二つ。[一般に後者](../../sections/walsh_partners_general.tex) となる。

一軸の二つの有理四次元モデルで [滑らかな八次曲線族の同値](../../sections/walsh_relative_smooth.tex) と [全ての繊維での相対Extの比較](../../sections/walsh_relative_algebra.tex) が成り立つ。[高次合成の比較](../../sections/walsh_higher_local.tex) は二頂点のHochschild群の消滅で延びる。

[二族の平面三次曲線を持つ十六次曲面](../../sections/walsh_linkage_inverse.tex) の一組から一軸の圏を復元できる。型 (1,8) のアーベル曲面が正規化。二本の楕円八次は [一次関係](../../sections/walsh_linkage_syzygy.tex) で互いの次数三のPicard曲線になる。

[一般繊維だけによる一軸の分類](../../sections/walsh_torsor_inverse.tex) では、二つの縮約を持つモデルが存在するという条件の下で、射影三空間の関数体上の種数一曲線から出発できる。[次数三のPicard曲線への交換](../../sections/walsh_torsor_dual.tex) を許す。

一軸では四次K3曲面上の種数三・次数六の [二つの線型系が中心の二枚](../../sections/walsh_sextic_vertices.tex) であり、[普遍直線束の障害が中心のBrauer類](../../sections/walsh_sextic_brauer.tex) を与える。[位数四](../../sections/walsh_sextic_torsor.tex) は特異な中心を含めて成立する。

一軸の圏は [二次曲面に偶接触する四次の射](../../sections/walsh_contact_inverse.tex) で分類できる。一般の極大平面の逆像が連結で、楕円八次の定める直線が分岐超平面による切り口に一致することを要する。[四分岐点から中心を復元](../../sections/walsh_contact_global.tex) し、[次数二十四の判別式](../../sections/walsh_contact_discriminant.tex) で全ての特異な零曲線を検出。

[30節点四次三様体型での軸の個数](../../sections/walsh_norm_axes.tex) は、中心の一次切断の積に関係がなければ零、階数五の二次関係なら一、階数三なら二。最後が楕円八次被覆型との交叉。一軸では [矢の行列式からの射影](../../sections/walsh_norm_rank.tex) が全域で二重になり、その分岐は中心の底の双対である。

四切断の束の[二平面から中心への射影](../../sections/walsh_projection_degree.tex)は、滑らかなPicard数2の四次曲面を一枚持つとき二重被覆である。二枚の交換は非退化交代形式による直交補である。

WalshのPicard格子 U(2) の二重被覆では、[二平面付きの束と二つの対合](../../sections/walsh_octic_flags.tex)で切断付きの圏を分類できる。[四対象の積](../../sections/walsh_octic_arrows.tex)により一軸で反対階数10となり、切断を忘れる操作は二平面を忘れることに対応する。

[四次のGrassmann写像の二成分](../../sections/axis_maps_components.tex)に[同じ二回乗法](../../sections/axis_maps_categories.tex)を施す。次元44の側でWalshの一軸、次元48の側で反転の階数6を尽くす。後者では[直交する二形式](../../sections/axis_maps_null.tex)の選択を忘れる。

Walshで対称軸が一つの全域を[四切断で生成される階数2の束](../../sections/axis_quartic_categories.tex)で分類する。行列式 O(4) と全切断が四次元という条件から[二つの電荷4のインスタントン](../../sections/axis_quartic.tex)が得られる。対称軸があって反対階数9のAS点は存在しない。

Walshの二重被覆でPicard格子が U(2) なら、[同じ超越Hodge格子を持つ二つの四次曲面](../../sections/walsh_eight_four.tex)と対応する。[次数八の楕円鉛筆を選ぶと罫線と持上げを復元](../../sections/walsh_eight_inverse.tex)でき、[一つの二重被覆から得られる対の数](../../sections/walsh_eight_number.tex)は自己同型群の位数で三種類になる。

Walsh の滑らかな埋込み四次で反対窓と一致する切断は [平面を固定する対合と次数二の del Pezzo 曲面](../../sections/walsh_plane_involution.tex) から生じる族が [最大の十二次元](../../sections/walsh_plane_involution_dimension.tex) を与える。[二つの平面四次を交換する対応](../../sections/walsh_plane_duality.tex) は反不変格子の形式を二倍し、[巡回四重被覆の六次元族](../../sections/walsh_plane_duality_cyclic.tex) で自分に戻る。[不動曲線の双接線](../../sections/walsh_plane_bitangents_line.tex) を選んで [平面七点の七十二の選択](../../sections/walsh_plane_bitangents_seven.tex) を得る。両側の [二つの Weyl 群は独立](../../sections/walsh_plane_bitangents_monodromy.tex)。[相手側の直線束のノルム](../../sections/walsh_plane_norm_order.tex) で Brauer 像の位数を決め、[二次曲線と直線を交換](../../sections/walsh_plane_norm_lines.tex) する。双接線ごとの適合性を [六つの平方](../../sections/walsh_plane_walls.tex) に帰着し、[接触因子での全ての印](../../sections/walsh_plane_walls_count.tex) を決めた。捻りが消える [無限個の既約因子](../../sections/walsh_plane_divisors_period.tex) と、印が失われる [六因子](../../sections/walsh_plane_divisors_image.tex) を区別する。Picard 数九で [一つの捻りの上の全ての印が失われる](../../sections/walsh_plane_admitted.tex) のは三因子に限る。交換先の最小奇数次数で [二つと十六の線型系](../../sections/walsh_plane_odd_curves.tex) を区別し、[八つの平面と二十八本の辺](../../sections/walsh_plane_odd.tex) を得た。Picard 数九で [交換した K3 間の二次有理写像](../../sections/walsh_plane_nikulin_map.tex) の存在を判定し、偶八本から元の K3 を回収した。[写像の同値類](../../sections/walsh_plane_quotients.tex) を決め、同じ二曲面で二つの非同値な写像を構成した。交叉では [二つの Brauer 群の核](../../sections/walsh_plane_kernels.tex) を両側のノルムで記述し、[同時に位数が下がる双接線のパターン](../../sections/walsh_plane_kernels_dense.tex) を全て実現した。[交換先の階数二球面束](../../sections/walsh_plane_spherical.tex) が七点の例外束と双接線を与える。直線対への分裂で [二つの拡大](../../sections/walsh_plane_spherical_split.tex) が現れる。[法四による特殊化](../../sections/walsh_plane_specialization.tex) で、指定した二つの印の位数を最小 Picard 数で同時に実現できる。

Walsh の正規切断では [二つの巡回群の同定](../../sections/walsh_period_character_cuts.tex) を印とすると偏極と捻りが戻る。[Picard 数一では超越格子だけで相手を二つの符号に限定](../../sections/walsh_period_character_partners.tex) し、非常に一般の四次曲面を固定すると中心まで復元する。

Walshの[正規切断の周期空間](../../sections/walsh_period_image.tex)では、向きと[基底を忘れた部分格子](../../sections/walsh_period_recovery.tex)から例外鎖があっても復元する。向きを忘れるときの[三つの分岐因子のうち一つだけが許容点を持ち](../../sections/walsh_period_branch.tex)、そこでは[二次曲面の二重被覆と被覆対合](../../sections/walsh_period_orbits.tex)が得られる。

WalshのPicard数1の切断は[向き付きの捻られたMukai格子](../../sections/walsh_mukai_torelli.tex)から偏極とBrauer類を復元できる。[四つの軌道と巡回順序](../../sections/walsh_mukai_cycle.tex)が起点を忘れた四束の位置を与える。[球面捻りの積](../../sections/walsh_mukai_twists.tex)は正規な適合切断の最小解消でも成立する。

四極の六分岐の[次数一の曲面と例外曲線](../../sections/reflection_sextic_categories.tex)で三枚被覆を選ぶ。E₈ の[四十組の六角形から次数九の同種写像](../../sections/reflection_sextic_pairing.tex)を得る。[合流を一つ選んで三次曲面に縮約](../../sections/reflection_sextic_cubic.tex)し、[変曲接線、節点での接線または直線成分](../../sections/reflection_sextic_lines.tex)から復元する。

反転の四極から[三分割の平面三次と直線上の二点](../../sections/reflection_resolvent_flag.tex)を復元する。三つの非零二捩れが三枠。[六つの分岐値から一般に720類](../../sections/reflection_resolvent_degree.tex)。[全モノドロミー](../../sections/reflection_hurwitz_result.tex)は四十組の六直線を独立に置換し、二捩れの三つの印には非分裂拡大が作用する。[負の五点への対応](../../sections/reflection_resolvent_negative.tex)のファイバーは一つの母数を除きKummer曲面と双有理。

反転の四つの不動点が同じ値に写る階数四では、[楕円曲線と井草四次の印](../../sections/reflection_poles_mark.tex)から復元する。奇数位数で印を忘れると[一類か三類](../../sections/reflection_poles_one.tex)。[種数二曲線のペンタッドと十本の直線](../../sections/reflection_poles_curve.tex)で反対階数六と結び、境界は標識付き楕円曲線二本または一本。

反転の四対で偶数符号なら[三つの八枚被覆から高々三類](../../sections/reflection_spin_categories.tex)。不動点の像が二点で[共通の直線への二重被覆が違う二類](../../sections/reflection_spin_second.tex)は二次同種写像で結び付く。

反転の八点の圏からの復元では、滑らかな楕円曲線で変動の階数六なら [四枚の被覆と二次写像を高々四類まで復元](../../sections/reflection_quartet_twist.tex) できる。[全被約ファイバーの圏の集合が一致する四類](../../sections/reflection_quartet_equal.tex) もある。階数四で [四対の同じ枠を使う照合](../../sections/reflection_frame_translation.tex) は、[共通の二次写像の先での対合の取替え](../../sections/reflection_frame_translation_exchange.tex) まで復元できる。[二次写像は一意](../../sections/reflection_frame_involutions.tex) で、[四つの非同値な圏](../../sections/reflection_frame_involutions_example.tex) が全被約商を共有する場合がある。[同時反転](../../sections/reflection_frame_central.tex) と [平行移動の制限](../../sections/reflection_frame_central_translations.tex) から、[異なる枠の照合](../../sections/reflection_frame_central_triality.tex) には束の座標自身が奇数位数でなければならない。[四対の全候補](../../sections/reflection_frame_all.tex) は直線の第四対称積で判定でき、[全被約商が一致する最大数](../../sections/reflection_frame_all_sets.tex) は束の位数により一、二、三、四となる。

種数十一の因子の一般の曲線を固定した [七次への補完](../../sections/product_septic_monodromy.tex) は既約六次元。二方向と比を一般に指定すると十二の楕円曲線が決まり、各々で [二重被覆の分岐切断が二次曲線を動く](../../sections/product_septic_branch.tex)。

七次と平面七点が共有する種数十一の因子は [四点と三次曲線による表示で有理](../../sections/product_rationality.tex)。そのHessianから [反転の一節点の三対性に属する九つの圏](../../sections/product_reflection.tex) を構成する。うち三つは楕円曲線上の三角形で、[G₂ のWeyl群で割った三次元の底](../../sections/product_weyl.tex) を与える。

任意の滑らかな平面五次曲線で [三倍シータ系の素因子](../../sections/product_theta.tex) の一般点から [鉛筆を復元](../../sections/product_jacobian.tex) できる。シータとの交わりは二点の和の差全体。[二周期の鉛筆からの復元](../../sections/product_restriction.tex) によって、平面五次曲線上の線型系から二次曲線と二つの自己写像を読む。因子の一般の曲線を固定して得る平面七点の圏の像は [四次元で有理](../../sections/product_separation.tex)。そのうち [三次曲面鉛筆型にも入る十五点](../../sections/product_fifteen.tex) は異なる圏を与え、全対称群で動く。

七次と平面七点が共有する曲線の因子には [二つの次数五の自己写像と四次式](../../sections/product_conic.tex) による双有理表示がある。[二周期の十組](../../sections/product_cycles.tex) が平面切断とCoble曲面の十節点になり、[その鉛筆](../../sections/product_quintic.tex) が種数六の平面五次曲線を与える。

[残余系を忘れる写像の比較表](../../sections/product_dimensions.tex) は、各成分の一般の圏一つを固定して切断を動かす場合の表である。K3の像は全て18次元で稠密、曲線の像は純平方、中央、Walsh、反転、負、反対型の二つで25次元で稠密。七次は [二つの平面を同定する24次元の因子](../../sections/product_plane_condition.tex) に稠密で、平面七点の一般の圏と [同じ曲線を持たせられる](../../sections/product_common.tex)。

可換では [三点の和で二つの種数六曲線を交換](../../sections/product_triples.tex) し、[Jacobi多様体の二捩れ点の商の同型](../../sections/product_quotient.tex) を得る。[一方にノルムでない次数十の因子](../../sections/product_norms.tex) を置くと正規な反対階数六の圏と、他方の曲線をその偏極曲面上に載せる指定が戻る。

[二つの被約点と二本のAbel曲線](../../sections/product_complete_series.tex) はPicard群の制限なしに全ての滑らかな切断で成り立つ。[次数六の鉛筆](../../sections/product_pencils.tex) は一般の五切断で二十本、可換なら種数六の一曲線になる。

[Wahl写像による延長](../../sections/product_extension.tex) で種数十一の標準曲線から全ての非常に豊富なK3延長とその周囲の積を復元する。[曲線の異なる残余対](../../sections/product_residual.tex) と [曲面の二偏極](../../sections/product_ulrich.tex) は非常に豊富なら数値から完全交叉になる。残余系を保って二束の順序を忘れると [積の転置](../../sections/product_rulings.tex) が加わる。

全行に共通する同型の検査には[階数六の安定束と隣接相手](../../sections/steiner_incidence.tex)が使える。第二コホモロジーから隣接相手を求め、二つの対合の合成による同一視を行う。射影三空間を固定すると[安定束のモジュライ](../../sections/steiner_moduli.tex)の中で[隣接関係が正則な対合のグラフ](../../sections/steiner_involution.tex)をなす。反転の反対階数6でのみ[傾き安定性が破れる](../../sections/steiner_stability.tex)。

全行の全AS点で、[二つの四次偏極を持つ滑らかなK3と種数十一の曲線](../../sections/product_k3.tex)が得られる。残余の線型系を付けた[入射の族の同型](../../sections/product_links.tex)で比較できる。[曲線の像](../../sections/product_nodes.tex)は種数六への二重被覆、滑らかな埋込み、十節点を持つ曲線の正規化のいずれかである。二重平面では[十節点が共線になるかで圏を区別](../../sections/product_coble_nodes.tex)し、[Coble曲面の鉛筆と接超平面から圏を復元](../../sections/product_coble_inverse.tex)する。可換の圏と反転の反対階数六では[交換による二つの線型系](../../sections/product_reye.tex)がこれらの圏を結ぶ。

[安定束と同値の群oid](../../sections/geometric_stack.tex)では起点の移動を整数で保つ。四移動を忘れてから整数に戻す障害は各成分の非空開部分で位数4であり、点の慣性に制限した位数は最小周期を $p$ として $4/p$ である。[切断の族](../../sections/geometric_families.tex)では滑らかな曲線やK3を使った特殊化が必要十分になる。[九成分を周回する閉路](../../sections/geometric_monodromy.tex)は起点移動とは独立に被覆に作用する。

[全十七成分の導来比較](../../sections/derived_all_components.tex)と [体上の形式の四対象](../../sections/affine_tilting.tex)、[捻りを含む導来分類](../../sections/affine_derived_forms.tex)でも同じ表を使う。有界導来圏の共変な複素線型三角同値から、[一般点での階数](../../sections/derived_generic_rank.tex)を保つ次数を選び、[二重双対](../../sections/derived_bidual.tex)で標準列を復元する。[負方向の切断数](../../sections/derived_negative_sections.tex)の上界には[曲線の二つの心](../../sections/derived_curve_sections.tex)も使う。

さらに、導来同値はシフトを合わせると[有限個の周期的な単純対象を除いた全コホモロジー](../../sections/derived_finite_support.tex)で、得られたアーベル圏同値と自然に一致する。[同値関手の合成](../../sections/derived_functorial.tex)と両立し、[数値作用](../../sections/derived_lattice.tex)には点の類を何倍加えるかという整数が残る。[長さ一の点](../../sections/derived_rigid_points.tex)では被約な孤立点がちょうど球面対象を与え、一つでもあればこの整数は任意になる。動く点の間の拡大も同じ四位置の解消で計算できる。[一軌道に支えられた自己同値](../../sections/derived_orbit_twist.tex)は、反復拡大のLoewy長が有界なら無限巡回群をなし、非有界なら恒等だけである。

[一点での反復拡大](../../sections/point_completion.tex)による別の入口がある。三次元の第一自己拡大で全ての平方が零になる点があることは [S(2,3) への所属](../../sections/point_plane_seven.tex)に必要十分である。その一点から七点を得る。分岐が [Klein 四次](../../sections/point_klein.tex)なら圏は四類になる。対数型の非可換閉代表の上では [拡大の積](../../sections/point_quantum.tex)で四面の輸送や二重直線の貼合せを読める。
