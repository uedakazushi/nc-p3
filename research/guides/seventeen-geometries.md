# 17成分の圏と古典幾何

[GEOM-015](../results/tasks.json) の成分別の見取り図である。
[成分表](../../sections/global_as_orbits.tex) の順に、複素数上の全AS点で
構造層・シフト・例外列を指定しない共変線型アーベル圏同値を考える。
添字付き同型の被覆と判定は17成分で得られている。表の次元は一般の有理商の次元で、
零でも境界の類数が一とは限らない。[全域の周期](../../sections/all_component_periods.tex)、
[交叉](../../sections/component_nerve.tex) と [標準対象の復元](../../sections/intrinsic_category.tex) を併用する。
[全域の両側Noether性と整域性](../../sections/category_domains.tex) により、全行で圏同値は起点を忘れた添字保持同型に一致する。
従って周期1の行では添字保持類そのものが戻る。各成分の所属と交叉も圏から決まる。
圏の欄で「全域」は幾何点に関する証明がある範囲を指す。査読や独立監査は含意しない。
候補や作業稿はその旨を記した。座標の一致だけで幾何からの逆構成を済ませない。

全行に共通する同型の検査には[階数六の安定束と隣接相手](../../sections/steiner_incidence.tex)が使える。第二コホモロジーから隣接相手を求め、二つの対合の合成による同一視を行う。射影三空間を固定すると[安定束のモジュライ](../../sections/steiner_moduli.tex)の中で[隣接関係が正則な対合のグラフ](../../sections/steiner_involution.tex)をなす。反転の反対階数6でのみ[傾き安定性が破れる](../../sections/steiner_stability.tex)。

全行の全AS点で、[二つの四次偏極を持つ滑らかなK3と種数十一の曲線](../../sections/product_k3.tex)が得られる。残余の線型系を付けた[入射の族の同型](../../sections/product_links.tex)で比較できる。[曲線の像](../../sections/product_nodes.tex)は種数六への二重被覆、滑らかな埋込み、十節点を持つ曲線の正規化のいずれかである。二重平面では[十節点が共線になるかで圏を区別](../../sections/product_coble_nodes.tex)し、[Coble曲面の鉛筆と接超平面から圏を復元](../../sections/product_coble_inverse.tex)する。可換の圏と反転の反対階数六では[交換による二つの線型系](../../sections/product_reye.tex)がこれらの圏を結ぶ。

| 成分 | 次元・添字付き分類の手掛かり | 圏の到達点 | 幾何データと残る本質的な問題 | 価値・優先度 |
|---|---|---|---|---|
| L(1,1,1,1) | 3、量子閉軌道と対数型の退化 | 周期1。[二偏極](../../sections/quantum_picard.tex)と[長さ四と平面のデータ](../../sections/log_four_scheme.tex)で全域を復元 | 四面体の辺の乗法的輸送と二重直線の一次の貼合せ。可換類に流入するときは双対空間の長さ四と汎関数、平面七点では完全四辺形。両側を結ぶ族の幾何には余地 | 中。全域で往復。二次曲面との交叉を比較できる |
| L(1,1,2) | 3、三係数の量子壁とその閉包 | 周期1。[二次錐](../../sections/ore_cone.tex)、[共鳴の二次因子](../../sections/ore_cone_boundary.tex)、[全域での往復](../../sections/ore_ruled_incidence.tex) | 動く切断と自己同型。四点から楕円曲線と非零二捩れ点を復元。可換類上では[冪零場の商と相対接線](../../sections/ore_ruled.tex)。[平面七点と調和な対合](../../sections/plane_harmonic.tex)から[楕円曲線と四捩れ](../../sections/plane_harmonic_elliptic.tex)を復元 | 中。純平方と例外の各三類は切断と場で区別 |
| R(2,2) 純平方 | 2、安定域と量子・可換の二境界型 | [全域で添字保持類と一致](../../papers/elliptic-equivalences.tex)。[完全交叉と一般Jacobi多様体で全域](../../sections/square_picard.tex) | 種数一の偏極曲線と非零点、または平面と直線、空の指定。商の弧を固定して量子側の五類、可換側の十七類に退化。族での自然性に余地 | 中。反転との交叉が二捩れで読める |
| R(1,3) 中央 | 7、[巡回三次と中心一次拡大](../../sections/all_component_periods.tex) | 周期1。[全域の圏と八交叉](../../sections/cubic_boundary.tex) | 三重曲線と切断と随伴形式、二次曲面の鉛筆、射影直線の因子。滑らかな切断では[二重被覆と二十七直線](../../sections/cubic_contacts.tex)。特殊な鉛筆でのモノドロミーの縮小は未分類 | 中。一般のW(E6)まで判明。七点との共通域を比較できる |
| S(2,3) | 6、[三変数の二次導分](../../sections/polynomial_pullback_component.tex) | 周期1。[全域と固定因子の逆構成](../../sections/plane_seven_category.tex) | 平面の七点、直線上の因子、二次曲線と一点。[分岐四次と七双接線](../../sections/plane_geiser.tex)を[全節点四次](../../sections/plane_nodal_geiser.tex)に拡張。相異なる七点なら消えた基点も孤立不動点から戻る。非被約な七点での共役には余地 | 中。全域は七点と境界で分類し、[全九型の七本組の個数](../../sections/plane_nodal_count.tex)をW(E7)で計算 |
| E(3) | 0、例外稠密軌道と一母数族を含む境界 | 周期1。[有理正規曲線、平面、中央で全域](../../sections/exceptional_curves.tex) | ねじれ三次の切断の三点から一点付き種数一曲線を復元。[種数二の粗空間への閉埋込み](../../sections/exceptional_moduli.tex)と対合の双有理共役。Jacobi多様体の変動には余地 | 中。全域で往復し、非中央の平面十六配置も区別 |
| Walsh | 15、中心四次と二重被覆を含み周期1,2,4 | [全域で導来同値も一致](../../papers/walsh-equivalences.tex)。[相手は全十七成分](../../sections/derived_reflexive.tex) | 中心と滑らかな部分のBrauer類。[偏極K3と切断の取替え](../../papers/walsh-geometry.tex)で逆構成あり。適合条件を格子で読める範囲を広げる | 中。幾何は豊かで既に往復がある |
| 反転 | 14、反対階数8と6 | [全域で二種の幾何と全単射](../../papers/reflection.tex)。[特異層全体は偏極曲面で復元](../../sections/reflection_enriques_unique.tex) | 種数一の完全交叉、順序なし二束と鉛筆。反対階数6では偏極次数10、滑らかな場合はEnriques曲面。[直線十本で三次曲面とHessianのK3](../../sections/reflection_sylvester.tex)。[行列式四次の全像と一意性](../../sections/reflection_quartic_image.tex)。[二次錐の対と安定束](../../sections/reflection_ruled_limit.tex)が純平方との交叉に現れる | 高。[反対階数6は導来同値も全成分と比較](../../sections/derived_clifford.tex)。[留数が二捩れを復元](../../sections/derived_quaternion.tex)。反対階数8での判定が残る |
| 負 | 4、二移動と七種の閉代表 | [全域で起点の偶奇を除き分類](../../papers/elliptic-equivalences.tex) | 楕円四次の二束、節点、多角形。[共鳴点上の全圏](../../sections/negative_resonant_forms.tex) は因子と二形式。[近傍の開部分](../../sections/negative_kummer.tex) は有標楕円曲線二組と反復留数。[四角形と六直線](../../sections/negative_diagonals.tex) は対角線への延長。[滑らかな二次曲面の上](../../sections/negative_contact_surface.tex) は二葉層付き弱del Pezzo。[接する二次曲線と二重曲線](../../sections/negative_tangent_clusters.tex) は接方向の二点。[二角形と整節点](../../sections/negative_five_points.tex) は接点型まで含めて五点と二次因子、二つの楕円商を持つ種数2曲線。[安定多角形](../../sections/negative_polygon_harmonic.tex) は位数4の自己同型を持つ楕円曲線の三点。判別式4のK3が二重に覆う | 高。七つの層で往復。楕円域から境界への接続に余地 |
| Bell片側反転 | 1、母数 m と二交点 | [全域で全同値まで復元](../../sections/mixed_category.tex) | 調和な四点を含む六直線と二線束。閉路の輸送から母数が戻る。三重点が二つなら追加単純の曲線と一致する | 中。二つの交点が他の幾何を結ぶ |
| Bell追加単純 | 1、b と逆数、境界の二類 | [全域で曲線と全同値を復元](../../sections/extra_category.tex) | 二本の直線と四本の結線。複比の和は二、起点は二つの二捩れ点の一方。三重点の数で非閉類を区別する | 中。交点で起点の忘却も判明 |
| 孤立split | 0、閉軌道一つ | [全域で五直線から復元](../../sections/isolated_category.tex) | 三捩れと二つの等調和点。どちらか一つの横断方向で失った一関係を回復できる | 後続。被約化の限界と復元を証明 |
| 七次 | 5、二つの中心の交換で周期1,2 | [全域で全同値まで復元](../../sections/septic_category.tex) | 種数五の標準完全交叉と順序なし二点。極写像の許容条件とBellとの交点を含む。曲線の内在的特殊線型系を調べる余地 | 中。全域の往復は得た |
| 反対型 C_op⁺ | 0、閉・開各一類 | [全域で全同値まで復元](../../sections/elliptic_fixed_curves.tex) | 位数4の自己同型の二固定点を結ぶ二次曲線と楕円曲線。二直線への退化が分裂 | 中。拡大を接線から復元 |
| 反対型 C_op⁻ | 0、閉・開各一類 | [全域で前行の共役な倍率](../../sections/elliptic_fixed_curves.tex) | 三次偏極と二次曲線。二取付点の接線から頂点を復元 | 中。前行と同じ証明 |
| 例外型 I_{3,1}⁺ | 0、閉一類 | [全域で全同値まで復元](../../sections/elliptic_fixed_curves.tex) | 位数3の自己同型の三固定点から共通の頂点への結線。種数三の可約曲線と線束 | 後続。全域で往復 |
| 例外型 I_{3,1}⁻ | 0、閉一類 | [全域で前行の共役な倍率](../../sections/elliptic_fixed_curves.tex) | 三次偏極、位数3の自己同型と三直線を持つ曲線。固定点は非共線 | 後続。前行と同じ証明 |

末尾四行の符号と原始根の対応は固定していない。[内在的な四成分](../../sections/intrinsic_elliptic_splits.tex)と
[位数の比較](../../sections/ternary_direct_cover.tex)が与えるのは各位数で順序のない二成分である。

## 独立稿を使う範囲

* 純平方と負では [楕円稿](../../papers/elliptic-equivalences.tex) の `th:pure`、`th:negative`、`th:all-classes` を区別する。楕円域の二束の商を境界にそのまま適用できない。特に負の二平面と割線の上では非閉類に連続母数が残る。
* Walshの [同値定理](../../papers/walsh-equivalences.tex) `th:main` は実現する中心とBrauer類の比較である。[逆構成](../../papers/walsh-geometry.tex) `th:stack` では正規K3、平方4の偏極、標準スタック上の類に条件を課す。切断を選び直す同一視を含む。`th:bare` のPicard群の仮定を全切断には課さない。
* 反転の [分類](../../papers/reflection.tex) `t:classification` は可約・非被約も含む。[八点稿](../../papers/octads.tex) `t:orbit` と `t:period` の対象は二次式商の曲面である。八点の同値を三空間の同値と読み替えない。

## 研究対象の選択

R(1,3) と S(2,3) は正の次元が大きく、既存の添字付き分類から古典的な曲面の復元に進める。
R(1,3) で得た三次曲面の鉛筆と接触の方向は [復元手順](geometric-categories.md) で照合できる。
S(2,3) では葉層の接線の二重平面と、双有理共役で失う七本組を得た。Bellの二成分が共有する三重点二つの曲線と、楕円例外の四成分の固定点を照合した。四平面型では二重直線上の線束と長さ四の双対スキームで全域を復元した。例外成分では平面切断の一母数族で双有理共役からも圏を復元した。二平面と二次曲面の型では共鳴での二次因子と可換類上の場を戻した。平面との交叉から楕円曲線と四捩れを得て、相異なる七点の全域で節点四次と許容な七本を復元した。負では共鳴点の近くで二つの楕円曲線を得た。四角形で節点の平滑化、六直線で二つの小解消と位数四の印を得た。偏極が一致する二次曲面の上で二つの特性葉層を得て、共鳴への全極限を決めた。二重二次曲線の接平面の二点から次数4と6の弱del Pezzoを得た。二角形と整節点で種数2曲線を得て、次数5のdel Pezzoから二次の楕円商を持つ軌跡の閉包への有限射を示した。安定多角形では調和な四点と特異K3曲面の二つの楕円束を得た。純平方では二境界を含む一般Jacobi多様体の記述を得た。反転では十直線の交叉からPetersenグラフと三次曲面を復元した。十節点四次のK3解消と純平方との交叉での二次同種写像を得た。Walshと反転の反対階数6では導来同値の相手を全域に広げた。次に、交叉で異なる幾何を結び、導来同値に対する標準列の復元の適用範囲を調べる。
