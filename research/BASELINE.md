# 依存・一次文献・証明位置 — 2026-12-12 / v1015

2026-12-28 / 命名第1版。成分の[名称・記号と別称の由来](../sections/component_names.tex)は主稿第1節に従う。出典の記号、表示族の名称と検算用の識別子は保持する。

## 消去を要しない同型判定の標本

十一次同型判定の全入力共通の92標本を2の累乗根だけで指定した。固定した入力では係数体中の代数的数の次数上界があれば32標本でよい。独立な整数標本の失敗確率も次数から評価した。
[証明](../sections/edge_sample_tower.tex)・[検算](guides/edge-sample-tower.md)。代数的数の塔の次数は大きく、効率的な数値実装を主張しない。確率評価は無作為な整数標本のための別の結果である。


## 一位置の同型スキームの十一次判定

二つのAS入力を固定すれば、指定一位置の射影同型スキームは十一次以下で切れる。一般の比較には32個の方向微分から16本の十一次式を作れる。全入力共通の評価なら92個から76本で足りる。
[証明](../sections/edge_eleven.tex)・[検算](guides/edge-eleven.md)。評価は整数で選べるが、特定の32標本が任意の組に通用するとはしていない。二次因子型では対角化した二枠を合わせ、通常gradedの同型と添字保持同型を区別する。


## 点条件による軌道の分離次数

同型と特殊化の線型出力を保ち、通常側では対角四次式、添字付きでは辺の点条件で軌道閉包の分離次数を下げた。全域上界は順に1054674400と11490885682331648で、非被約な辺を含む。
[証明](../sections/orbit_incidence_bounds.tex)・[検算](guides/orbit-incidence-bounds.md)。次数は実際に展開すべき行列サイズを指定しない。通常側には同一の枠を四位置で用い、添字付きでは一辺の第二枠を除いた表現を使う。


## 欠損点での新交叉定理と跡曲線

有限Walshの余次元2以上の非AS成分では、四次指標が零の極限の八文字跡の射影像は必ず曲線を含む。一頂点欠損型が一般の基点成分は非AS成分の余次元から一を引いた次元以上である。
[証明](../sections/finite_trace_intersection.tex)・[検算](guides/finite-trace-intersection.md)。新交叉定理は外部の既知結果として用いる。P. Roberts, Multiplicities and Chern Classes in Local Algebra, Cambridge Tracts in Mathematics 133 (1998)。この版では当該書の本文照合を行っていない。曲線上の欠損点の不存在までは主張しない。


## 非中心な第四切断と跡の極限

有限Walshの余次元2以上の非AS成分では、高次経路の次元を仮定せず、四次指標が零の極限に八文字跡の曲線または一頂点だけ欠ける単純と頂点単純の和が必要である。非中心な第四切断の左右商で逆対合を構成した。
[証明](../sections/finite_trace_at_infinity.tex)・[検算](guides/finite-trace-at-infinity.md)。一頂点欠損型の存在は主張しない。長さ8が標準次元ならすでに基点曲線が必要である。


## 三つの四次切断と八次の基点曲線

有限Walshの余次元2以上の非AS成分の一般点では、四次指標の極限が全方向を覆う。各始点の長さ8の次元が165なら、八次指標の極限に四次中心の積が消える曲線が必要で、積の階数は13以下になる。
[証明](../sections/finite_mixed_octic.tex)・[検算](guides/finite-mixed-octic.md)。長さ8の経路次元が標準という条件だけでは、八次中心が閉点の全代数で中心に入るとはしていない。


## 逆対合と内部次数九での純性

有限Walsh部分で二次双対barの対角集中を内部次数9まで課せば、非AS集合は空または純余次元1である。中心商の逆対合から自由な直和因子を作り、四変数環上の深さで余分な関係を排除する。
[証明](../sections/finite_octic_nine.tex)・[検算](guides/finite-octic-nine.md)。この次数は非AS集合の純性に関するもので、内部次数9までの対角集中だけからAS性を結論しない。


## 局所主イデアルで切る三点と有限被覆

四辺有限で射影同定のない反対二位置が、局所主イデアルで切られる同じ長さ3の部分をともに直線上に持つことはない。重複印と二印での三割線排除を、余因子の有限性から切り離した。
[証明](../sections/finite_principal_trisecant.tex)・[検算](guides/finite-principal-trisecant.md)。二つの生成元が本当に必要なイデアルはこの三割線定理の対象外である。


## 接平面の二行列と一辺の次元

固定接平面の最低重みで二行列から残る対を射影的に一意に復元した。四辺有限で接次元2、二次初期式なしなら一辺の像は43次元以下で、四次経路次元35の一始点があれば窓は射影73次元以下である。
[証明](../sections/finite_tangent_pencil.tex)・[検算](guides/finite-tangent-pencil.md)。高接触点を除く一般点の論証であり、全ての有限窓に対してそのような点を禁止しない。


## 有限四辺の両端と全候補の判定

四辺有限で六次の第三微分の階数から経路超過を評価し、両側第四微分が長さ7で単射となる。二軸でなければ第三微分の六つの階数、対向二始点の長さ6、四次中心次元と一行列式で判定できる。全候補の必要経路長は39以下である。
[証明](../sections/finite_six_automatic.tex)・[検算](guides/finite-six-automatic.md)。二次数(1,1)の高次項に関する旧証明を訂正した。四辺有限では第二ホモロジーまで自動消滅するとは主張しない。


## 三直線の分離と全正次元辺の四長さ判定

互いに交わらない三直線から九次元の三次交叉が生じることを示し、各位相各向きの中心を高々二つに制限した。正次元辺を持つ全標準有限Frobenius候補で長さ7、18、24、39の上界と全次数AS性が同値である。
[証明](../sections/endpoint_positive.tex)・[検算](guides/endpoint-positive.md)。従来の長さ9、16、41、49とは別の四つの上界であり、四辺有限の場合にはこの同値を使わない。


## 曲線射影での四つの長さの判定

端支持一次元なら長さ18の次元が1377以上である。曲面射影がなく曲線射影がある標準有限Frobenius候補では全始点での長さ7、18、24、39の次元上界が全次数AS性と同値になる。
[証明](../sections/endpoint_eighteen.tex)・[検算](guides/endpoint-eighteen.md)。全射影が有限の場合に得るのは分岐の不在までである。曲面射影があればこの同値はまだ使わない。


## 両側中心の七文字の下界

両側中心で一次近傍の両側に三文字を残し、長さ七で次元147以上を得た。端支持二以上の二切断候補では、両側中心は長さ七、二十四、三十九のいずれかで標準次元を超える。
[証明](../sections/endpoint_seven_growth.tex)・[検算](guides/endpoint-seven-growth.md)。三文字商の自由性や反復した変形の存在は仮定しない。七文字の下界は両支持の一意性と内側商一次元以下の場合に使う。


## 中心の型を割り当てない分岐排除

中心の型と欠損の区間を列挙せずに分岐を排除した。次数列の多重集合5740個を移動と接触で5個に絞り、巡回後の四配置を直接排除した。
[証明](../sections/corridor_direct.tex)・[検算](guides/corridor-direct.md)。半安定性への参照の縮約は論証に必要な部分を指定する。参照数は数学的検証の完了件数ではない。


## 整二次曲面の次数六上界と中心鉛筆

整二次曲面上で六双一次式の最大小行列式の共通因子の次数を六以下とした。二次錐上で中央支持二の分岐を排除し、純関係の全軌跡を分類せずに中心鉛筆の一般階数三を得た。
[証明](../sections/corridor_quadric_bound.tex)・[検算](guides/corridor-quadric-bound.md)。二次錐上で四次以上の曲線と三次曲線が共存できないことを使う。


## 過剰接触と七配置の幾何的排除

過剰な接触で初回直線と第二曲線を消す関係が少なくとも三から第二次数を引いた本数だけ存在する。三つの低次数配置を排除し、七配置の幾何的排除から純関係の有限性を外した。
[証明](../sections/corridor_contact_rows.tex)・[検算](guides/corridor-contact-rows.md)。七配置を得るまでの数値条件では引き続き純関係の有限性を使う。


## 五重接触と三次列の四配置

三次列の中央曲線で両向きの五重接触が同時には集中しないことを証明。二直線への制限の直和と併せ、分岐の七配置のうち三次列を含む四配置を排除した。
[証明](../sections/corridor_fifth_contact.tex)・[検算](guides/corridor-fifth-contact.md)。隣の列の型を仮定しない。最後の四配置の排除自体には純関係の有限性も不要である。


## 分岐列の二つの次数上界と七配置

六双一次式の射影の被約曲線次数和を九以下、分岐中心の反対位置での移動曲線の次数和を六以下とし、二条件を外しても分岐排除の七配置が変わらないことを別計算で確認した。
[証明](../sections/corridor_degree_audit.tex)・[検算](guides/corridor-degree-audit.md)。型を区別した差の八通りは同じ配置の両端の過剰接触で排除される。


## 有限対称軸の七次と十三次の判定

階数対(8,8)で長さ十三の次元が576以上となることを証明。有限四辺で対称軸があれば七次と十三次で全次数の正則性を判定できる。全入力の標準複体の一様打切りは少なくとも十次。
[証明](../sections/axis_quartic_thirteen.tex)・[検算](guides/axis-quartic-thirteen.md)。標準複体の打切り下界は全入力に適用できる。上界は対称軸と四辺有限性を仮定する。


## 単一の二元障害での七次超過

一つの二元商で割った片側経路の偶数性を全長で証明し、七次の第二ホモロジーによる超過を四辺有限の全二元障害へ拡張。七次を通る対称軸の非正則候補は階数対(8,8)に限る。
[証明](../sections/axis_binary_seven.tex)・[検算](guides/axis-binary-seven.md)。残る階数対に七次の十分性は仮定しない。


## 両対称有限辺における最適な七次判定

有限四辺の両対称標準有限Frobenius窓では、両始点の長さ七の経路次元が120以下であることと全次数AS正則性が同値。三次の消去元から第二ホモロジーを作り、六次まででは足りないことも証明。
[証明](../sections/binary_seven_overlap.tex)・[検算](guides/binary-seven-overlap.md)。長さ七の十分性は一般の四窓に拡張していない。


## 二元商の印の閉埋込みと全有理入力の判定

有限辺の二元商を十八行十二列の行列で検出。印の閉埋込みと辺上の法空間を決定し、有理入力全体で一素数証明書の存在と標数零の全次数正則性の同値を証明。
[証明](../sections/binary_pencil_incidence.tex)・[検算](guides/binary-pencil-incidence.md)。余次元十三は辺の空間での値である。


## 一素数での四窓の全次数認証

有理数上の隣接階数と一素数での四窓、中心切断、右ソクルの有限検査から、中心の持上げなしに標数零の全次数の左右正則性を導出。順序付き二印を独立に認証。
[証明](../sections/residue_field_certificate.tex)・[検算](guides/residue-field-certificate.md)。検査の失敗は不定とする。


## 四窓の鎖双対と任意基底での族の復元

右線型解消の双対から相補次数の完全対合を直接導出。任意基底の添字付き族を四束、最上直線、全ての四移動の直線束の比から同型も含め復元し、族の周期条件を決定。
[証明](../sections/indexed_family_duality.tex)・[検算](guides/indexed-family-duality.md)。各点での標準四周期と、一般の基底上での四周期の存在を区別する。


## 支持長二の反対積の対合

四辺有限・両反対非同定の全AS点で、支持長二の階数二の反対積の入射は長さ二のHilbertスキームへ閉埋込みとなり、自然な対合を持つ。
[証明](../sections/finite_mixed_support_pairs.tex)・[検算](guides/finite-mixed-support-pairs.md)。支持の長さは零化イデアルの余長で測り、二列の積の交換は族の上でも成り立つ。


## 有限辺の全点でのGale対と順序

四辺有限・両反対非同定の全AS点でGale対の各側は被約二根を持つ。標識付き四順序、同型類数、周期と三根による形式像を決定。
[証明](../sections/finite_gale_all_fibres.tex)・[検算](guides/finite-gale-all-fibres.md)。四次評価が階数七百十三であることは仮定せず、根の入射を直接使う。


## 有限辺の全点での余因子の有限性

四辺有限・両反対非同定の全AS窓で、各位置の余因子の共通零点は有限。接次元三の印も含む。
[証明](../sections/finite_cofactor_quadric_exclusion.tex)・[検算](guides/finite-cofactor-quadric-exclusion.md)。既約二次因子と十九次曲線を頂点での計算から除く。


## 有限辺の余因子の共通平面の排除

四辺有限・両反対非同定AS窓の全点で余因子の共通平面を排除。局所埋込み次元二以下なら階数二以下の軌跡は有限。
[証明](../sections/finite_cofactor_plane_exclusion.tex)・[検算](guides/finite-cofactor-plane-exclusion.md)。平面の排除は特殊点を含む。既約二次因子の排除には局所条件が残る。


## 有限辺の全印と曲線の交叉長

有限辺の両反対非同定AS窓で、任意の純曲線と全印との交叉長は次数の三倍以下。有理正規三次では八以下。十印の二次評価を非被約も含めて直接検証。
[証明](../sections/finite_curve_contact.tex)・[検算](guides/finite-curve-contact.md)。長さはスキームで測る。曲線の重複成分を許し、埋込み点は除く。


## 十九次の排除と頂点からの評価

十九次の排除を点検。平方イデアルと直線の二式から共通四次因子が錐となることを証明し、頂点からの三次評価下界を反対位置の仮定なしで得た。
[証明](../sections/finite_vertex_polar.tex)・[検算](guides/finite-vertex-polar.md)。行列式の変数数と表示行列の変数数を区別した。


## 有限辺の証明と二つの接平面

有限辺の被覆で二か所を局所証明に置換。短縮経路は1275節点で中央PBWの明示参照を使わない。接平面対での長さの二択も証明。
[証明](../sections/finite_tangent_reduction.tex)・[検算](guides/finite-tangent-reduction.md)。元の明示参照網を保持し、短縮経路を別に検査した。


## 対称完全交叉の二ブロックでの全局所環

楕円八次被覆型の反対階数六の二ブロック全域で混合障害を決定。全完備局所環は被約で、二成分の交叉はスキームとして滑らか。
[証明](../sections/clifford_two_block_ring.tex)・[検算](guides/clifford-two-block-ring.md)。行列式の偏極差の階数は三と六、独立な混合条件は九と十四。


## 対称完全交叉の分割と全交叉

楕円八次被覆型の反対階数六で全成分所属を最細直交分解から決定。一次コホモロジーの非消滅と別の被約成分が通ることは同値。
[証明](../sections/clifford_block_incidence.tex)・[検算](guides/clifford-block-incidence.md)。中心印は一次元ブロック、純平方所属は二次元への分割で判定する。


## 対称完全交叉の共通直交分解

対称完全交叉で最細共通直交分解を一意に復元。点スキームの一次コホモロジー次元はブロック数から一を引いた値。全五層の次元と閉包を決定。
[証明](../sections/clifford_common_blocks.tex)・[検算](guides/clifford-common-blocks.md)。五層の次元は四空間の Grassmann 開集合で測る。余分な接方向と被約成分を区別する。


## 全対称完全交叉での二次障害

全ての反対階数六の両対称AS点で楕円八次被覆型の横断方程式は階数六の二次錐。点スキームの一次コホモロジー消滅下で全局所環も同定し、純次数二以下の全所属を決定。
[証明](../sections/clifford_koszul_cone.tex)・[検算](guides/clifford-koszul-cone.md)。楕円八次被覆型の局所環と全局所環を区別する。後者への移行には消滅条件を使う。


## 十七成分の一般辺の次数表

十七成分の一般の純次数と二枠軌道次数を全決定。純次数一、二では通過成分はWalshと反転に限られ、三ではさらにR(1,3)だけが候補となる。
[証明](../sections/edge_generic_degrees.tex)・[検算](guides/edge-generic-degrees.md)。一般の次数と各特殊点の次数を区別する。次数による候補の絞り込みは十分条件を与えない。


## 外の二枠の軌道次数の全十五値

外の二枠の軌道次数を全十五値に決定し、全ての標準AS実現例を提示。平面に沿う残余を四つの二次式で表し、第四式を落とすと誤る例を明示。
[証明](../sections/edge_degree_spectrum.tex)・[検算](guides/edge-degree-spectrum.md)。軌道次数は同型の必要条件を与える。同次数の軌道の同一視は行わない。


## 純曲線の次数と重複度の差

一次元の点スキームで純次数と重複度の差を全決定。直線に沿う反可換型とJordan型だけが差一、他は一致。接次元三の分岐後は平面計算で大域被覆の次数が分かる。
[証明](../sections/edge_spatial_multiplicity.tex)・[検算](guides/edge-spatial-multiplicity.md)。差が付く一般点と孤立点や埋め込み点を区別する。


## 四辺に共通な次数の平面計算

四辺の混合次数は一致し、外の二枠の軌道次数は多項式窓のほか高々二十通り。一般平面で長さ十六以下の乗法環から計算できる。
[証明](../sections/edge_plane_degrees.tex)・[検算](guides/edge-plane-degrees.md)。候補の全てが実現するとは限らない。残余の重複度と商の長さを区別する。


## 外の二枠の軌道次数と成分次数

反対辺の六式の混合次数から外の二枠の軌道次数を決定。次数の落ちない特殊化を特徴付け、十七成分で一辺の座標次数を一様に評価。
[証明](../sections/edge_frame_degrees.tex)・[検算](guides/edge-frame-degrees.md)。特殊化の結論はサイクルに関するもの。各成分の正確な次数の算出は含まない。


## 全入力共通の二次曲線による判定

入力へ向かう二次曲線で一変数の所属判定と局所重複度を復元。全十七成分に共通な整数四十六組で全AS入力に足り、一般枠なら十六組。
[証明](../sections/edge_quadratic_queries.tex)・[検算](guides/edge-quadratic-queries.md)。整数の組の存在と構成法を示す。数値の全列挙や実際の計算費用の上界ではない。


## 一つの形式解からの全成分判定

全十七成分の所属式を一成分一点の一変数形式解から独立に復元。次数未知でも微分と逆代入で停止でき、任意のAS入力で各成分の局所重複度も決定。
[証明](../sections/edge_single_arc_norm.tex)・[検算](guides/edge-single-arc-norm.md)。次数は一変数での展開精度。全成分の係数展開を実行したとはしない。


## 最大成分の二印付き有理表示

最大成分で順序付き二印を保つ添字保持類の関数体は十五変数の純超越体。代表を有理式で復元し、印を忘れた類と枠付き成分の双方に次数380の有理被覆を構成。有理標本の全次数AS性も証明。
[証明](../sections/walsh_ordered_pair_rationality.tex)・[検算](guides/walsh-ordered-pair-rationality.md)。印を忘れた体そのものの有理性や全特殊点での表示を主張しない。


## 二印の単一因子と四隅の導手

二印の三段目の全零因子は幾何的に整な一因子の四倍。一般四積で完備化した因子の正規化、導手、四隅の独立な二重被覆を決定。
[証明](../sections/two_mark_divisor_normalization.tex)・[検算](guides/two-mark-divisor-normalization.md)。規格化した底全体での素因子の一意性と一般四積での正規化を分ける。


## 二印の両極と種数五曲線

二印の三段目を二つの極と第二の旗の境界に同時延長。一般の旗で四節点の整曲線を得て、種数五、両射影の分岐とモノドロミー、節点を含む余核束を決定。
[証明](../sections/two_mark_joint_poles.tex)・[検算](guides/two-mark-joint-poles.md)。片側の核構成で省かれていた式も点検。一般の旗の結論と行列分解を区別する。


## 六族の同時次数の下界

例外と中央を結ぶ三次共変式の係数と微分を決定。被約可換零ファイバーの同変同型とその逆を同時に四次以下で表すことは不可能。成分対応も反転同変性も仮定しない。
[証明](../sections/poisson_simultaneous_degree.tex)・[検算](guides/poisson-simultaneous-degree.md)。例外型単独の最小三次と全体の下界を区別。全体の同時最小次数の上界は九。


## 例外型の明示三次同型

例外Poisson錐と関係グラフの間の同変同型を四つの有理三次縮約で明示。加減で両向きの同型を与え、境界軌道と成分所属を保ち、どちらの向きも三次が最小。
[証明](../sections/exceptional_cubic_transport.tex)・[検算](guides/exceptional-cubic-transport.md)。次数の下界には線型群の不変式の第一基本定理を使用。全零ファイバーでの三次表示は未確定。


## 可換零ファイバーの五次打切り

可換零ファイバーの七次以上の項を有理型の滑らかな二初期形に限定。指定方向五次、逆方向九次以下の同型を証明し、他の五成分と全ての成分交叉では両方向を同時に五次へ短縮。
[証明](../sections/poisson_null_truncation.tex)・[検算](guides/poisson-null-truncation.md)。全域での双方向同時五次や最小次数は主張しない。


## 閉軌道の完備化と商上の交叉

閉軌道に沿う完備化から完備局所商上の環と同変加群を復元。非被約な可換窓の六枝の交叉、Tor、一移動の固定条件に適用。強エタール比較の必要箇所を直接証明。
[証明](../sections/equivariant_orbit_completion.tex)・[検算](guides/equivariant-orbit-completion.md)。商上のエタール近傍で指定次数まで近似する箇所ではArtin近似を使う。完備局所商上の比較には不要。


## 四変数の閉二形式と六族の直接証明

四変数の分解可能な二次係数閉二形式に一次解があることを証明し、可積分水平三次一形式の六族被覆を直接導出。接空間と像次元を別々に計算して六成分を確定。
[証明](../sections/poisson_linear_incidence.tex)・[検算](guides/poisson-linear-incidence.md)。Cerveau–Lins Neto の次数二の葉層分類は比較用。新規性は主張しない。形式変形との比較には引き続き Kontsevich のアフィン形式性を用いる。


## 相対二次曲線と入力逆像の長さ

二重直線を含む相対二次曲線で全縮約値を数え、共通入力で長さ8−2e、退化母数で二基本因子の公式を証明。導手と追加中心が二直線内なら平面次数二以下を排除。
[証明](../sections/conic_input_lengths.tex)・[検算](guides/conic-input-lengths.md)。局所式から特異点の型を直接決定。全AS認識の検証は別に管理する。


## 二辺の射影上界と階数の跳び

二辺の三段目に対する八次元上界を窓への延長前に証明。上界を達成し四次の行列式イデアルを持つ一母数族を構成。二辺判定と五箇所の節間参照を明示した。
[証明](../sections/finite_two_mark_sharp_projection.tex)・[検算](guides/finite-two-mark-sharp-projection.md)。四段目の整合とAS性は例に課していない。外部入力なし。


## 一次交換子からの六枝の分離

可換窓近傍の全次数正則性を正次元の辺から証明。形式比較で六枝を分離し、一次交換子で五表示を回収した。例外型は一般一軌道。
[証明](../sections/polynomial_six_recovery.tex)・[検算](guides/polynomial-six-recovery.md)。Pym の量子側の六族は比較対象に変更。Poisson側の六族は直接証明し、形式比較で Kontsevich のアフィン形式性を使用する。


## 因子を持つ可積分形式と三成分の交叉

発散零のJacobi式と可積分方程式をイデアルとして比較。共通因子を持つ部分は次元14,15,14の三成分で、交叉と対数型への包含を決定した。
[証明](../sections/poisson_divisorial_forms.tex)・[検算](guides/poisson-divisorial-forms.md)。この部分の三成分は六族の被覆とは独立に決める。Cerveau–Lins Neto の分類と Pym の記述の原文再取得は未了。Loray–Pereira–Touzet による閉包への包含はここでは直接導出。


## 巡回三生成商の正則性とHesse族

中心一次拡大に必要な巡回三生成商の正則性を、特異点でのPBW基底と滑らかな場合の三係数表示から直接示す。Hesse族の不変量も同じ規約で計算した。
[証明](../sections/cyclic_ternary_input.tex)・[検算](guides/cyclic-ternary-input.md)。Mori–Smith の判定の使用方向と KLV の古典公式を内部で導出。新規性は主張しない。


## 全有限窓の通常表示と中山作用素

有限窓の通常表示を全て回収する。射影安定群が正次元なら空、単点、単点と一直線、二点と二直線の四通りで、真の中山と射影graded自己同型群を決定。中央二重型で通常twistの直径は4。
[証明](../sections/finite_torus_graded_fibres.tex)・[検算](guides/finite-torus-graded-fibres.md)。通常graded同型で割った類と添字保持類を区別する。


## 全成分群の元の位数と一辺の例外点

標準AS窓の射影自己同型群で成分群の各元の位数は8以下で最良。各成分に位数8以下の代表がある。一辺で対角安定群が有限かつ位数9以上になるのは例外点 O の位数16だけである。
[証明](../sections/edge_large_diagonal.tex)・[検算](guides/edge-large-diagonal.md)。群全体の位数、成分群の元の位数と対角群の位数を区別する。


## 全有限窓の四つの旗と同型空間

四辺有限AS窓の同型と射影安定群を四位置の旗で決定する。非被約なら高々90組、被約なら高々6840組の各々で消去は24回。旗の固定群は十二列の重み差行列から得られ、無印の同型空間の成分数も求まる。
[証明](../sections/finite_tensor_flags.tex)・[検算](guides/finite-tensor-flags.md)。長さ9での照合と旗による消去は別々に使用できる。


## 有限窓の射影照合と二十印の重み

長さ12以上で三次評価が全射なら射影照合の非零解は可逆で射影的に一意。有限AS窓の指定した点環同型を三つの階数で判定できる。素数1009の二桁の合同近傍で重みが全二十印を区別し最小周期は4、四桁で全380順序対の階数は28。
[証明](../sections/finite_mark_rows.tex)・[検算](guides/finite-mark-rows.md)。点環の照合を指定する定理は非被約な場合も含む。


## 同時倍率の曲線の三つの四次鉛筆

二印の一般表示で四積を同時に拡大縮小すると、絡み合いと倍率の二次数 (4,4) の曲線ができる。二節点だけを持ち、正規化は種数7。四次鉛筆は被約三点で、それぞれ二十の単純分岐値と対称群 S4 を持つ。
[証明](../sections/finite_radial_pencils.tex)・[検算](guides/finite-radial-pencils.md)。全ての主張は一般の二印表示に関する。


## 一重消滅の全解と一般の 30節点四次三様体型

一重消滅の底の上界を核次元に応じて23、22、21、20とし、四段目までの全解を25次元以下とした。30節点四次三様体型の一般点の全許容二印で八ブロックが可逆となる。
[証明](../sections/finite_mixed_weight.tex)・[検算](guides/finite-mixed-weight.md)。二印の許容性自体は仮定している。


## 一組の重みによる有限被覆

反対二辺が可逆で他対が特異なら定数項が消える底は17次元以下。二倍率による補完の上界と全辺可逆での核の下界を合わせ、全許容組の八次元の錐と九次元下界を用いず有限AS成分を二つに限定した。
[証明](../sections/finite_weight_cover.tex)・[検算](guides/finite-weight-cover.md)。非零重みの解析には倍率で広げた底次元20の上界を用いる。


## 反対二位置の射影核と例外の底

反対二位置の三割線で行列式比が1と異なり位置3に第三印がなければ、順序を選んだ射影核は必ず二次元。交換子が可逆なら二平面の混合項と底の例外を合わせて射影次元73以下。
[証明](../sections/finite_opposite_projection.tex)・[検算](guides/finite-opposite-projection.md)。交換子の可逆性は元の順で課す。


## 一位置の三割線と四つの方向

三割線が一位置の二平方の証明で第一式の lY 項を補い、単射時の二次元入力の持ち上げを明示した。混合項が非零となる条件の下で四方向の共通零点は四直線。補完の上界は維持される。
[証明](../sections/finite_trisecant_projection.tex)・[検算](guides/finite-trisecant-projection.md)。第一式の像に関する旧推論は使用しない。


## 一辺に支えを持つ解の次元

三割線のない一辺の射影核を決定した。隣にも印があると二端の直和、孤立時は直線条件で零または一次元。三割線のない二重消滅の全分岐から一律の九次元下界への参照を外した。
[証明](../sections/finite_edge_support.tex)・[検算](guides/finite-edge-support.md)。孤立した印での跳びは二段目での例である。


## 共通スカラー四積の判別式

共通スカラー四積で四乗根の最高係数を決定し、核八次元以上の底を18次元以下に縮めた。八次元の錐から非零重みを排除する別証は底次元20の等号定理と二縮約の一般階数上界を使わない。
[証明](../sections/finite_scalar_discriminant.tex)・[検算](guides/finite-scalar-discriminant.md)。二次式の判別式が零であることと、全パラメータで微分が零であることを分ける。


## スカラー入力と三つの冪零行列

全辺可逆、三段目の核八次元、四次条件の二次部分が定数二項の包に入る底では階数一交換子は存在せず、可逆な交換子では対応する縮約が零。未知成分での可換性は八次元の錐から従う。
[証明](../sections/finite_scalar_polarization.tex)・[検算](guides/finite-scalar-polarization.md)。階数一では底の次元上界を空集合に強めた。


## 階数一交換子と等方直線

全辺可逆で交換子が階数一、核八次元、四次条件の二次部分が定数二項の包に入る底は19次元以下。八次元の錐から両順で階数一を排除した。
[証明](../sections/finite_rank_one_contraction.tex)・[検算](guides/finite-rank-one-contraction.md)。二つの縮約の一般階数上界は使わない。


## 全辺可逆な二印と非零重みの排除

全辺可逆で八次元の核と小さい縮約から可換性または交換対称性を導いた。スカラー四積の八重根の底は19次元以下。非零の組だけで矛盾し、一律の九次元下界を経ずに両重みの消滅を示す。
[証明](../sections/finite_invertible_trace_span.tex)・[検算](guides/finite-invertible-trace-span.md)。二縮約の階数上界を使い、両重みの消滅を一組ごとに導く。


## 一つの零重みと四次条件の縮約

反対二辺が可逆で別の一辺が階数1なら三段目の核は八次元以下。等号時は四次条件の縮約が跡零行列全体を張る。八次元の錐から一重消滅を排除し、二重消滅の上界を合わせて未知有限非対称成分で全辺可逆性を導く。
[証明](../sections/finite_opposite_trace_span.tex)・[検算](guides/finite-opposite-trace-span.md)。一重消滅の排除は九次元下界を使わない。二重消滅は別途扱う。


## 一組の二重消滅と有限成分の別証

固有直線の合流により隣接二辺だけ可逆な全域を決定。一つでも許容二印で両重みが零なら被約有限・両反対非同定の範囲は射影次元74以下。二重消滅から有限成分一意性を別証。
[証明](../sections/finite_adjacent_proportional_limit.tex)・[検算](guides/finite-adjacent-proportional-limit.md)。一組の二重消滅からの別証は三割線の強制を使わない。


## 比例対の交換対称点と階数八の差

隣接二辺だけ可逆で三割線なし、C,D 比例かつ A,B 非可換なら交換対称または射影次元74以下。同時対称化と階数8の差だけで重根も扱う。
[証明](../sections/finite_adjacent_proportional_symmetry.tex)・[検算](guides/finite-adjacent-proportional-symmetry.md)。重根も同じ差の計算で扱う。


## 二印の順序と可換な側の交替

隣接二辺だけが可逆で三割線なしの単純な許容二印について、二対とも非比例なら可換性によらず射影次元74以下。順序を逆にすると可換な側が替わる場合に、二つの可換対を独立に使う。
[証明](../sections/finite_adjacent_pencil_reversal.tex)・[検算](guides/finite-adjacent-pencil-reversal.md)。非比例な二対を全域で扱う。


## 二対とも非可換な場合の全域上界

隣接二辺だけ可逆で三割線がなく二対とも非可換なら、固有直線の位置を問わず射影次元74以下。順序反転で残るのは比例対と可換な側が入れ替わる場合。
[証明](../sections/finite_adjacent_pencil_extension.tex)・[検算](guides/finite-adjacent-pencil-extension.md)。二印の順序反転で残りを三種類に分ける。


## 隣接二辺の三因子の交わり

隣接二辺だけ可逆で二対の固有直線が指定の位置にある全域は、三割線なしで射影次元74以下。二因子の交叉を旗の入射で数え、核次元8を一組解の必要条件に変える。
[証明](../sections/finite_adjacent_pencil_intersection.tex)・[検算](guides/finite-adjacent-pencil-intersection.md)。単一因子の他に二因子と三因子の零点を含む。


## 隣接二辺の行列式と旗の八点

隣接二辺だけ可逆な二印で、固有直線の座標上の三段目の行列式を四つの一次式の積の四乗に分解。重根も含む。表示外を含め核次元4以下なら射影次元74以下。
[証明](../sections/finite_adjacent_pencil_formula.tex)・[検算](guides/finite-adjacent-pencil-formula.md)。一般旗の四乗根と二つの跡を使う。


## 三辺階数1と階数八の差

三割線のない単純な許容二印でちょうど三辺が階数1なら一組解が存在し、射影次元74以下。四辺階数1の核にある四平面と階数8の差を使う。
[証明](../sections/finite_three_edges_update.tex)・[検算](guides/finite-three-edges-update.md)。差の核と余核を使って底と補完を同時に評価。


## 四辺階数1と異なる二根の全域上界

三割線がない四辺階数1の単純な許容二印で、行列式比と一組解の有無を問わず射影次元74以下。一般入力の四変数切断と例外上の二つの二次元空間を使う。
[証明](../sections/finite_four_edges_distinct.tex)・[検算](guides/finite-four-edges-distinct.md)。一般入力と両順の可換対に沿う例外を分ける。


## 単冪二つの行列式と重根の全域上界

三割線がなく四辺階数1なら行列式比1の全域で射影次元74以下。二つの非自明単冪の場合に射影の差の行列式公式、定数項の従属部分と補完の上界を得た。
[証明](../sections/finite_four_edges_unipotent.tex)・[検算](guides/finite-four-edges-unipotent.md)。二射影の差と極化の三次元制限を使う。


## 四積単位の八乗式と全域上界

三割線がなく四辺階数1、行列式比1なら一方の二積は同時に単位。四積全てが単位なら三段目の行列式は跡の八乗に可逆因子を掛けたもので、射影次元74以下。
[証明](../sections/finite_four_edges_identity.tex)・[検算](guides/finite-four-edges-identity.md)。可逆な行列の一変数変形を通じて行列式を特殊化する。


## 四辺の一組解と四段目の縮約

三割線のない許容二印で四辺が階数1なら、三段目に一組解がある部分は四段目の縮約により射影次元74以下。九次元下界を仮定しない。
[証明](../sections/finite_four_edges_pure.tex)・[検算](guides/finite-four-edges-pure.md)。一頂点だけに支えを持つ核方向を跡で消去する。


## 固有行と三割線の全域上界

四辺有限・被約・両反対非同定な標準有限Frobenius窓で、許容二印の結線が一位置以上で第三印を持つ部分の閉包は階数や行列式比を問わず射影次元74以下。
[証明](../sections/finite_single_line_eigenrow.tex)・[検算](guides/finite-single-line-eigenrow.md)。三割線を強制する定理と三割線がある場合の評価は別に使う。


## 比較直線の特殊点と巡回条件

一位置の三割線で二辺可逆かつ非可換な場合、e,ψ が B に関し両側巡回なら β=0、J,L の従属・非巡回を含めて射影次元74以下。
[証明](../sections/finite_single_line_comparison_extension.tex)・[検算](guides/finite-single-line-comparison-extension.md)。逆行列の縮約が消える場合も含める。


## 非可換な二辺の比較直線

一位置の三割線で二辺可逆かつ非可換な場合、比較行列の直線により巡回条件 (1) の全域で射影次元74以下。交換子は階数1でもよい。
[証明](../sections/finite_single_line_comparison.tex)・[検算](guides/finite-single-line-comparison.md)。二つの例外枝も有理点の小行列式と既約性で扱う。


## 二辺可逆な可換対と逆行列の差

一位置に三割線があり二辺が可逆な場合、A を非スカラーとした順で C,D が可換なら、反対交換に対称化できる窓と射影次元74以下の部分で覆われる。
[証明](../sections/finite_single_line_commuting.tex)・[検算](guides/finite-single-line-commuting.md)。等しい場合と比例しない場合で対称性の使い方を分ける。


## 一辺可逆な一位置の三割線

一位置だけの三割線で一辺だけが可逆な全域も、指定印の単純性の下で射影次元74以下。中心化環への制限と二つの跡で隣接射影を評価し、核自体の次元と区別した。
[証明](../sections/finite_single_line_invertible.tex)・[検算](guides/finite-single-line-invertible.md)。核と射影を区別して中心化環と二つの跡を用いる。


## 三割線の重なりから階数仮定を外す

隣接二位置で比1の可逆な三表示は三段目が常に階数26。有限被約で両反対非同定なら、非対角の階数を問わず一許容組が二位置以上で三割線を持つ部分の閉包は射影次元74以下となる。
[証明](../sections/finite_adjacent_unit.tex)・[検算](guides/finite-adjacent-unit.md)。比1では三段目の核が各表示で自由になる。


## 隣接二位置の可逆ブロックと四表示

隣接二位置だけに三割線があり行列式比が1と異なる場合は、指定印の単純性だけで射影次元74以下となる。残る可逆ブロックを四表示の多項式消去で処理した。
[証明](../sections/finite_adjacent_invertible.tex)・[検算](guides/finite-adjacent-invertible.md)。係数の消滅型ごとに主元を指定する。


## 一つの許容組による有限成分の排除

八ブロックが階数1で三割線が一位置だけの行列式比1も射影次元74以下。これで有限被約かつ両反対非同定なら一つの許容組の三割線と八階数から排除でき、Walshの一意性に別証を得る。
[証明](../sections/finite_single_line_unit.tex)・[検算](guides/finite-single-line-unit.md)。可換な側によって射影を変える。


## 一位置の三割線と異なる二根

非対角八ブロックが階数1で三割線が一位置だけの場合、二印と第三印の単純性の下で行列式比が1と異なる部分は射影次元74以下となる。
[証明](../sections/finite_single_line_ratio.tex)・[検算](guides/finite-single-line-ratio.md)。二つの既約入力上で射影切断を検算する。


## 隣接二位置の三割線と一位置への帰着

非対角八ブロックがすべて階数1の許容二印で、隣接二位置だけの三割線は指定印の単純性の下で射影次元74以下。有限被約で両反対非同定な75次元以上の成分の一般点では、この階数条件を満たす各組の三割線は高々一位置である。
[証明](../sections/finite_adjacent_pair_bound.tex)・[検算](guides/finite-adjacent-pair-bound.md)。行列式比の二場合で別の上界を使う。


## 反対二位置の三割線の一括排除

反対二位置で同じ許容二印の結線が異なる第三印を持つ部分は、指定印の単純性と第三印の一意性・反対での相異の下で射影次元74以下である。行列式比を問わず、この排除には三段目の九次元下界を要しない。
[証明](../sections/finite_opposite_nonscalar.tex)・[検算](guides/finite-opposite-nonscalar.md)。有限側の一般点の仮定を外した次元比較。


## 反対二位置の三割線と可換二次元代数

単純な許容二印で反対二位置だけに相異なる単純な第三印があり行列式比が1なら、可換二次元代数で三段目は階数8の自明束となる。四段目の直線と二条件から射影次元は70以下である。
[証明](../sections/finite_opposite_pair_bound.tex)・[検算](guides/finite-opposite-pair-bound.md)。未知成分の一般点の仮定を除いて調べる。


## 四本の三割線と六つの単純印

四辺有限で単純な許容二印の結線が四位置すべてで相異なる単純な第三印を持つとき、射影次元は三場合で73、71、69以下である。残る点の被約性を要しない。
[証明](../sections/finite_four_trisecant_bound.tex)・[検算](guides/finite-four-trisecant-bound.md)。有限被覆の二つの次元矛盾に使う。


## 通常量子像の正規化前の全長さ

正規化前の通常量子像で、可換点へのファイバーの追加の核は通常可換点に集中する平方零の三次元空間である。スペクトルも固定した局所長は導手上の三場合で92、366、96となる。
[証明](../sections/quantum_graded_lengths.tex)・[検算](guides/quantum-graded-lengths.md)。通常量子像に限った結論である。


## 通常量子像の非正規曲線と導手

通常量子像の非正規点は三文字の交換係数が一致する曲線全体である。導手はこの曲線を被約に切り出し、可換点に尖点を持つ。
[証明](../sections/quantum_graded_conductor.tex)・[検算](guides/quantum-graded-conductor.md)。三文字が一致する場合を可換点の線型表現で一括処理する。


## 面値と中山スペクトルの同時指定

通常量子像の正規化から面値と中山スペクトルへの有限射は次数384、ガロア閉包の次数は147456。全局所長、総長、平坦域を決定し、四位置の可換点では正規化の有無による長さの差を算出した。
[証明](../sections/quantum_spectral_degree.tex)・[検算](guides/quantum-spectral-degree.md)。通常側は正規化し、底の四位置側は二通りを比較する。


## 面値から決まる全特異曲線と付加成分

量子閉代表上で通常商の被約ファイバーの全成分を決定。全十七成分で特異曲線がある面値は六型で、各曲線と四巡回型の点数を明示した。
[証明](../sections/quantum_fibre_curves.tex)・[検算](guides/quantum-fibre-curves.md)。三次元部分の特異曲線と付加成分を区別する。


## 通常商の全被約ファイバーの特異点

全十七成分で通常商の各被約ファイバーは正規で、二次元以下では滑らか。特異点は三次元の量子表示でのみ生じ、二種類の曲面特異点と直線の積、および四巡回の商の計三型で尽くされる。
[証明](../sections/graded_fibre_singularities.tex)・[検算](guides/graded-fibre-singularities.md)。射のファイバーを取った後の被約化を扱う。


この出典台帳の版番号は数学版とは独立である。個々の出典項目の検証範囲は、その出典や計算単独で保証する内容を指す。[現行の証明経路](guides/core-routes.md)と[検証記録](validation.json)を併用する。特に[十七成分の全被覆](../sections/seventeen_global_cover.tex)は通常源の尽性に依存しない。[通常成分の集計](../sections/graded_source_totals.tex)に使う外部仮定は別に扱う。

## 全安定点の忘却射と有限打切り

十七成分の安定域で通常商の忘却射は有限。任意の既約部分で通常類の合流と到達不能な類を有限群から決定し、全ファイバーの局所環は固定部分を定めた後で五百七十五次までの計算に帰着した。
[証明](../sections/stable_graded_jets.tex)・[検算](guides/stable-graded-jets.md)。合流の検査は添字保持安定点における全ての通常類に適用する。


## 二次曲面近傍の通常商と忘却射

滑らかな二次曲面の近傍で通常商の忘却射と各添字保持類上の全通常表示を決定。両積非零の分岐では四類が二類に合流し、別の二類が現れ、各長さは三、三、一、一。
[証明](../sections/smooth_quadric_forgetting.tex)・[検算](guides/smooth-quadric-forgetting.md)。閉代表上の商と個々の台での一移動の共役類を区別する。


## 二次曲面での商写像と通常像の局所構造

滑らかな二次曲面を含むエタール近傍で、商写像、全添字保持類、通常像とその閉包を決定。非平坦域は二次錐の頂点と平面の積の逆像で、各ファイバーに平方零の階数二の厚みがある。
[証明](../sections/smooth_quadric_slice.tex)・[検算](guides/smooth-quadric-slice.md)。非平坦域では一般長三となる。


## 二重直線と滑らかな二次曲面の全逆像

滑らかな二次曲面への全特殊化を二重二直線と鎖の同型類に対応付けた。局所平面で動く非被約型の三母数域は二捩れ点付き楕円四次型だけに属し、二重二直線の境界の一方で二次錐型が加わる。
[証明](../sections/doubled_quadric_incidence.tex)・[検算](guides/doubled-quadric-incidence.md)。二つの座標倍率を独立に動かして点グラフを比較する。


## 二重の中央直線を持つ鎖の全表示

非被約な純二二次完全交叉で接次元三の点がなく四移動が非恒等な場合の全類を三母数域で決定。鎖では符号を除く一母数で、平方が負一のときだけ最小周期一で通常二類。鎖と交わる二重二直線の例外値も決定。
[証明](../sections/doubled_chain_windows.tex)・[検算](guides/doubled-chain-windows.md)。滑らかな二次曲線の重複と交わる二重二直線を合わせる。


## 交わる二重二直線の全表示

非被約な二二次完全交叉で接次元三の点がなく四移動が非恒等なら三候補に限る。交わる二重二直線では全表示は一母数を逆数で割ったもので、全て最小周期一、通常像の逆像も一類。
[証明](../sections/doubled_pair_windows.tex)・[検算](guides/doubled-pair-windows.md)。鎖で両端を交換する場合は別に調べる。


## 全二二次完全交叉の不変微分

非被約な二二次完全交叉でも四移動は双対化束の大域切断を固定する。錐の頂点と平面特異点での水平三次テンソル、三直線の鎖での四テンソルを使う。
[証明](../sections/nonreduced_cycle_character.tex)・[検算](guides/nonreduced-cycle-character.md)。三直線の鎖の二切断を独立に検算する。


## 被約な四次完全交叉の不変微分

一次元点グラフの純曲線が被約な二二次完全交叉なら、四移動は構造層の一次コホモロジーと双対化束の大域切断を固定する。
[証明](../sections/additive_cycle_character.tex)・[検算](guides/additive-cycle-character.md)。成分の置換も許す。


## 空間節点を持つ四次の全表示

節点のみの被約な四次完全交叉で四移動が非恒等かつ空間節点があれば、水平二次曲線から三係数表示と全同型条件を得る。全て最小周期一で、埋込み長は各節点で二以下、加法項は消える。
[証明](../sections/nodal_spatial_windows.tex)・[検算](guides/nodal-spatial-windows.md)。節点型で純曲線の共通倍率から全グラフでの位数が分かる。


## 節点四次の向きと共通倍率

被約で節点のみの二二次完全交叉では、埋込み部分を許しても四移動は種数一の向きを保つ。回転のない非恒等移動の共通倍率、各節点の局所環と有限位数条件を決定。
[証明](../sections/nodal_cycle_shift.tex)・[検算](guides/nodal-cycle-shift.md)。四移動の位数と添字の最小周期は別の量である。


## 四角形の反射からの全延長

四移動が空間四角形の対辺を保つ反射となる全AS窓は曲面と六直線の二族。全値で添字同型と周期を決め、純四角形の頂点置換を恒等と半回転に限定した。
[証明](../sections/reflected_quadrangle.tex)・[検算](guides/reflected-quadrangle.md)。不変直線がある場合も含む。


## 固定長五の相対乗法

固定長五の相対乗法を二つの平方で表示。孤立点を除く長さ四の平坦極限を構成し、二直線の一致と接次元の跳躍をスキームとして同定した。
[証明](../sections/fixed_five_residual.tex)・[検算](guides/fixed-five-residual.md)。長さ四の選択肢と稠密開部分から決まる延長を区別する。


## 固定長五の二切断

有限固定部分が局所完全交叉となる条件は長さが五以外であること。固定長五の環は三型で、印の固有直線と台の二切断を同じ跡零自己準同型で記述した。
[証明](../sections/fixed_five_trace.tex)・[検算](guides/fixed-five-trace.md)。印の分岐と固定点の合流は異なる因子である。


## 二点までの成分検査

一次元点グラフで固定部分が正次元なら、接次元三の高々二点で二次までを調べてWalsh・反射の和集合への所属を判定。四次小行列式と長さ二十七以下の有限環で全次元の判定ができる。
[証明](../sections/fixed_two_tests.tex)・[検算](guides/fixed-two-tests.md)。純曲線の抽出も全点走査も要しない。


## 全次元での二次判定

全次元で四移動の恒等性を、最大次元成分上の固定点の存在と全固定点での二次までの一致で判定。各点では九行二十四列。曲線上の接次元三で一点の二次検査をすり抜ける全非恒等類も決定。
[証明](../sections/fixed_global_jets.tex)・[検算](guides/fixed-global-jets.md)。全体での恒等性と微分の恒等性を区別する。


## 固定長と接次元三の微分例外

曲線グラフの有限固定部分は長さ四、八で局所完全交叉、長さ五で唯一の非Gorenstein点を持つ。接次元三で微分が恒等の例外は三次、五次、七次の三行で尽き、共点三直線の両族の通常ファイバーを決定。
[証明](../sections/fixed_spatial_class.tex)・[検算](guides/fixed-spatial-class.md)。従来のソクル次元三の候補を全て除く。


## 一固定点の二次判定と例外族

一次元点グラフで固定部分が有限または純部分上の接次元が二以下なら、純部分の一固定点の二次までで四移動の恒等性を判定。接次元二以下で微分だけでは見逃す共点三直線の全添字類は三次元アフィン空間。
[証明](../sections/fixed_point_jets.tex)・[検算](guides/fixed-point-jets.md)。四次の残余直線は双対性から除かれる。


## 一固定点の微分による成分判定

一次元点グラフで純部分上の接次元が二以下なら、制限階数条件を満たす純部分の一固定点で微分が恒等であることと、四移動の恒等性が同値。周期が1を超える場合の二捩れ点付き楕円四次型も局所検出。
[証明](../sections/fixed_point_detector.tex)・[検算](guides/fixed-point-detector.md)。孤立点を使わず、純曲線の特異点も許す。


## 二重方向の接写像

三次初期式に共通方向があれば各方向は固定され、接写像の行列式は1で、二重方向なら固有値−1の非自明なジョルダン型。整尖点、接する二枝の保存を排除し、交換と二重曲線を非零偏極差へ一括縮約。
[証明](../sections/fixed_double_direction.tex)・[検算](guides/fixed-double-direction.md)。四次を含む大域被覆に局所行列だけの別証明を追加。


## 十七成分と交叉の定義体

十七成分中十三個と交叉の追加四十七個は有理数上で定義される。残る二対は原始三乗根と四乗根の体で個別に定義される。通常入力の三辺検査と固定前処理後の比較の計算量を証明。
[証明](../sections/component_fields.tex)・[検算](guides/component-fields.md)。有理点の存在と幾何学的成分の定義体を区別する。


## 全入力判定の階数証明書

有理数入力で全次数AS判定、有限側の所属、グラフ数値を300列以下の階数証明書で検査可能。整数化した係数の高さに線型な例外素数積の対数上界を得た。
[証明](../sections/rank_branch_certificate.tex)・[検算](guides/rank-branch-certificate.md)。素数の上界は標数零の判定の検証用。


## 一辺の九段階の一般切断

全AS窓で四辺同時に三角形の六座標を主元にできる。十七成分の集合論的所属式を、一辺の九段階の一般切断と有限代数のノルムで構成。線型消去後の辺の変数は最大31個。
[証明](../sections/edge_component_norms.tex)・[検算](guides/edge-component-norms.md)。極小素分解に代わる構成法。全ノルムの展開は行っていない。


## 原始行列式の全通常表示

行列式が各原始四乗根の全通常表示は対応する楕円成分の二添字類のみ。通常十二成分は四連結成分をなす。各原始三乗根では通常五成分が互いに素で、定スペクトル三成分の全点は通常・添字付きの双方で安定。
[証明](../sections/graded_primitive_determinants.tex)・[検算](guides/graded-primitive-determinants.md)。各原始根の下の通常成分を数え、添字付き成分との関係を区別する。


## 真の中山の全像と共通の有限表

真の中山の特性多項式の全像は行列式1、負1、原始三乗根二つと原始四乗根二つの六成分。方程式、正規化、導手を決定し、全通常成分と全交叉に同時に使える221個の特性多項式で全表示を復元。
[証明](../sections/graded_spectral_atlas.tex)・[検算](guides/graded-spectral-atlas.md)。特性多項式の六成分と通常関係空間や添字付き空間の成分を区別する。


## 固有値の合流と全通常表示の復元

通常成分の任意の交叉成分と任意の添字保持類に対し、固有値の合流だけで全通常表示を高々21個の固定特性多項式から復元。良い商の直積と正規化も全交叉成分に拡張。非閉軌道で四面体型の全表示が重根部分をちょうど実現する例を分類。
[証明](../sections/graded_spectral_collisions.tex)・[検算](guides/graded-spectral-collisions.md)。上界は固定する特性多項式を数え、各ファイバー内の通常同型類を数えない。


## 全通常成分のスペクトルとの直積

全通常成分の良い商から添字付き像と中山スペクトル像の直積へ有限全射を得た。正規化は有限被覆とトーラスの積の有限群商。添字付きAS域の上で通常の二つの射影境界は同じ極を検出し、そこへ達する通常成分は63個。
[証明](../sections/graded_spectral_products.tex)・[検算](guides/graded-spectral-products.md)。良い商の主張と個々の添字保持類の区別が必要。


## 通常六関係の射影境界

純平方安定域の全通常六関係の射影閉包を決定。二通常曲面は正規で一つの通常二重点を共有し交叉は被約。反転型の四端は別々で、最高直線の射影商との有理対応はどちら向きにも全域に延びない。
[証明](../sections/elliptic_diagonal_edges.tex)・[検算](guides/elliptic-diagonal-edges.md)。純平方安定域からの被約閉包。as4の固定出典に変更なし。


## 純平方の一辺の射影商

Sklyanin型の一辺のPlücker商は正規で、四位置商の正規化の階数四点を重み1,2でブローアップした面。例外曲線の全軌道と二偏極の差を決定。
[証明](../sections/elliptic_edge_compact.tex)・[検算](guides/elliptic-edge-compact.md)。全AS域での二商の一致と境界の違いを区別する。as4の固定出典に変更なし。


## 反転型三曲線と合流

純平方安定域の全通常表示の最高直線の射影閉包を決定。反転型三曲線は射影直線で、二つの被約交点と長さ2の接触を持つ。量子境界の一般、零、可換、階数四点で合併後のファイバー長は16,20,16,40。
[証明](../sections/elliptic_inversion_curves.tex)・[検算](guides/elliptic-inversion-curves.md)。安定域からの閉包を計算し、非閉軌道を含む通常表示の全体とは区別する。as4の固定出典に変更なし。


## 通常商の局所環と導手

純平方を支配する二通常成分の最高直線の商は全AS域で正規。非ASのフェルマー点だけで通常商の完備環はA1正規化の定数と二次以上の項からなり、導手は極大イデアルの平方。階数四点上の局所長は8と8,8,9。
[証明](../sections/elliptic_graded_conductor.tex)・[検算](guides/elliptic-graded-conductor.md)。非安定の非閉軌道数とは区別する。as4の固定出典に変更なし。


## 量子境界と通常閉軌道

純平方の二通常曲面の射影正規化、判別式上の五有理曲線、局所長と跡判別式を決定。最高直線の通常商への正規化は全単射で、量子境界の一般点の閉軌道数は3と5。
[証明](../sections/elliptic_graded_boundary.tex)・[検算](guides/elliptic-graded-boundary.md)。通常商への正規化が全単射でも局所環の一致は別問題。as4の固定出典に変更なし。


## 純平方安定商への忘却射

純平方安定商への通常関係の忘却射は正規な二曲面・三曲線・六孤立点からの有限射。一般、非零二捩れ一般、A2点、A1点でファイバー長16,20,28,31。次数12のガロア閉包は位数192の等係数射影母数面で、二分岐因子の巡回型を決定。
[証明](../sections/elliptic_graded_forgetting.tex)・[検算](guides/elliptic-graded-forgetting.md)。正規化した射影商の分岐と、実際の非安定通常関係の軌道とは区別する。as4の固定出典に変更なし。


## Stafford表示の二捩れの印

非退化Stafford表示の全域でAS性を内部証明。gradedの印(E,e,t)は添字付きで(E,2e−t)に移り、全逆像中の12類または4類を占める。支持数一の四平面族の一様AS開も得た。
[証明](../sections/stafford_elliptic_marks.tex)・[検算](guides/stafford-elliptic-marks.md)。固定as4の同じtwist比較を再照合。原典Theorem 0.4の一次照合は未了で、この結論には不要。既知の正則性やtwistによる同定に新規性を主張しない。


## 十六行列式の消滅位数

一般点がASで指定の四次中心四元による商が有限な離散付値環の族では、長さ10までの完全性から十六行列式の付値が始点に依存せず二係数で決まる。四階差分をTorの外積の分割から導き、次数2752の方程式と比較。
[証明](../sections/central_determinant_orders.tex)・[検算](guides/central-determinant-orders.md)。二係数の一致や非AS因子の不存在は含意しない。as4の固定出典は不変。


## 十六表示と中心像の特異点

五つのホモトピーから四始点・四剰余の経路加群を一括表示。四辺有限で双対barが内部次数8まで通り各隅に単射な四次中心五空間を指定すると、一行列の可逆性でAS性と方向商有限性を同時判定できる。WalshのAS点では各行列の余核次元が中心像の特異点を検出する。
[証明](../sections/homotopy_sixteen_modules.tex)・[検算](guides/homotopy-sixteen-modules.md)。五元商の第五元の非消滅の証明も補足した。as4の固定出典は不変。


## 有限Walsh部分における純性

有限Walsh部分で二次双対barが内部次数14まで対角集中する開集合の非AS集合は空か純余次元1。八次中心の指標を十六次表現の格子で特殊化し、余次元2以上の局所環で共通の八次四元と長さ14の逆対合を構成。
[証明](../sections/octic_trace_purity.tex)・[検算](guides/octic-trace-purity.md)。余次元1の非AS成分の不存在は含意しない。as4の固定出典は不変。


## 四次中心のホモトピーと一行列式

四次中心の左右作用を結ぶホモトピーから長さ6までで144次行列を作り、次数64の行列式一つで30節点四次三様体型のAS性を判定。内部次数8まで双対barを通る余次元2の非AS成分では極限四次式が曲線をなし、両側の乗法が単射の方向で逆対合候補は階数28以下。
[証明](../sections/central_homotopy_determinant.tex)・[可換例の全係数検算](guides/central-homotopy-determinant.md)。独立な判定を既存の中心対合と比較した。as4の固定出典は不変。


## 正次元辺の四経路長判定

正次元辺がある標準有限Frobenius四窓では全始点の長さ9,16,41,49の経路次元が標準値以下であることが標準Koszul左右AS正則性と同値。内部次数51以下の双対bar検査を通る非AS点は四辺有限かつ軸なしのWalsh点に限る。
[証明](../sections/positive_four_lengths.tex)・[検算](guides/positive-four-lengths.md)。全窓では有限辺の追加条件を残す。外部出典とas4の固定版は不変。


## 短い経路による直線ファイバーの制約

全始点で長さ9,16,41,49の経路次元が標準値以下の標準有限Frobenius四窓では、全射影の直線ファイバーの中心は有限個である。二直線の積があれば長さ9で250以上となる。
[証明](../sections/rectangle_paths.tex)・[検算](guides/rectangle-paths.md)。この結果だけでは孤立した中心を排除しない。


## 五中心商と内部次数の明示的上界

五つの四次中心元に多項式関係があり商の長さ12が消えれば、二次双対barの内部次数51以下の対角集中は全次数AS性と同値。有限Walsh部分で四次中心が五次元なら商の消滅だけを追加すればよい。
[証明](../sections/five_central_bar.tex)・[検算](guides/five-central-bar.md)。全窓に対する次数51の主張ではない。


## 順次正規四元の次数和による判定

二・四頂点の順次正規四元商では、打切りの最上次元と片側ソクルを確認後、半和未満の二項和の直前で合計次元が標準値以下であることがAS性と同値。検査は高々三次数。
[証明](../sections/normal_profile_three.tex)・[検算](guides/normal-three-coefficients.md)。右自由分解への持上げを逆自己同型に訂正し、通常の右作用への同型を明記した。


## 軸と四因子の共通の経路判定

対称軸を持つ標準有限Frobenius四窓と三割平面の四因子の和集合では、全次数AS、多項式増大、全始点で長さ18の経路次元が1330以下、内部次数18のbar対角集中は同値。
[証明](../sections/axis_growth_dichotomy.tex)・[検算](guides/axis-growth-dichotomy.md)。四辺有限で有軸なら既存の長さ15も使える。


## 両対称枝の経路長による認識

標準有限Frobenius四窓の両対称枝で、両始点の長さ13の経路次元が560以下なら、かつそのときに限り全次数AS。四辺有限なら長さ11で364以下と同値。
[証明](../sections/reflection_short_paths.tex)・[検算](guides/reflection-short-paths.md)。一般の四窓のbar打切りは別問題。


## 主原稿と台帳の参照

全原稿の定理・補題・命題・系と台帳の参照網を検査し、11件の参照を訂正。無標識の71件を含む8764節点、25579辺で循環なし。水平族の計算を補い834群を照合。
[検査手順と範囲](guides/manuscript-links.md)。定理の仮定と証明内容の検証は別に行う。


## 一辺の対合と非自明な安定群の上界

非自明な射影安定群を持つ全添字保持類は十三母数以下。30節点四次三様体型の周期二の十四母数候補は一般に自明な安定群を持ち、四辺有限なら巡回四次商が二十五次元以上。
[証明](../sections/nontrivial_inertia.tex)・[曲面の検査](guides/balanced-edge-surfaces.md)。
通常成分表には依存しない。周期二の素因子については必要条件である。


## 正次元の対称群と周期別の代表次元

正次元の添字安定群を持つ類は引戻し成分の外で五母数以下。通常逆像が一次元の底も五母数以下。周期別の最大母数9・14・15を通常成分表なしで証明。
[五母数](../sections/positive_inertia_five.tex)・[周期別](../sections/graded_period_modality.tex)・[検算](guides/positive-inertia-five.md)。
固定as4の二百七十七成分の内訳はこの議論の入力に含めない。


## 通常最高直線の最小射影

通常最高直線から全通常AS点の軌道特殊化を同時に判定する一般の線型射影には26個の一次式が必要十分。添字付き側の32個と区別する。
[証明](../sections/ordinary_linear_minimum.tex)・[厳密検算](guides/ordinary-linear-minimum.md)。
下界は共通の一般射影に対するもの。


## 軌道特殊化を保つ一般の線型射影

全AS点の軌道特殊化を射影後の閉包の包含で判定する一般の一次式は、一辺の十二次式で32個が必要十分。通常最高直線では26個以上33個以下。
[証明](../sections/orbit_linear_centers.tex)・[厳密検算](guides/orbit-linear-centers.md)。
任意の特殊な中心や区分的な座標数には下界を課さない。


## 軌道閉包の分離次数

通常同型と軌道特殊化は最高直線の四次表示で分離次数4^15以下。一辺の十二次式と通常の関係の外積には階数一での消滅を使い、安定群の次数を含めた軌道次元別上界を得る。
[証明](../sections/orbit_degree_bounds.tex)・[整数検算](guides/orbit-degree-bounds.md)。
通常側の35評価、25評価と二次式には通常関係空間の次元24の内部証明を使う。


## 固定 as4 の原始四乗根の検算

[通常側三本と添字付き側への接続](guides/as4-primitive-replay.md)を両符号で検算した。
入力の識別子と範囲は [検証記録](validation.json) の as4_primitive_replay にある。
通常分類の独立監査は未了。

### 有理 I 点での標数零の平滑化写像

[固定コードの二本を追加した再現手順](guides/as4-rational-jet.md)で
`verify_moduli_quarter_large_bases.py` の全検査と、共役を含む接点の検算を分けた。
四次の最高直線は長さ18の入力から再構成し、通常側の六関係との一致を確認する。
[平滑化定理と自由点対の系](../sections/hesse_image_component.tex)には
外積の接条件と五従属変数の消去を使う Q(i) 上の検算を追加した。
係数共役で両符号を得る。通常側の横断親認識と全次数 AS の依存は従前通りである。

## 特殊点の自己双対イデアルと積の共通核

三検査の開集合で長さ8の四元商が標準次元なら、ASかつ四元商有限であることは一始点の長さ5、6、7のいずれか一つで相補長との積が片側に共通核を持たないことと同値。不合格時には長さ1から11に限られる自己双対両側イデアルがある。
[証明](../sections/finite_failure_ideal.tex)・[検算](guides/finite-failure-ideal.md)。
固定した四元が不合格でもAS点の悪い方向の場合がある。


## 離散付値環上の中央対合と捩れ

三検査の開集合は既知の非AS四因子と交わらない。離散付値環上で四始点の中央八行列の最大指数eは共通で、四中心商の全次数の捩れを一様化元のe乗が消す。局所係数の付値は長さ12の捩れ長の44倍と中央行列式の付値の和となる。
[証明](../sections/finite_failure_smith.tex)・[検算](guides/finite-failure-smith.md)。
正の最大指数の実現は未確定である。


## 方向の斉次式と中心像の分離

三検査の開集合で次数63の巡回汎関数を正則に作り、中心像が四次なら688乗、二次なら1376乗に比例し、非ASなら恒等零となる次数2752の斉次式を得た。四次式のグラフ閉包上で非AS逆像を一つの局所方程式で切れる。
[証明](../sections/finite_failure_volume.tex)・[検算](guides/finite-failure-volume.md)。
グラフ上での主張であって、底自体でのCartier性は未確定である。


## 巡回対合と非AS因子の方程式

三検査の開集合で一始点の巡回対合の階数44から全始点の正則性を判定し、非AS因子の台を切る係数イデアルを与えた。四元の共通零点を仮定せず、低次数ソクルの消滅から完全対合を次の始点へ伝播する。
[証明](../sections/finite_failure_cyclic.tex)・[検算](guides/finite-failure-cyclic.md)。
係数イデアルの既約分解や根基性は主張しない。


## 三検査の開集合での純性

有限Walsh部分の全AS点を含む長さ12以下の三検査の開集合では、非AS集合は空または純余次元1。余次元2では経路の底上の捩れを割り、交代和の五つの持上げから一様な四元を選び、長さ8の関係を下方に伝播させる。
[証明](../sections/finite_failure_purity.tex)・[検算](guides/finite-failure-purity.md)。
検査が落ちる閉集合の余次元と非AS因子の全決定は別問題である。


## 長さ八の開集合と余次元二

有限Walsh部分で長さ8まで各始点の経路次元が標準値なら、非AS集合の全既約成分は余次元2以下。余次元3では四の倍数の経路の表示を先に延ばし、二文字評価で四中心の関係を排除した。
[証明](../sections/finite_failure_corner.tex)・[検算](guides/finite-failure-corner.md)。
長さ8までの一致を全次数の正則性の十分条件とはしていない。


## 非AS集合と短い経路の増加

有限Walsh部分で非AS集合の既約成分の余次元が4、5、6なら、それぞれ長さ8、7、6までに経路次元が増加する。特殊点を含む長さ12までの表示を延ばし、五中心の交代和の比較に必要な五か所だけで完全性を示した。
[証明](../sections/finite_failure_short.tex)・[検算](guides/finite-failure-short.md)。
余次元3以下にはこの上界を用いない。


## 非AS集合の余次元上限

有限Walsh部分で非AS集合の全既約成分は余次元6以下。五中心複体の相補長の延長と両側分解を使い、独立な五中心の交代サイクルで余次元7以上を排除した。
[証明](../sections/finite_failure_alternation.tex)・[検算](guides/finite-failure-alternation.md)。
余次元6以下での成分の決定は別問題である。


## 非AS集合の余次元

有限Walsh部分の非AS集合の既約成分の一般点で、四中心で有限商を持てば余次元は5以下。余次元7以上なら五中心は代数的に独立で、長さ12で五中心商が消え、折り畳みはその五変数多項式環上有限でGK次元5となる。
[証明](../sections/finite_failure_codimension.tex)・[検算](guides/finite-failure-codimension.md)。
余次元7以上の成分の実在や、既知の四因子による被覆は主張しない。


## 交代階数4の通過成分

交代階数4の二次因子型では常に二捩れ点付き楕円四次型が通り、二平面の和でのみ二次錐型も通る。グラフ開集合から来る十二次像の非正規値で、両成分の交叉の被約像は次元13と11の二成分からなり次元10で横断的に交わる。
[証明](../sections/edge_quadric_four_support.tex)・[検算](guides/edge-quadric-four.md)。
全AS域での二成分の交叉と、非正規値への制限を区別する。


## 交代階数2の通過成分

交代階数2の二次因子型の全AS点で通過成分を三階数と交代項から決定した。多項式点での階数一の補正の錐には、六成分の交叉イデアルがPoisson側の線型写像からそのまま引き戻される。
[証明](../sections/edge_quadric_support.tex)・[検算](guides/edge-quadric-support.md)。
交代階数4の部分の所属とは区別する。


## 十二次像の非正規値

十二次像でグラフ開集合から来る非正規値の閉包は二つの14次元成分の和で、交叉は滑らかな13次元である。共通判別式で全AS値を識別し、頂点での正規化の一次不足100とPoisson六成分に共通の二次関係35本を決定した。
[証明](../sections/edge_quadric_images.tex)・[検算](guides/edge-quadric-images.md)。
対象はグラフ開集合から来る非正規値の閉包である。


## 十二次形式の正規化

全六平面の外枠商は十二次像の正規化であり、非ASの有限辺でも局所同型である。多項式点を通る六成分の十二次像の被約射影接錐は対応するPoisson成分の二次Veronese像で、各接錐は一般点で長さ2となる。
[証明](../sections/edge_twelve_cones.tex)・[検算](guides/edge-twelve-cones.md)。
各成分の接錐の一般長さと、外枠商からの有限射のファイバー長は別である。


## グラフ開集合の一辺による表示

標準有限Frobenius条件とグラフ条件の開集合全体が一辺の局所閉部分への主束となる。全十七成分と交叉を降下し、非AS点も含めて添字保持同型・周期・軌道特殊化を一辺の十二次行列式で判定する。
[証明](../sections/graph_open_edge_quotient.tex)・[検算](guides/graph-open-edge.md)。
十二次形式による点の分離とスキームの同型は区別する。


## 薄い指標上の八次対合と十二次の復元

有限30節点四次三様体型の非AS因子外で薄い単純に付随する全閉路の跡が正則に延びる。八次対合の階数は1,2,3,4,5,6,10の七通りで、指定点と対合から薄い因子、十二次までの跡から半単純表現が復元できる。
[証明](../sections/finite_thin_trace_pairing.tex)・[行列単位の検算](guides/finite-trace-pairing.md)。
非AS点で中心指標上の全単純を列挙したという主張ではない。


## 薄い基点の排除と小さい単純の特殊化

有限30節点四次三様体型から非AS因子を全て除けば延長した五中心は全ての薄い指標で基点を持たない。単純表現の特殊化の強連結性と各頂点次元3以下での四文字跡の有界性を用いる。
[証明](../sections/finite_thin_basepoints.tex)・[倍率と組成因子](guides/finite-thin.md)。
薄い指標上の主張であり、全単純上の基点の不在や中心有限性は結論しない。


## 四次の跡と薄い中心指標の線型包

有限30節点四次三様体型の全AS点で隅の四次の被約跡は点環への評価を経由し、薄い中心指標のスキーム像は射影四空間を張る。非AS因子を除けば五中心とこの分解は延びる。既知四因子の一般点も評価階数5を満たす。
[証明](../sections/finite_trace_splitting.tex)・[有理標本](guides/finite-trace.md)。
全ての非AS因子を除くという主張で、既知四因子による非AS集合の被覆は仮定しない。


## グラフ条件の開集合の全成分

標準有限Frobenius条件とグラフ条件の開集合には全次数判定前から十七成分しかない。四辺有限部は被約な二成分で、交叉は滑らかなアフィン次元74、交叉外では局所完全交叉である。
[証明](../sections/finite_frobenius_ambient.tex)・[入力の照合](guides/finite-ambient.md)。
非AS点の排除には別の判定を要する。非有限部の局所完全交叉性は主張しない。


## 共通三割線の直接排除

四辺有限の標準有限Frobenius窓の射影同定できない反対二位置で、台の局所環が曲線状の長さ3の部分は同時に直線に入らない。二つのスクロールの評価核で直接示し、曲線状の印の四式と二次の法方向の判定から余因子軌跡の仮定を外す。
[証明](../sections/opposite_trisecant_scroll.tex)・[検算](guides/opposite-trisecant.md)。
余因子の諸結果を別に保持する。一般被約性までの全ての依存を外したとの主張はしない。


## 四辺有限の一辺定理

四辺有限の標準有限Frobenius窓で全始点の四次経路次元は35。一辺からの復元、同型、最小周期の判定が非被約でも成立し、補完に適合する規格化根は台の点数をsとして被約な2^(s−1)点。全次数AS認識は別に行う。
[証明](../sections/quartic_two_sites.tex)・[検査](guides/finite-edge-rigidity.md)。
純関係を持つ長さ六の別枝はこの定理の外にある。


## 平面点の微分と小行列式の余長

四辺有限の標準有限Frobenius窓で四次余剰があれば全非単純点は接次元2で局所Hilbert関数の最大値2。非単純点間の第一Extグラフは次数1以下で、その孤立点は三重根型に限る。動く中心の外積から一辺の補完を判定する。
[固有方向の選択](../sections/planar_edge_rigidity.tex)・[記号検算](guides/planar-edge-rigidity.md)。
四次余剰はAS窓にはなく、これらの必要条件をAS点の存在や分類の尽性と混同しない。


## 有限辺の無限小中心と五関係

四辺有限の標準有限Frobenius窓で接次元1の点、または単純点と反対切断階数2の異点があれば一辺補完は残る枠を除き一意で全始点の四次経路次元は35。余剰候補は全点が接次元2か、局所長18または19の平面点と単純点だけである。
[無限小中心による復元](../sections/infinitesimal_edge_rigidity.tex)・[再現と残余](guides/infinitesimal-edge-rigidity.md)。
被約の場合の射影の比較を双対数上に移す。四次の余剰がないことだけから全次数ASは結論しない。


## 被約有限辺の剛性

四辺有限で被約二十点を持つ標準有限Frobenius窓では全始点の四次経路次元が35である。一辺から残る二枠を除いて一意に補完され、移動も一辺で比較できる。全次数ASは別に判定する。
[射影の比較](../sections/reduced_edge_rigidity.tex)・[二つの検算](guides/reduced-edge-rigidity.md)。
一つの固定辺で射影補完の全体を扱う。全次数の認識と大域被覆の証明は引き続き別に管理する。


## 二印による補完核の四変数化

許容二印のある有限Frobenius窓で48変数の線型補完核を二行二列の一行列に埋め込んだ。被約な二十点なら四次経路次元は全始点で35以上38以下。二印による排除の二箇所で四次次元35を不要にした。
[補完核](../sections/finite_two_simple_marks.tex)・[未規格化の検査](guides/two-mark-completion.md)。
三角形の重なりの次元上界25では、[隣接二組の復元](../sections/finite_two_mark_overlap.tex)に
この単射を使える。被約性、二印の選択、全次数の認識は別に検証する。


## 二印を保つ同型と有限固定群

有限四辺で許容二印を個別に固定する射影群は有限なら位数8以下。被約二十点では有限性は自動で、二印ごとに二倍率と二行列で添字保持同型と一移動を列挙できる。
[証明](../sections/finite_two_simple_marks.tex)・[指標の確認](guides/two-mark-stabilizer.md)。
上界は二点を個別に固定する部分群に対するもの。通常類はさらに共役で割る。


## 有限成分の一般被約性と階数評価

一般有限成分からの長さ三の印の排除で、隣接対の四本の一次式と角での二行列を抽出。階数層の次元評価を基本変形と線型空間の被覆から導いた。
[証明](../sections/finite_generic_reduced.tex)・[抽出の再現](guides/long-site-ranks.md)。
両組が動く辺では四段目の比例条件は不要。非零頂点では最高次部と四段目の条件を併用する。


## 片側の評価と分類の証明経路

二切断での片側評価から任意の底上で点グラフを同定。十七成分の被覆から全域AS開性と有限四辺の認識定理への参照を除き、必要条件と十分条件を分けた。
[相対点グラフ](../sections/one_sided_cubic_test.tex)・[論証の入口と検査](guides/core-routes.md)。
全入力判定の十分性、既にASである対象の成分被覆、全成分での通常類の比較を分けた。
参照の閉包は明記した辺に限られ、暗黙の全入力や数学的正しさを保証しない。


## 薄い拡大と直線スキームによる復元

四次中心切断の二矢商で点を持つ二次元の尾を薄い拡大の線型系で分類。Clifford型では非被約な直線スキームからも添字保持類を復元し、吹き上げの滑らかさを点対応で判定した。
[証明](../sections/pair_point_extensions.tex)・[五つの有理例](guides/pair-extensions.md)。
Reye合同の構成自体は古典的である。ここでは既存の滑らかさの仮定を持ち込まず、
退化を含む評価核と添字保持類の関係を直接証明した。先取性は未確認。


## 二矢商の五型と単純加群

斉次中心四元で有限に切れる標準AS窓で二本の矢の商の五つの次元列を四次までで判定し、二次元の尾の左右双対と、四次中心切断で点を持たない場合の単純加群との対応を得た。
[証明](../sections/pair_quotient_profiles.tex)・[二つの鉛筆](guides/pair-profiles.md)。
五型は同じ有理Walsh窓で全て生じる。最終行だけでは単純性を意味しない。


## 中央方程式と斜体の増分四

二本の矢の商の成長と三本の矢の剛性により、両端を二次元以上残す積の増分は四以上。全始点の中央方程式は射影三空間探索で130変数、直線探索で190変数以下。
[証明](../sections/middle_arrow_four_growth.tex)・[整数検算](guides/arrow-growth.md)。
ここでの増分四は四辺有限、両対称化不能で、標準ASかつ指定中心切断が有限となる場合の
矢空間に対する主張である。一般の斜体の四次元部分空間に対する主張を仮定しない。


## 有限中心切断と巡回跡

標準四頂点での有限中心切断の対称跡を証明。中心冪から相対跡と対称な極小表示を復元し、全次数判定の中央方程式を一始点に集約。
[証明](../sections/cyclic_middle_trace.tex)・[検算](guides/cyclic-middle.md)。
四次パラメーターの両側双対は既に [中心の二分](../sections/central_cut_center_dichotomy.tex)でも使用。
ここでは一般の次数にも冪商から直接導く。外部の通常分類を使わない。


## 合流表の全通常逆像

合流表の十八類で十六通常成分に限らない全逆像を記述。交換移動の孤立した共役類、可換背景の単冪とJordan重複を含む。
[証明](../sections/large_merger_fibres.tex)・[検算](guides/merger-fibres.md)。
始域の限定を外し、内部の一移動対応を適用。外部の通常成分総数には依存しない。


## 通常十六成分からの合流表

十六通常成分の全128類は境界込みで添字18類に合流。各類を通る全成分を決定し、全通常ファイバーの有限五例と無限十三例を区別。
[証明](../sections/large_order_merger_table.tex)・[検算](guides/large-mergers.md)。
通常側の始域は直下の十六成分。添字側の所属には内部の全点判定を使い、通常分類の尽性を仮定しない。


## 通常十六成分の復元と境界

通常分類で既知の剛性十六軌道を内部でも復元。各通常成分の被約閉包は三係数の随伴束で互いに素。境界込み通常128類、開軌道の添字像は六類。
[証明](../sections/large_order_components.tex)・[検算](guides/large-components.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f から
papers/as4-moduli.tex（blob 20ab871c28532d2cc0c2bba63bdf557d78eed6f0）の
一般族表11137行の件数を再照合。通常源ガイドで欠けていたblob末尾の0を補った。
件数は既知であり、固定出典の全証明の監査や新規性の判定は含まない。


## 全忘却ファイバーでの中山位数

全有限忘却ファイバーで線型中山位数は最大28。射影通常自己同型群にトーラスがなければ有限位数12超は全通常十四類で尽きる。全ファイバーで位数の三分法を得る。
[証明](../sections/global_large_orders.tex)・[整数検査](guides/global-orders.md)。
正次元トーラスが現れると有限位数だけでも非有界となる。


## 三次元接点での全通常表示の大位数

有限四辺で接次元三の点があれば全通常表示の線型中山位数は最大28。12超は通常十四類、添字五類。最大値の窓は局所二乗零指標の二類。
[証明](../sections/flag_large_orders.tex)・[検算](guides/flag-orders.md)。
添字類内の最小中山位数の一様上界8とは異なる。


## 局所二乗零の薄い指標と二つの向き

有限辺Walsh通常四次で薄い指標の局所二乗零像は量子三角形の二類に限る。中心は共通のKlein四次式型で指標像は唯一の三重点の一次近傍。各々の通常表示は五類。
[証明](../sections/thin_klein_quartic.tex)・[検算](guides/thin-klein.md)。
偏極中心にこのスキーム像を付けても添字保持類を分離しない。


## 薄い指標像と九方向判定

有限辺のWalsh通常四次で薄い指標のスキーム像は特異部分に入り長さ三以上。中心商によるAS認証は最大九方向、台が二点以上で七方向。
[証明](../sections/thin_scheme_directions.tex)・[検算](guides/thin-scheme.md)。
方向数は有限スキームを求めた後の商検査の回数である。


## 整節点の閉代表と埋込み四次の通過成分

四つの印を除いた埋込み四次は長さ一から二への唯一の真のAS特殊化で同型類を合流させず最小周期と全通過成分を保つ。整節点D=-1の極限は固定二次曲線を持つ。
[証明](../sections/nodal_digon_limits.tex)・[検算](guides/nodal-digon.md)。
二角形の二次式の判別式と全通常表示を含む。


## 接点から二重二次曲線への特殊化と全軌道

純二重二次曲線（二二次完全交叉、四移動の固定長二）は接点交換型と同じ開平面で全て閉軌道。各接点型の軌道境界は同じ母数の一軌道のみ。
[証明](../sections/tacnode_ribbon_limits.tex)・[検算](guides/tacnode-ribbon.md)。
通常像閉包の判定には二捩れ点付き楕円四次型での閉代表の定理を使う。


## 四次の接点交換型の全軌道

四次の接点交換型（固定長一、接次元二）は二母数の開平面で重複なし。一移動は符号反転。固定直線で通常二類、他は最小周期二。
[証明](../sections/tacnode_quartic_orbits.tex)・[検算](guides/tacnode-quartic.md)。
全次数認識は内部の点グラフ判定を使う。通常表示の個数にも外部の成分表は不要。


## 全交叉への周期像閉包の制限

最小周期がjを割る点の集合（j=1,2,4）の閉包は全64閉集合への制限と可換。閉代表の周期だけで閉包を判定できるのは順に61,63,64個。負・Walshの通常像閉包は既約62次元。
[証明](../sections/period_closure_restriction.tex)・[検算](guides/period-closure-restriction.md)。
点自身に一移動がある条件とは異なる。閉包は標準AS域で取り、集合としての等式である。


## 二捩れ点付き楕円四次型での通常像閉包の全点判定

二捩れ点付き楕円四次型内の通常像閉包は閉代表が周期1の全点であり、二因子の和。全通常像を閉じてから交わしても同じ。疎な印と動く印、高対称な流入を含む。
[証明](../sections/negative_ordinary_total.tex)・[検算](guides/negative-ordinary-total.md)。
点自身に一移動がある条件とは異なる。閉包は標準AS域で取り、集合としての等式である。


## 二捩れ点付き楕円四次型の通常像閉包の全因子

二捩れ点付き楕円四次型で通常像閉包の因子は二つ、非閉軌道閉包の因子は一つ。一般の一差零の商点上で全軌道と通常逆像を決定。
[証明](../sections/negative_ordinary_divisors.tex)・[検算](guides/negative-ordinary-divisors.md)。
四位置で飽和した後の次元を使う。低次元成分の排除は上の全点判定による。


## 二捩れ点付き楕円四次型の通常因子の交叉

二捩れ点付き楕円四次型の交差ブロック階数1の表示上で二つの周期1因子の交叉を決定。安定群増大と一致し、通常表示ごとの到達性も分類。
[証明](../sections/exchange_corner_contact.tex)・[検算](guides/exchange-corner-contact.md)。
全薄係数非零の階数1表示上の判定であり、交叉の閉包全体や他の因子の不存在は仮定しない。


## 負交換両端の通常逆像

負交換表示で両端の通常逆像とtwistを分類。通常像閉包との違いはz=c=0かつp(2b+p)≠0で、固定軌道からの特殊化と区別した。
[証明](../sections/exchange_end_lifts.tex)・[検算](guides/exchange-end-lifts.md)。
負交換表示には D≠0 と各端点での標準AS条件を課す。成分閉包にある表示外の点への拡張は含めない。


## 六十四閉集合の周期と負・Walsh交叉の三座標

64閉集合の一般周期は1,2,4が57,6,1個。通常像の閉包に含まれるものは全点が通常。負交換表示の有限群商と交叉因子を決定し、交叉の一般域の三座標で通常逆像を分類。
[証明](../sections/incidence_generic_periods.tex)・[検算](guides/incidence-generic-periods.md)。
交叉の両端 z=−1,0 は別座標。一移動と添字類を決定。三座標の範囲は zD(z²−1)≠0 の負交換表示。通常像の閉包との比較は六十四閉集合それぞれの包含についてである。
[再計算](guides/proof-links.md)の823群825コマンドを照合。外部as4の全計算の実行や論証の全検証とは区別する。


## 有限辺の多重点等号の範囲

任意の有限辺で次数2m・重複度mの切断環を決定。被約なら唯一の例外は六平面の三重交点、非被約なら二重点十個で添字5の生成元もある。
[証明](../sections/finite_edge_extremal.tex)・[二重点の照合](guides/finite-edge-extremal.md)。
純関係を許す一般入力では消滅自体にも例外がある。前項の交わる直線の例とは別で、標準ASの排除には影響しない。
非被約例を全例とは主張しない。一般の場合も各指定次数で有限個の単項式に帰着する。


## 有限辺の片側判定と純関係仮定

有限辺から二位置先の片側評価だけで隣辺の有限性が従う。出発辺で純関係を除き残る位置で単射なら逆も成立。四点直線の主張の仮定を訂正。
[証明](../sections/finite_forward_transfer.tex)・[検算](guides/finite-forward-transfer.md)。
[多重点評価](../sections/finite_edge_symbolic_powers.tex)の直線の互いに素性、全曲面での支配性とそれを使う消滅証明には非零純関係の排除を明記した。
前二者には有限辺だけで反例がある。消滅自体の反例は主張しない。標準AS窓と二窓五点判定では既にこの仮定を満たす。


## 通常成分の交叉を保つ出発点

任意の通常成分交叉の添字像は射影四乗の位数が7以下の表示だけで尽きる。全所属と一回のtwistの隣接先を同時に保つ。
[証明](../sections/graded_intersection_anchors.tex)・[全支持検査](guides/graded-intersection-anchors.md)。
任意の通常成分の交叉に適用する。固定as4全成分表の尽性を使わない。
各像の交叉と交叉の像の一致は仮定しない。
交叉成分の射影スペクトル像次元ごとの上界は内部で証明し、六十三成分への適用に限り既存の動く通常成分の集計を用いる。


## 通常成分の特殊ファイバーと支配表

通常成分の特殊ファイバー次元を二つの群次元の跳躍で評価。全てで通常類が有限となる条件は一般の通常射影群が有限であること。支配31成分のうち19成分が該当。
[証明](../sections/graded_special_fibres.tex)・[集計](guides/graded-special-fibres.md)。
支配する通常成分の二分は内部の支配表で決まる。固定as4の成分表と一般群の認定を
仮定した場合の全通常成分での該当数207は区別する。


釣り合い型 (2,4,3,5) の四点枠に関する補足。向きの判定と同じ外部入力の
[局所検査](guides/graded-special-fibres.md)で両切断とも四点のJacobi階数6、
接核の正負次元の上界38ずつを確認。標数零での全接次元76と滑らかさは
従来の五次混合型の有理点の証明に依存する。

## 通常表示の三変数の族

固定添字類の全通常表示を三変数以下のトーラスとアフィン空間の積から生成。基底付き逆像一成分に175族以下。各トーラス変数の次数24以下、アフィン総次数14以下。
[証明](../sections/graded_fibre_charts.tex)・[検算](guides/graded-fibre-charts.md)。
固定添字類ごとの主張で、出典の通常成分数やその全体のパラメーターは使わない。
族の像の重複は分類座標で除く。有限格子での消滅検査は存在判定に使わない。


## 部分的に枠を指定した代表

射影降下データと一位置の枠の下で代表の最小次数を決定。一辺の補完は円錐曲線の分裂と同値で高々二次。最大成分で反対二枠を一般に指定すると最小二次。
[証明](../sections/partial_frame_fields.tex)・[検算](guides/partial-frames.md)。
既知の四元数の共通分裂条件を直接導く。最大成分で反対二枠を指定する場合の下界には、
四位置の交換子と滑らかな固定点を使う。一辺を指定する場合の最適性は未決定。


## 射影安定群の成分群と有限忘却ファイバー

極大トーラスを含む一位置の対角群の商は位数16以下。成分群の共役類数と有限忘却ファイバーは256以下、正次元安定群では184以下。通常twistの有限距離は369以下。
[証明](../sections/component_group_classes.tex)・[数値検算](guides/component-classes.md)。
一辺の延長と有限安定群の最大位数を利用する。有限部分群の三次元射影表現の分類表や
通常源の成分数を使わない。上界の最適性は主張しない。


## 二固有値での通常次元の直接評価

半単純中山が位数8で二固有値なら、通常関係は次元23以下。三文字の両端の制約から直接評価し、最大二成分の証明を固定as4との鉛筆比較から分離。
[証明](../sections/eighth_two_bound.tex)・[補助検算](guides/eighth-two-bound.md)・[出典経路](guides/dihedral-recovery.md)。
中山の巡回式と純テンソルの排除を使う。位数八の全成分数と固定as4の鉛筆との照合は必要ない。
通常位数八の二平面の一般安定群は通常表示内で計算し、添字像の一致を別の系とした。
通常源の全成分表に関する固定出典と仮定は維持する。


## 最大成分における代表の定義体

最大成分の一般類の四位置の指数4、四関係の指数2。代表の共通分裂次数の最大公約数4。標識体内の最小次数20、順序なしの部分集合は奇数個で分裂。
[証明](../sections/walsh_representative_fields.tex)・[検算](guides/walsh-representatives.md)。
通常成分表は用いない。既存の二十点の全対称モノドロミー、四移動の恒等性、
Walsh滑らかな固定点の標数零への持上げを使う。
射影空間の降下、中心的単純環の行列環表示と二重中心化定理、交代群の単純性は標準事実である。
個別の射影作用と分裂次数への適用を主稿で証明する。


## 二面体軌道からの添字保持類の復元

一移動と反転を忘れた一軌道から、全添字類を三回以下の平方根で復元。Walsh一般点では位数八の二面体拡大で三回必要。全点分類の座標と通常成分表の依存を分離。
[証明](../sections/dihedral_class_recovery.tex)・[検算と出典監査](guides/dihedral-recovery.md)。
有限群の平均化、補間、有限自己同型群の固定体定理を用いる。
定義体上で関係行列の代表まで取れるとは主張しない。
通常最大次元とその成分数を仮定する三箇所では、仮定を数値と個数に限定した。
これらは ordinary-dimension-internal と ordinary-maximal-internal で内部的に満たす。
非スカラー中山の次元評価で位数八の直接上界を使い、固定入力への参照を分離した。
固定as4の成分表は graded-source-totals の全通常成分の再集計で別に仮定する。


## 非安定なPI点と頂点拡張の消滅

非安定な全AS窓では折り畳みのPI性と中心有限性が同値。有界PI部分の非Noether点は安定部分に閉じ込められ、Noether点では共通閉軌道により指数と中心級数が一致。
[証明](../sections/torus_pi_descent.tex)・[有限範囲の検算](guides/torus-pi-descent.md)。
三重の場合だけ三生成二次三次元AS正則代数のNoether性を既知定理として用いる。
Artin, Tate and Van den Bergh, *Some algebras associated to automorphisms of elliptic curves*,
The Grothendieck Festschrift I, 1990, pp. 33–85。今回の原典再照合は未了。
一般行列のtrace環については prime_trace_specialization と同じ有限生成性を使う。
重み付きの両端からの経路計算と非安定部分への降下は本文で証明する。新規性は未判定。


## 素な特殊化と有界PI次数の検査

有界Noether PI部分で頂点指数と全中心Hilbert級数の値は有限個で各層は開閉。一隅が素なAS特殊化でも保存される。指数上限uの検査を経路長64u³以下に短縮。
[証明](../sections/prime_trace_specialization.tex)・[数値照合](guides/prime-trace-specialization.md)。
行列代数の長さに対する標準語・部分語の方法と一般行列のtrace環の有限性を使う。
行列の語長評価自体の新規性は主張しない。全次数判定には既存の中心指標の安定群の整除と片側有限判定を使う。
30節点四次三様体型の有限四辺での相対trace環の証明に、分岐後の組成列の分離と
Formanek–Jategaonkarの有限中心化拡大の降下の直接証明を補った。


## 二ブロックの全形式環と最小階数の通過成分

二ブロック対称型の全形式環を決定。反対階数6の全通過成分と枝数が判明。対称型では三ブロック以上でのみ周囲が非被約で冪零指数は3。
[証明](../sections/two_block_germs.tex)・[混合項の独立検算](guides/two-block-germs.md)。
二ブロックの次元下界には中央・純平方の各大域成分の証明を直接使う。
支持数一で冪零根基の二乗が残るのは四母数Ore枝の中の三母数部分である。
既存の零化イデアルの式を保持し、その幾何学的説明を明確にした。


## 階数七の分離と最小階数の接空間

反対階数7はAS内で閉。階数6近傍で八次小行列式は七次小行列式イデアルの二乗。対称完全交叉型の全接次元と三次曲面鉛筆型・Sklyanin型への所属を同時直交分解で決定。
[証明](../sections/minimal_rank_normal.tex)・[独立検算](guides/minimal-rank-normal.md)。
接次元から局所次元は推定しない。楕円八次被覆型が近傍を占める主張には
有限群作用の完備局所環での自明性を使う。階数七の存在は未判定。


## 転置比較と双楕円七次曲線型の滑らかさ

転置比較は零、対向二つ、四つのいずれか。四比較の部分は次元74,65,58,45の四成分の非交和で正規。双楕円七次曲線型自体は全AS点で滑らか。一比較以上では六成分で三枝は共通因子に沿って交わる。
[証明](../sections/transpose_patterns.tex)・[核と接空間の有理数計算](guides/transpose-patterns.md)。
三交換子の各中心と一辺からの復元を使う。正の交代次元で必要な有限消去は
中心二文字の三類と多項式の一類である。七次全点の接空間上界には標本を使わない。


## 最小反対階数の尽性

最小反対階数は対称完全交叉型と可換多項式型で尽きる。両型は三切断階数六のAS部分で滑らかな開閉部分。指定辺の二行列だけで定義イデアルも復元。
[一辺の復元による証明](../sections/minimal_opposite_stratum.tex)・[二行列の検算](guides/minimal-opposite-stratum.md)。
この層の分類と通常逆像は外部の通常成分表にも十七成分の被覆にも依存しない。


## 最大通常成分と九母数の像の内部証明

復元の比例例外を排除。最大通常成分は24次元二つ、周期一の最大添字像閉包は69次元二つ、通常九母数の族の閉包は引戻しを加え三つ。通常分類の成分表を仮定しない。
[証明](../sections/minus_proportional_exclusion.tex)・[全係数検算](guides/minus-proportional-exclusion.md)。
通常成分数のうち最大次元での個数、九母数の周期一像の尽性、通常九母数の三族についても、
以下の外部仮定に代わる内部証明がある。通常分類の全成分表・全終端の独立検証とは区別する。


## 通常次元と十座標の内部証明

基底付き通常関係は次元24。全通常類と最小周期一の添字類は各九母数、最小の構成可能座標数は各十。固定as4の通常成分表を要しない。復元の比例例外は上の節で排除した。
[証明](../sections/minus_overlap_bound.tex)・[検算](guides/minus-overlap-bound.md)。
下の外部依存に関する記述のうち、通常次元24と十座標の十分性は内部証明で置き換わる。
最大通常成分数と九母数を与える族の尽性についても上の内部証明を使える。
通常分類の全表や終端全般の独立検証ではない。


## 負恒等の三変数切断の例外

負恒等の一般三変数切断は滑らか既約十八次元。通常次元24以上の追加候補は三次重なりがあるか、切断像17次元で復元六式が階数四以上の一式に比例。
[切断の座標](../sections/minus_ternary_chart.tex)と[係数検算](guides/minus-ternary-chart.md)に外部の通常分類を用いない。
重なり零の領域では通常次元の上界24を得た。比例例外の排除と重なり非零の上界は未解決である。


## 通常表示の固定曲線の除去

固定曲線を持つ反転外のWalsh通常表示で中山がスカラーなら基底付き次元23以下。通常最大次元の残余は負恒等・固定部分有限・一般三変数制限が階数六。
[横断点の証明](../sections/ordinary_transverse_cut.tex)と[二文字計算](guides/ordinary-transverse-cut.md)は内部証明による。
通常成分の最大次元と個数の外部仮定を除くには、なお上記残余の上界が必要である。


## 通常関係の三変数制限

スカラー中山が負恒等でなく一移動が曲線を固定しないWalsh通常表示は基底付き次元23以下。三変数への制限で有限グラフの四次評価核条件を除去。
[証明](../sections/ternary_dimension_cut.tex)と[係数検算](guides/ternary-dimension-cut.md)は内部の結果だけを用いる。
通常次元の外部仮定を全面的に除くには、負恒等および固定曲線を持つ残余の上界がなお必要である。


## 通常次元の残余と一移動の局所跡

通常関係空間の次元24以上の成分はスカラー中山に限る。新しい最大候補は反転外のWalshで添字群有限、有限グラフなら指定指標の評価核が三次元以上。
[通常成分の上界](../sections/ordinary_shift_characters.tex)と[検算](guides/ordinary-shift-characters.md)には
固定通常分類の尽性を用いない。全域での次元24と最大成分数2を
独立に得るには同節の残余の上限23がなお必要である。
[固定版](guides/graded-source-totals.md)で照合した範囲は
`papers/as4-moduli.tex` 11080–11195行の通常Cliffordと負恒等一交換子が各24次元、
`research/proofs/MODULI_FINITE_SCALAR_SECTIONS.tex` の冒頭の三切断、
`research/proofs/MODULI_CY_FINITE_COMPLETE.tex` の定理
`thm:moduli-cy-finite-complete` が中山恒等かつ通常射影群有限で十四成分、最大23次元を与えること。
後者の証明の全依存は独立に再検証していない。新しい上界の証明にこの三入力は用いていない。


## 全同型類と忘却を表す座標数

全添字類を16座標、通常類を15以下の座標で一意に表し、忘却・周期・反転・所属・特殊化を復元。周期1と通常類には各10座標以上が必要で、通常次元24以下なら各10で十分。
[構成](../sections/class_coordinates.tex)は構成可能な座標を許し、独立の有限ラベルを数え落とさない。
[固定as4](guides/graded-source-totals.md)の通常次元上界を使うのは十座標での十分性。
十五・十六座標での構成、十座標の必要性にこの上界は不要。


## 通常類の最大母数と正次元安定群

添字保持安定群が正次元なら通常類の最大母数は9、等号は引戻しの支配成分のみ。全通常類の最大母数は基底付き全体の次元から15を引いた値。固定as4の次元表を使えば9で等号は三成分。
[証明](../sections/graded_positive_modality.tex)の正次元側、全体の次元差公式、
正次元忘却ファイバーの底の上限は通常分類の尽性から独立。
[固定as4](guides/graded-source-totals.md)の thm:moduli-complete による dim Y=24 と最大次元二成分を用いるのは
全体の数値と等号の尽性である。[単冪型の検算](guides/graded-positive-modality.md)は有理数上の線型代数。


## 全ファイバー代数・分岐と射影中心への作用

Walsh全AS点で長さ6の全対合から各ファイバー代数を復元。二次像は20点で中心元、計55点で分岐式を決定。移動と反転の射影中心作用は長さ5の五次元表現で区別できる。
[分岐](../sections/walsh_center_branch.tex)は一隅の中心と五中心商の相補次数差、
[中心作用](../sections/walsh_center_character.tex)は両側Koszul分解と滑らかなAzumaya部分での
行列Morita同型、通常のHochschild–Kostant–Rosenberg同型を用いる。
[検算](guides/walsh-center-six.md)は補間と量子例での符号。固定as4への依存の追加なし。


## Walshの中心像と一方向の検査

Walsh全AS点の四次中心像を長さ6の対合から復元。44次小行列式で像方程式の指数は四次28、二次12。商の検査は適応的に一方向で足りる。
[証明](../sections/walsh_center_six.tex)は四次中心の構造と中央関係の判定を使用。
二次像の分岐はこの復元に含めない。[量子例](guides/walsh-center-six.md)は独立な検算。
固定as4への依存の追加なし。


## 支配通常成分の反対操作

通常支配31成分の反対固定は9、一般通常類の固定は6。17成分の一般点で許す反転軸は両偶奇6、偶数のみ1、奇数のみ3、なし7。複比六直線型は全点で頂点を固定する反対合を持つ。
[反転軸](../sections/opposite_axes.tex)の追加単純表示と二鎖は内部の全点表を使う。
[一般点の証明](../sections/opposite_dominant.tex)は内部の支配表と反対操作同変なPoisson比較による。
[補助検算](guides/opposite-incidence.md)の有限列挙は全 h の証明を置き換えない。
固定as4の277成分のうち非支配部分の置換はこの結果に含めない。


## 反対窓と十七成分

反対窓は17成分のうち楕円型二対を交換し、他の13成分は各々反対合付き通常像と交わる。所属53・閉集合64・周期込み72は反対を同一視して51・62・70。
[反対操作](../sections/opposite_incidence.tex)は内部の十七成分表と各交叉、射影一移動を用いる。
[片側反転の照合](guides/opposite-incidence.md)では固定 as4 の通常表を使わない。
通常成分の置換は添字保持成分の置換から数え上げていない。


## 階数15の二つの全ファイバー

階数15の商曲面の二つの周期1点の全gradedファイバーは x=3/4 で2類、x=3 で6類。全8類で中山位数2、次数保存反対合を持つ。
[二点の証明](../sections/rank_fifteen_graded_fibers.tex)と
[厳密計算](guides/rank-fifteen-check.md)では、通常同型類を四窓の一移動から直接得る。
固定 as4 の成分数・分類の尽性をこの個数の入力にしない。


## 階数15の反対合

階数15で反対合の存在を完全判定。頂点固定は q=0、矢固定は p=0。周期1の二点で固有重複度3,1の反対合付き通常表示を構成。q の反転は全域で二コサイクル捻り。
[反対合の証明](../sections/rank_fifteen_signed_lines.tex)と
[成分ごとの恒等式](guides/rank-fifteen-check.md)は内部計算を使う。
as4 の通常同型分類から通常表示の一意性を推論していない。


## 階数15の二つの剰余水準

階数15で放物線側の除外水準と三次曲線束の水準を分離。標数3の有限体上で交点の次数を完全決定し、九元体では各放物線に次数1,2,3の閉点が7,4,3個。付値被覆の結論は維持。
[放物線](../sections/rank_fifteen_quadratic_parabolic_pencils.tex)の除外多項式を
[移送](../sections/rank_fifteen_signed_lines.tex)と照合する。水準の区別と
[有限体検算](guides/rank-fifteen-check.md)は内部証明であり、as4 の外部仮定を用いない。


## 固定基底での周期一の全成分と商

位数2で反対階数6,8を決定。滑らかな固定基底の周期一軌跡は補正空間で20成分、位数4自己同型が移動点を保つ場合は47成分。添字保持商では4,7成分、整節点で3成分。位数4の滑らかな基底の階数14の周期一の商は同じ二次商曲線。 三次元接点上の通常gradedファイバーは最大6類。全ての個数を実現し、6類を持つ窓は二つに限る。
[証明](../sections/flag_period_planes.tex)の成分数は基底を固定したもので、通常graded同型類の数とは異なる。
[整数行列と多項式の検算](guides/proof-links.md)を用いる。as4 の追加仮定はない。


## 三次元接点の反対階数と二次商

四辺有限な三次元接点は全特殊点でも所属成分が一意。位数4の三生成基底では反対階数は12,14,15で尽き、14を与える平面三次曲線は滑らかな場合に基底曲線の二次商となる。
[証明](../sections/flag_opposite_net.tex)で用いる二次商の写像と不変量は式から直接計算する。
[記号検算](guides/proof-links.md)では文字の巡回軌道を列挙し、積の関係の剰余と有理関数の恒等式を用いる。
as4 の固定入力に変更はない。


## 三次元接点の相対的な旗

辺の微分を同一列の反対位置の三行列で表示し、三次元接点と六組の二位置縮約が消える旗をスキームとして同定。有限Frobeniusの有限辺では旗の族が底へ閉埋込み。六次で階数83なら入力体上の被約一点、84なら空。
[微分と旗](../sections/finite_intrinsic_stability_test.tex)で反対位置には同じ点列の二点を使う。
[有限窓の半安定性](../sections/finite_window_semistability.tex)と
[三生成基底の被覆](../sections/maximal_tangent_classification.tex)を用いる。
Eagon–Northcott分解は最大小行列式イデアルが期待の高さ3を持つときに用いる。


## 十七成分の九切断による判定

十七成分の全所属と各被約成分の局所重複度を九つの有限代数の特性多項式で決定。共通チャートでは有理関数体上で各97変数以下。全射影閉包を判別する十七多項式の構成と次数上界も証明。
[有限射と重複度](../sections/nine_finite_sections.tex)では[一般被約性](../sections/local_component_test.tex)、
[次元と軌道次元](../sections/global_as_orbits.tex)と既知の孤立五成分を使う。
Thom–Porteous公式は標準的な次数計算に用いる。一般切断の特性多項式と特殊点での局所重複度の比較は本文で証明する。


## 指定四重直線商の表示間の比較

指定四重直線商の全AS持上げの同型と成分所属を決定。対称層は共鳴Bの零根、可換二導分の独立層は符号を除く一母数で全通常表示を計算。Jordan重複を含む残りは三変数判定と量子二平面。
[全層の比較](../sections/fourfold_line_classes.tex)では[位置剛性](../sections/global_component_coverage.tex)から
[共鳴の同型表](../sections/resonant_fiber_classification.tex)と[多項式窓のPoisson対応](../sections/polynomial_null_poisson.tex)に帰着。
[検算](../computations/verify_fourfold_line_classes.py)は四位置の単元小行列式と二つの対数極限を扱う。外部の商分類を仮定しない。


## 負交換と通常表示の正規元

負交換二平面で純四次を切る二方向は例外二表示を除いて可換な正則正規列。中山が原始四乗根スカラーの二表示では反可換となり、斉次正規元は次数が4の倍数で四乗は中心。最小次数4を実現。
[証明](../sections/negative_normal_degrees.tex)は[二平面の全通常表示](../sections/negative_shift_planes.tex)、
[純四次の印](../sections/normal_shift_proper.tex)、[最高指標の規約](../sections/terminal_image_reductions.tex)を使う。
[二表示の点対応](../computations/verify_negative_normal_degrees.py)では逆向きの十二式を Laurent 環で照合する。


## 乗法を伴う移動の固有性

全AS域で非零経路との乗法を保つ移動の固有性を証明。二捩れ点付き楕円四次型全点に互いに逆な位数4の射影二移動を構成。純部分が二二次完全交叉なら正規方向は二単点、通常表示への降下は可換性で判定。
[証明](../sections/normal_shift_proper.tex)の付値判定には
[安定群](../sections/global_window_symmetry.tex)と[アフィン極限](../sections/affine_as_limits.tex)を使う。
[負交換の検算](../computations/verify_negative_normal_shifts.py)は五変数有理関数体の二系、曲線上の非消滅だけは有理標本。全移動の固有性は仮定しない。


## 四次印の正規二次式

四移動不変な二二次完全交叉の印で、正規二次式の列を一辺のSegre切断で全決定。非空なら最小周期は1か2。印を保つ各通常表示での二段の商は固定点で判定する。
[本文](../sections/quartic_normal_transport.tex)では
[印の双対性](../sections/curve_mark_duality.tex)と[二行の階数評価](../sections/affine_as_limits.tex)を用いる。
個々の標本計算は要らない。印が動く場合には左右の関係を同一視しない。


## 共通二次超曲面と三割平面の成長

三割平面の最後の矢に四変数が残ることを共通二次超曲面の直線から証明。非AS四因子で増大率は√2以上。有限有軸は長さ15の次元で必要十分、中心商は長さ7で四因子を検出。
有理正規四次の標準表示、射影直交群の推移性、一般滑らかさ、射影直線上の束の分裂を使う。
[証明](../sections/trisecant_four_variables.tex)・[有理数上の階数](../computations/verify_trisecant_four_variables.py)。


## 十二次式と射影外枠商のスキーム論的比較

第一枠を固定した十二次行列式の全AS値での逆像をスキームとして決定。多項式窓では長さ46の平方零厚化。二次因子の符号合流では交代階数2なら二重、階数4ならAS部分で被約。
自由な安定軌道にLunaのエタール切片定理を用いる。第一枠の商は取らない。
[証明](../sections/edge_twelve_fiber.tex)・[二次項](../computations/verify_edge_twelve_fiber.py)。


## 二切断の上界と全入力判定

二切断が階数6以下の入力で片側評価と長さ3,4の十六検査を分類。正次元で十分な12008組中、極小62組。対辺がグラフなら残る二直線の積は長さ6で次元100以上、四文字経路の八生成自由代数を与える。
[十六検査と経路の増大](../sections/raw_graph_covers.tex)・[全部分集合と経路商](../computations/verify_raw_graph_covers.py)。


## 対辺の評価と四辺・四位置の被覆

有限Frobenius窓の片側評価八つのうち十分な組は四辺・四位置を覆う47組で、極小は10組。三辺だけが通る有理例を構成。第一切断の両像がグラフなら第二切断の階数は6以上、等号で全辺がグラフとなる障害は二直線の積だけ。
[対辺と混合検査](../sections/opposite_graph_products.tex)・[三辺だけが通る例](../computations/verify_opposite_graph_products.py)。


## 二十指標による中心の補間

Walsh一般点の薄い二十指標から中心は高々30個、添字保持同型類は高々240個。追加の任意の一節点で中心は一意。有限非両対称の四次枝で全特殊値を含めAS判定の方向数は最大12、一般点で割線から一つ。
[二十指標](../sections/thin_center_interpolation.tex)・[五桁の検算](../computations/verify_thin_center_interpolation.py)。


## 二捩れ点付き楕円四次型での全所属の判定

二捩れ点付き楕円四次型上の全通過成分を、Walsh外では固定直線の本数、交叉上では接次元と被約次数または中心から決定。原始四乗根まで二対の通常表示を延長。二捩れ点付き楕円四次型で固定部分が正次元の軌跡はWalsh交叉とOre交叉の和。
[二捩れ点付き楕円四次型と点曲線](../sections/negative_pair_graph.tex)・[二対の検算](../computations/verify_negative_pair_graph.py)。


## 固定曲線と通常表示

全標準AS窓で四移動が非恒等かつ固定部分が正次元なら最小周期1。非恒等で周期2が残る三成分では固定長4,4,8。二捩れ点付き楕円四次型での接次元3を量子型に帰着し、共鳴二表示の全固定スキームを決定。
[閉代表と周期](../sections/fixed_period_dichotomy.tex)・[共鳴三枝の検算](../computations/verify_resonant_fixed_axes.py)。


## 被約固定曲線の次数と四点枠

一次元点グラフで非恒等四移動の被約固定曲線は次数4以下。次数3以上は全て最小周期1で、六次の量子族・例外一類と七次の行列表示で尽きる。最大の四直線は和零四つ組で分類し、全通常表示と三本への軌道特殊化も決定。
[等号の分類](../sections/fixed_reduced_extremes.tex)・[有理数上の検算](../computations/verify_fixed_reduced_extremes.py)。


## 固定曲線の排除と九対による所属判定

一次元点グラフの純曲線上で接次元2以下なら、四移動は全体で恒等か固定長0,4,8。指定辺の相異なる九対で固定行列の階数47を確認できることがWalsh・反転の和への所属と同値。例外には曲線上のOre印が必要。
[固定部分の二分法](../sections/shift_support.tex)・[二成分との接続](../sections/global_identity_shift.tex)。


## 四移動の切断と低次数の一括判定

四移動の切断を支える部分曲線で、埋込みを許す純次数四以下の被覆を統一。固定曲線の排除に使う中間段階で純次数4と5の三行を得る。真の部分曲線への全偏極制限は非特殊。
[部分曲線と固定部分](../sections/shift_support.tex)・[低次数の被覆](../sections/seventeen_global_cover.tex)。


## 有理正規三次の全軌道と通常逆像

純部分が有理正規三次の全AS点は射影三係数と孤立長の族および例外一類。周期4ならWのみ、周期1の二類はBWとBで通常逆像は順に2類と1類。二次超曲面全体のAS条件も決定。
[全軌道](../sections/twisted_cubic_two.tex)・[検算](guides/two-windows.md)。


## 二窓の例外の全点と三次曲線の埋込み点

二窓の例外では全点で切断階数6、共有位置は長さ20で交わる二本の有理六次。経路次元は長さ3以降四段ごとに20倍。有理正規三次の点グラフでは埋込み点も残余六点の平面切断で回収できる。
[二窓](../sections/opposite_minor_spaces.tex)・[残余](../sections/twisted_cubic_residual.tex)・[検算](guides/two-windows.md)。


## 二窓の次数移送と例外の二次曲面

連続二窓で両側の評価と三次交差内の四次元部分空間の両端支持が3以上なら、四辺を復元できる場合と両端に有理正規三次曲線が生じる場合に二分される。三次式空間の次元は20と高々10で分かれる。
[二分法](../sections/opposite_minor_spaces.tex)・[次数の仮定と検算](guides/two-windows.md)。


## 二窓の交差と有限性

連続二窓が有限で純関係を持たなければ三次交差は高々4次元。等号なら両切断は自動的に階数6で、四辺有限性の障害は各端の長さ4の直線切断を結ぶ高々五点。
[対辺と二窓](../sections/opposite_minor_spaces.tex)・[仮定と検算](guides/two-windows.md)。


## 全交叉の有限検算

全AS点で64閉包の所属は最少19条件で決まり、周期込み72通り。交叉の値は空を含め89種類、閉包を選び直せば二元で足りる。位数3の二成分の検算用次元を59に訂正。
[生成と所属](../sections/incidence_verification.tex)・[誤記の対照](guides/incidence.md)。


## 中心からの反転所属判定

30節点四次三様体型の全AS点で反転所属を中心だけから逆判定。階数3の二次関係と被約な頂点逆像が必要十分で、四辺有限なら前者だけでよい。頂点上の薄い単純から反対曲線型も決まる。
[滑らかな逆像](../sections/walsh_smooth_conic_converse.tex)・[節点と全判定](../sections/walsh_conic_converse.tex)・[照合](guides/reflection-center.md)。


## 二次双対による反転の検出

反転鉛筆の二次双対を二行二列で全次数検出。Walshとの全AS交叉で頂点直線の逆像と二単純の被覆を決定し、二成分の和上の全次数の中心交換子を対角化。
[本文](../sections/reflection_matrix_detection.tex)・[入力と適用域](guides/reflection-center.md)。
四次中心の同値判定は反対階数8のうち整、節点環状、二枝・三枝加法型で示す。


## Walshと反転の中心

Walshの全中心を持ち上げる小行列式と安定群による障害を決定。楕円八次被覆型の一般四次中心は三次元、交叉の全AS中心は階数3の二次曲面の二重被覆。四辺有限で三元を保つ方向の二不変因子は等しく、楕円鉛筆の一般二捩れで一次。
[本文](../sections/walsh_center_deformations.tex)・[検算](guides/reflection-center.md)。
一次性は鉛筆空間の開条件として示した。


## 二切断のスキームと四次中心

二切断階数6のスキーム上で四次中心と導分の基底変換を証明。第二補完の二有理点でEuler判定を確認し、四変数、二変数、楕円曲線の中心計算を一括して別証明。
[本文](../sections/klein_euler_open.tex)・[検算](guides/klein-euler.md)。
既存の関数体計算も独立の照合用に保持する。


## 片側直交の六次式と高次消滅

片側直交の三段目でも二次式と六次式の平方積を得た。交叉の一般階数14、階数13以下の次元上界10、階数11以下の最大四錐を決定。十六表示で高次消滅を使い、残る切断を最大792次元に縮約。
[本文](../sections/long_site_contact.tex)・[検算](guides/long-contact.md)。
階数5以下と四段目の排除には従来の検査を使う。


## 有限非対称成分の一般被約性の別証明

長い印の三段目で全非零比の階数7,8,9以下の次元を6,7,8以下に抑えた。六次因子と十点の障害を合わせ、両対合が非零となった段階から有限非対称成分の一般被約性を別証明。
[本文](../sections/long_site_small.tex)・[検算](guides/long-small.md)。
長さ三以上への帰着と片側直交の排除は従来証明と共通。


## 長い印の三段目の六次因子

長い印の三段目の行列式を全非零比で二次式と六次式の平方積に分解。各因子と交叉の一般階数は15、14、14。階数十以下の最大次元成分は四つの二次錐。
[本文](../sections/long_site_sextic.tex)・[検算](guides/long-sextic.md)。
階数上界を課した補完の底に関する主張。比が負一なら四移動の二次係数が消える枝で用いる。


## 30節点四次三様体型の単純分岐因子

四辺の単純分岐因子は30節点四次三様体型に属する。一般にAS正則、安定、最小周期4、同型を除き次元14。残る十八点の群は全対称群、二十点の分解群はS2×S18。
[本文](../sections/double_site_walsh.tex)・[検算](guides/double-walsh.md)。
二印の開条件から所属を得た後に中心商を用いる。通常graded分類の仮定は使わない。


## 長さ二の印と四辺の判別式

長さ二の印の定数項で次元16の四成分を決定。奇行列階数26以上の補完解で次元23の成分は一つ。射影四枠で四辺が同時に単純分岐する次元74の因子を得た。
[本文](../sections/double_site_constants.tex)・[検算](guides/double-discriminant.md)。
二切断の階数条件における因子である。AS性や既知成分との同定には追加の入力を要する。
四辺での横断性を個別に検査した。通常graded分類の仮定を使わない。


## 非曲線状な点の排除と二つの射影

有限非対称窓の非曲線状部分は射影四枠で次元74以下。二つの平面型の全方向を十六変数ずつの双線型方程式にまとめ、方向別の次元計算を経ずに一般点の曲線状性を再証明。
[本文](../sections/plane_kernel_incidence.tex)・[全方向の一括検査](guides/plane-incidence.md)。
係数と核ベクトルの双方が非零のときだけ射影の余次元を使う。
以前の方向別証明も残した。曲線状の長さ二以上の印の排除は別の入力である。


## 通常像の閉包の判定と跳びの成分

通常像の閉包を全AS点で判定。増分は全て安定な周期一から到達する。増分の閉包で共鳴二重対を通る大域成分は二つ、全面値が負一の閉軌道を通るのは五つ。後者に有限閉代表の二成分を同定した。
[本文](../sections/ordinary_image_boundary.tex)・[七つの変形](guides/ordinary-boundary.md)。
通常表示への降下と強エタール切片を使い、通常同型の成分集計には依存しない。
通常像の全点での閉包判定と、差の閉包で指定した二閉軌道を通る成分の決定を区別する。


## 商ファイバーと一軌道の最小周期

商ファイバー内で周期一が閉でないのは全面値が負一のときだけ。加わる三成分は安定群が有限。一軌道の閉包に現れる最小周期は元と閉代表の値に尽きる。
[本文](../sections/fiberwise_period_one.tex)・[検算](guides/fiber-period.md)。
同じ商点に留まる族と一つの軌道の特殊化を区別する。
商点も動く場合の周期上昇はこの三成分に限らない。通常分類に依存しない。


## 直線軌道による六次の判定

六次の交換二直線で三割線が滑らかな二次曲面を掃く。次数と固定長の差、接合上のトレースから十七成分被覆の六次部分を再証明した。
[本文](../sections/sextic_line_pencils.tex)・[二経路の照合](guides/sextic-lines.md)。
点ファイバー条件、低次数の印、三割線定理、六次の二次式の不在を用いる。
通常分類や楕円四次の反転型の計算はこの六次の経路には不要。全被覆で他次数の楕円四次の検討は残す。


## 最小周期の特殊化と二移動の閉性

最小周期の特殊化は1から4を除く八組。二移動の周期条件は全ての商ファイバー内で閉じ、外からの跳びは安定な周期2から実現できる。
[全組](../sections/global_period_specializations.tex)・[再現](guides/period-jumps.md)。
半安定商と内部の閉代表分類を使う。通常分類の成分数を仮定しない。
全AS域での閉包とファイバー内の閉包を区別する。1から2と2から4の族は接続して1から4の族にはできない。


## 閉代表での周期判定と原始四乗根の六つの跳び

閉代表が四辺有限なら通常像の閉包は閉代表が周期1となる点全体。跳びは67次元二部分。原始四乗根の量子商では周期2から4への跳びが六成分あり、全て外から来る。
[有限な閉代表](../sections/finite_period_boundary.tex)・[量子商](../sections/quantum_period_boundary.tex)・[再現](guides/finite-period.md)。
内部の有限トーラス正規形と十八座標の切片に基づく。通常分類の集計は使わない。
閉代表での有限性と元の窓での有限性、全AS域での閉包と一つの商ファイバー内での閉包を区別する。


## 全AS域の通常像の非閉性

全AS域で通常像は非閉。中山を負恒等に固定しても周期1から2へ跳ぶ。二重二次曲線の全鉛筆で周期1部分の閉包四成分、跳びの四母数と混合像の正規化（非零写像域）を決定。
[証明](../sections/ribbon_period_boundary.tex)・[再現](guides/ribbon-boundary.md)。
曲線の乗法と鉛筆の完全列を使う内部結果で、外部の通常成分集計を使わない。
四成分は固定した二重二次曲線の基点自由鉛筆空間で数える。
全域への結論は添字保持同型で飽和した通常像の非閉性である。


## 七次の通常成分と添字像

異なる二中心の双楕円七次曲線型に収まる通常39成分を内部で決定。添字像19種、閉包18種。周期1部分は閉じた五成分の和で、全交叉と交換型像の正規化を決定。
[像と交叉](../sections/septic_graded_images.tex)・[再現](guides/septic-images.md)。
通常39成分の分類は八係数表示、射影一移動の降下と片側反転の内部結果を使用。
非支配の残数207およびその内訳は thm:graded-source-totals と同じ固定as4の
thm:moduli-complete の成分集計を仮定する。[固定箇所と検証範囲](guides/graded-source-totals.md)を参照。


## 正次元の点列と完備曲線

二切断階数6の任意の四テンソルで、正次元かつ全次数ASであることを、隣接対の両評価階数が3となる十四位置の点列の中に完備曲線があることと同値化。等次数なら八位置で足り、次数7以下に取れる。
[五位置の評価と全体への伝播](../sections/complete_path_curve.tex)・[検算](guides/complete-path-curve.md)。
既存の二切断からの正次元認識、曲面と曲線の次数上界、十七成分被覆を使用。
as4の終端集計は不要。全点での評価の代わりに一本の曲線を使う。


## 四次中心の平面と補直線

WalshのAS認証を固定二十方向、四辺有限では十八方向または適応的十五方向に短縮。一始点で選び一方向だけ全始点を検査。量子窓で補直線上の下界と全方向の次元を決定。
[方向リストと選択](../sections/central_plane_line_test.tex)・[検算](guides/central-plane-line.md)。
射影中心の因子類群と次数合同、全方向の次元差、量子点の内部結果を使用。
as4の終端集計は不要。補直線による方法以外の固定点数の最小性は主張しない。


## 中央対合の全解と切断方向

五中心上有限のAS窓で全方向の商の次元式と捩れ対合を決定。WalshのAS点では中央方程式の解次元は1または16以上。長さ十二の小行列式の共通因子も決定。
[方向と対合](../sections/middle_socle_recognition.tex)・[有理数上の検算](guides/central-direction.md)。
既存の中央関係判定、五中心の自由表示と転置、Walshの四次中心定理および中心の正規性を使用。
as4の終端集計は不要。長さ六での全次数判定そのものは既存の内部結果。


## 二反転と周期二の接触の交叉

滑らかな反対曲線で通常逆像とWalsh単独の周期二からの到達を同時判定。二反転の重複五通りと周期二の重複六通りの全交叉を決定。
[平行移動核と全交叉](../sections/walsh_period_incidence.tex)・[指標の有限検算](guides/walsh-period-incidence.md)。
商での完全系、二法線、安定切片とレベル構造を使用。通常次元別総数は使わない。
節点のある反対曲線はこの交叉表の範囲外である。


## 滑らかな反対曲線に接する通常成分

滑らかな反対曲線を持つ反転とWalshの交叉に接する通常成分は十個、添字像閉包は七個。交叉上での周期一は既約三成分、連結二成分。
[通常逆像と交叉](../sections/walsh_period_one_contact.tex)・[有限演算](guides/walsh-period-one.md)。
二法線の指標、負交換の同型条件、二面体型の接、安定切片と二次曲線対の通常表示を使用。
次元23の二源が同次元の全てであるという比較に限って、
[固定as4の一般族表](guides/graded-source-totals.md)の次元別集計を仮定する。


## 滑らかな反対曲線に接する最小周期二の閉包

Walsh単独の最小周期二の閉包のうち、滑らかな反対曲線を持つ反転交叉を通る既約成分は七つ。各接触の全点と次元を決定。
[接触の七族](../sections/walsh_period_two_contact.tex)・[表現環での検査](guides/walsh-period-two.md)。
安定切片、混合指標、二軸の復元、交叉の滑らかさを使用。楕円曲線の双対同種写像とWeil対、
レベル四構造の既約性を用いる。固定as4の追加入力はない。節点型だけへの接触は数えていない。


## 反転とWalshの通常側の共通境界

反転とWalshの通常側での接触を全判定。共通境界は滑らかな三成分、添字像は二つで全点が安定。
[二方向の判定と全母数](../sections/graded_contact_test.tex)・[四行六例の検算](guides/graded-contact.md)。
二軸と反対曲線の復元、混合法線、有限位数の極限、割線の標識を使う。
新しい外部依存はない。六成分の計数はこの共通境界を通る通常成分に限る。


## 通常表示と添字保持像での閉路の差

通常関係空間と通常同型類の空間から九成分側への基本群の像は零。添字保持類に移した後の周期一の像では全射。反転での行列式の比が両側の境界を分ける。
[反転上の行列式と四閉集合](../sections/graded_cycle_obstruction.tex)・[符号の検算](guides/graded-cycle.md)。
三重交叉での分離と可約な接触への還元、混合余核、純平方安定群と中心印の既存分類を使う。
新しい外部依存はない。通常空間それ自体の基本群の決定は含まない。


## 有限安定群の最大位数と極値での五つの通常表示

有限な射影安定群の最大位数は960、768を超えるのはWalsh点Oのみ。二十点を保つ1920元のうち五組の偶置換が延長し、通常五類を点の巡回型で識別できる。
[一辺と極値](../sections/sharp_finite_stabilizer.tex)・[二十点の検算](guides/sharp-stabilizer.md)。
一辺の延長、印付き点の表現、Walsh例の正則性・二積の群・通常表示は内部入力。固定as4の通常分類の尽性に依存しない。


## 四中心元商の矢と斜体の部分空間

四辺有限の非両対称枝で中央対合の未知数を一始点164以下に縮小。補助探索を直線に限るなら222以下。二本の矢による商の上界4と、斜体での三次元増加を使用。
[中央対合](../sections/middle_arrow_subspaces.tex)・[再現](guides/middle-arrows.md)。
AS点の合成整域性・四中心元上の自由性と点スキームの二次評価を内部入力とする。最小増分の議論は加法的組合せ論の等周法を使い、必要な非可換の場合を本文内で証明する。Bachoc・Serra・Zémor の拡大体に対するVosper型の研究は比較候補。Crossref照会は403で書誌と適用範囲は未照合。新規性の主張や外部定理の適用はしない。


## 六次の局所生成と三割線

六次点曲線は非被約・非局所平面でも二次曲面に入らず、三次四式で定義される。滑らかな一点の反対縮約から追加仮定なしに三割線条件を得る。
[局所生成](../sections/sextic_cubic_generation.tex)・[余法加群](../sections/quintic_septic_connection.tex)・[検算](guides/sextic-cubics.md)。
純関係の排除と平面三次からの中心表示は内部入力。通常graded分類の尽性を使わない。


## 有限辺の三角形と法四の加法表示

有限辺の二十印の検証で、四色の三角形を法四の加法で記述。抽象的な位数はちょうど22a+12b。射影配置では十一点以上が共面になり、総数を使わず三次評価に反する。
[選択三角形](../sections/nine_extension_graphs.tex)・[有限辺の被覆と検算](guides/nine-additive.md)。
局所四型、次数二以下の拡大グラフと三次評価を内部入力とする。未知成分から九相手と射影条件を得る段階は別に必要。通常graded分類の尽性を使わない。


## 接写像を残した三次初期式と純四次の縮約

四移動の接写像を任意として三次初期式の二分法を証明。平面三次なしの二二次完全交叉の特異な平面埋込み点では非恒等四移動なら固定長と埋込み長は一。低次数被覆の固定長三、四を縮約した。
[接写像](../sections/fixed_tangent_monodromy.tex)・[低次数被覆](../sections/seventeen_global_cover.tex)・[埋込み部分](../sections/quartic_embedded_support.tex)・[検算](guides/fixed-tangent-monodromy.md)。
二次核零の極限の六重み、四移動の固定イデアルの余法表示、接する二次曲線の四辺の内部入力を使用。埋込み長三を仮定する定理からは純曲線上の線型計算だけを用いる。三次初期式の係数検算は有理関数体上、非零分母は本文の制限に従う。


## 九母数二像の閉包と楕円八次被覆型の周期一

周期一の九母数二像の閉包を決定。一交換子の像は標識可能な直線で判定でき、正規化は一移動付き通常表示、枝は最大四本で同成分の通常類は最大三つ。二像外の楕円八次被覆型の周期一は八母数で、交叉では七。通常分類の尽性は不要。
[復元と閉包](../sections/graded_chord_model.tex)・[枝と逆像](../sections/graded_chord_branches.tex)・[母数](../sections/graded_reflection_modality.tex)・[検算](guides/graded-chord.md)。
通常の二表示の出所は下記固定as4。今回の証明は楕円八次被覆型とWalshの交叉の滑らかさ、全曲線型の復元と全次数性、一移動の降下を内部入力とする。節点の平滑化、コホモロジーと基底変換、Zariski主定理および優秀環での有限正規化と完備化の一般論を使う。全成分での周期一上界の外部依存とは区別する。


## 通常成分と周期別の母数

一添字類の通常関係逆像は滑らかで純15次元。固定as4を仮定し通常277成分中支配31、非支配246、周期1,2,4の最大母数は9,14,15。周期一の九母数の二像と表示上の全忘却逆像を決定。
[次元](../sections/graded_orbit_dimensions.tex)・[通常表](../sections/graded_source_totals.tex)・[周期別](../sections/graded_period_modality.tex)・[二像](../sections/graded_maximal_images.tex)。
固定as4 57f6b7e615d4b97135d688f11752f98841d9eb6f の thm:moduli-complete と一般族表を外部入力とした。照合箇所、blob、数値表のハッシュと再集計は[固定入力一覧](guides/graded-source-totals.md)。通常分類の尽性は通常成分総数、周期一上界と最大族の尽性に使用。添字側17成分の尽性には使わない。Luna切片と有理商の一般論を使用。


## SI4のOre因子と六十一次元交叉

SI4表示の全AS点で添字同型・群・通常逆像を決定。Oreと二捩れ点付き楕円四次型の交叉を二次補正と共鳴表で覆い、SI4との変換、半正規性、滑らかな正規化、導手と商の二重被覆を証明。
[逆像](../sections/graded_sign_si_ore.tex)・[共鳴との照合](../sections/graded_sign_binary_ore.tex)・[導手](../sections/graded_sign_ore_normalization.tex)・[検算](guides/sign-si-ore.md)。
SI4は下記の固定表示を使用。交叉には内部の面分割、原始四乗根の強エタール切片、共鳴四枝とOre射影商を使用。有限型体上の正規化と完備化の両立、簡約群の良商の一般論を仮定。通常源の成分総数は用いない。


## SI4の非零母数とスカラー中山への合流

SI4のa非零で全添字同型・群・通常逆像と閉性を決定。二つの特殊族でスカラー中山の正負恒等、正負i倍への合流を同定。全AS表示でOre所属はa=0に同値。
[追加列と逆像](../sections/graded_sign_si_roots.tex)・[零母数](../sections/graded_sign_si_zero.tex)・[検算](guides/sign-si-roots.md)。
固定のSI4表示は直下の出典による。追加列と非閉軌道、スカラー中山への合流、Ore所属は前節の四位置比較に基づき内部証明。通常のスカラー中山を持つ全成分の集計とは別である。


## SI4の全母数判定と二平面の交換

SI4表示の全次数AS条件を全母数で決定。a²=1のSS1・DS1への合流、a²≠1かつauv非零の全添字同型四操作と群を決定。
[AS判定](../sections/graded_sign_si.tex)・[四操作](../sections/graded_sign_si_equivalence.tex)・[検算](guides/sign-si.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/MODULI_SIGNED_FOUR_ODD.tex（b6573fb1b0a3525129be0cc8061b24c4a92938ca、thm:moduli-signed-four-odd、SI4）で表示、一般群と通常比較を照合。表示上の全次数性と零境界・添字同型の証明は内部で行った。SI5等の閉包全体のAS判定を意味しない。


## 平方因子の接線と全鉛筆の成分所属

平方因子接線と一関係補正極限の全添字同型、群、通常逆像と量子閉代表を決定。全独立鉛筆はAS域で二捩れ点付き楕円四次型に入りOre外。割線p²+q²=1と接線2p²=1だけWalshにも入り、他は滑らかで成分一意。
[接線](../sections/graded_sign_square_tangent.tex)・[成分](../sections/graded_sign_square_incidence.tex)・[検算](guides/sign-square-tangent.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/SEMISIMPLE_DIRECT343_PURE_SQUARE_PENCIL.tex（9f3da4f80860e4d019bbc16a15f909485ab1f186、thm:direct343-pure-square-pencil、SP1とSP2）の規格化と関係を参照。接線の全次数性は三次交叉の次元から再証明。群・添字同型・逆像・特殊化・成分所属は本文で証明。固定出典の網羅性は仮定していない。


## 対称一般化Weylと平方因子の割線

対称一般化Weylの全次数判定と二捩れ点付き楕円四次型への包含。平方因子可逆割線の非AS二対、全添字同型・群・通常逆像・閉性を決定。和零では反転付きトーラスに増大する。
[一般化Weyl](../sections/graded_sign_weyl.tex)と[割線](../sections/graded_sign_square_secant.tex)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/SEMISIMPLE_DIRECT343_PURE_SQUARE_PENCIL.tex（9f3da4f80860e4d019bbc16a15f909485ab1f186、thm:direct343-pure-square-pencil）と MODULI_MIXED_FIVE_EVEN_WEYL.tex（d5d68d4fa61ad34bc12a1400fe85125ad4a423b3、thm:moduli-mixed-five-even-weyl）を参照。表示と通常側の比較に限る。全次数判定、割線の例外値・同型と二捩れ点付き楕円四次型への包含は各節の仮定で内部証明。固定出典全体の監査は含まない。


## TD1と原始四乗根の通常像の合流

特異接線TD1の全次数性と通常同型を内部証明し、全添字同型・群・通常逆像を決定。原始四乗根の一母数全域と重根二類、平方因子の階数一表示への合流を同定。TD1, SS1, DS1全軌道は安定。
[証明](../sections/graded_sign_td_fibres.tex)、[検算](guides/sign-td-fibres.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/MODULI_SIGNED_TWO_ODD.tex（e75bab14705aeb5d53a5a7c7c7b03d0eec65583a、thm:moduli-signed-two-odd のTD1特殊値）と MODULI_SIGNED_FOUR_ODD.tex（b6573fb1b0a3525129be0cc8061b24c4a92938ca、thm:moduli-signed-four-odd の平方因子段落）を参照。全次数性、通常同型、添字像の合流と安定性は新節で内部証明した。平方因子は本文指定の階数一対称表示だけであり固定出典の被覆全体の監査は含まない。


## SS1の中心正則列と全添字同型

反対角割線SS1の全次数AS性・通常同型を中心正則列から内部証明。全添字同型は同時符号と二操作。添字群4,8,16、通常逆像4,4,6類。中段のSI4との二つの合流を明示。
[証明](../sections/graded_sign_ss_fibres.tex)、[検算](guides/sign-ss-fibres.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/MODULI_SIGNED_TWO_ODD.tex（e75bab14705aeb5d53a5a7c7c7b03d0eec65583a、thm:moduli-signed-two-odd のSS1）と MODULI_SIGNED_FOUR_ODD.tex（b6573fb1b0a3525129be0cc8061b24c4a92938ca、thm:moduli-signed-four-odd のSI4）で表記と通常源を照合。SS1の全次数と通常同型は内部証明でも得た。通常成分数の下界に使用した有限群の全被覆、成分性、境界の尽性は引き続き固定入力。添字群、全逆像、SI4への変換はここで決定。


## 二対二符号の可逆鉛筆

二対二符号の可逆割線・接線の全添字同型と全通常ファイバーを六場合で決定。通常類数は2,2,4,3,2,8。有限添字群で中山の中心化群が二または四の巡回群なら全群に一致。
[証明](../sections/graded_sign_pencil_fibres.tex)、[検算](guides/sign-pencil-fibres.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/ 内で SEMISIMPLE_DIRECT345_MIXED_RANK_TWO_PENCILS.tex（99f86f9d293ce513b9800e4f8bf6314198a0d6fe、RP2二チャート）、SEMISIMPLE_DIRECT345_SECANT_SURFACE.tex（c2f8833fcb08a9620264f02e1b24abef14d8cb7d、thm:direct345-secant-surface 冒頭）、SEMISIMPLE_DIRECT345_TANGENT_OPEN.tex（0f0c4aa53877ea3772e1150b2cd0235b48c78bcc、thm:direct345-tangent-open 冒頭）、MODULI_SIGNED_INVERTIBLE_PENCILS.tex（5326101d78bd69946b9b1a71edf539f33f204cdb、thm:moduli-signed-invertible-pencils）を参照。通常代表、全次数AS性と通常同型は固定入力で独立監査外。対称化と異なる通常類の添字同型、他の中山を含む全逆像は本稿で計算。


## 二対二符号の単冪と三源の通常ファイバー

二対二符号の非半単純表示は動く成分に入る。固定as4の有限群二定理で定スペクトルは四成分、通常下界228。DS1全点で添字群16、通常六類のうちSS1に一類、SI4に四類。SI4, SS1の一般点で各四類。
[単冪](../sections/graded_sign_unipotent.tex)、[通常ファイバー](../sections/graded_sign_klein.tex)、[変形検算](guides/sign-unipotent.md)、[四位置検算](guides/sign-klein.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f で research/proofs/MODULI_SIGNED_FOUR_ODD.tex（b6573fb1b0a3525129be0cc8061b24c4a92938ca）と MODULI_SIGNED_TWO_ODD.tex（e75bab14705aeb5d53a5a7c7c7b03d0eec65583a）の thm:moduli-signed-four-odd, thm:moduli-signed-two-odd と末尾の被覆を使用。通常源の有限群表示の成分性、全次数と境界被覆は上記固定入力であり、独立監査ではない。新たに通常三源との対応を共通基底の反対切断で照合した。MODULI_RESIDUAL_COUNT.tex（a96e81149a27bca2ef177405dfc730b3630eda84、thm:moduli-all-unipotent-components）に既知の非半単純源の集計がある。ここでは二平面の単冪を切断から独立に変形し、通常源の総数は仮定しない。


## 三重符号の全成分と二つの通常軌道

位数2の三重符号の定スペクトル成分は全21。補方向二次の追加二軌道は添字同型で65次元成分の滑らかな一点に合流。通常全体の下界224。
[補方向三次以上](../sections/graded_signed_high.tex)、[二次](../sections/graded_signed_low.tex)、[検算](guides/signed-triples.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f で research/proofs/MODULI_TRIPLE_SIGNED_FINITE.tex（91ae04c24abfa25d49c12e1583dbf53b55e631c0、1–95行のうち冒頭定理）と照合。次元別の数と二つの追加表示は既知。ここでは二軸消去で全母数を復元し、全次数、単冪、変形と成分数を内部で証明した。最後の系の添字側の滑らかさだけは既存の二軌道比較の依存条件を引き継ぐ。


## 位数四の片側純と位数二の純反転四乗

位数4の二重二組は定スペクトル全19成分。片側純十成分の稠密軌道は添字三類、通常全ファイバーは2,4,4。三重正符号の純反転四乗非零は通常八成分。通常全体の下界211。
[直交共役と添字三類](../sections/graded_fourth_single_pure.tex)、[孤立文字の四乗](../sections/graded_signed_positive_pure.tex)、[検算](guides/fourth-single-pure.md)。
固定 uedakazushi/as4 の 57f6b7e615d4b97135d688f11752f98841d9eb6f で research/proofs/SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_SINGLE_PURE_COMPLETE.tex（ca423c82a1d47cdfcbbf32e536bbc85d9f60b0c5、全群の行）と SEMISIMPLE_DIRECT338_POSITIVE_HYPERPLANE_COMPLETE.tex（17674d607642219cd4d855ee8177c776f52bc7d2、1–93行）を比較。片側純の通常群の有限射影像とPH1の八類は既知。ここでは内部の二平面変換と有限辺判定で独立に導出し、添字同型と通常成分の分離を調べた。papers/as4-moduli.tex（20ab871c28532d2cc0c2bba63bdf557d78eed6f0、冒頭）と research/proofs/MODULI_COMPLETE.tex（3047ecc372e8478dedafa8763ca5a1079559f968、全体）の集計区分も照合。総数や全分類を仮定せず、固定源の全証明の監査はしていない。


## 位数四の二重二組と二つの切断

通常の定スペクトル成分で位数4の二重二組から九成分。交代階数四で全三、同二で両純四次非零なら全六。通常全体の下界193。
[交代階数四](../sections/graded_fourth_balanced.tex)、[両純四次](../sections/graded_fourth_two_pure.tex)、[検算](guides/fourth-balanced.md)。
内部の有限Frobenius復元・正次元の認識・正次元安定群付き有限辺の正則性・良還元を使用。固定as4の総数を仮定しない。


## 位数四の三固有値・三重固有値と奇数切断

通常の定スペクトル成分で位数4の三固有値は既知の16、三重固有値は全14。奇数切断の符号を訂正し跡零曲線は l²+m²=i。通常全体の下界184。
[成分](../sections/graded_fourth_three_values.tex)、[三重原始根](../sections/quarter_triples.tex)、[検算](guides/fourth-three-values.md)。
末尾を先頭に回す規約で PQ⁻¹Pᵗ=−iQ。従来の右辺の符号では跡零表示の奇数切断が階数四になる。反対位置の核・符号作用・最小中山位数の証明は曲線定数の非零性だけを用いる。既存の検算器は奇数切断を検査しないので補完した。通常の全ファイバーと内部の二直線の判定を用い固定as4の総数は仮定しない。


## 位数六の二平方と全数

通常の定スペクトル成分で半単純位数6は全16。二平方の四族と重根・零切断を決定し、等方族を中心PBWに接続。通常全体の下界170。
[二平方](../sections/graded_sixth_diagonal.tex)、[境界](../sections/graded_sixth_limits.tex)、[検算](guides/sixth-diagonal.md)。
内部の中心PBW判定、有限辺の全次数と所属、通常の特性多項式の検査を使用。独立三平方の補題におけるIyudu–Shkarinの入力は同補題の範囲。固定as4の総数を仮定しない。


## 位数六の二曲線と反転・Walsh交叉

位数6の1335で二変数四次が完全対称でない四成分を決定。反転・Walsh交叉上の二曲線の全AS条件、同型、安定群、共通端点を決定。通常全体の下界166。
[二曲線](../sections/graded_sixth_cross.tex)、[計算](guides/sixth-cross.md)。
内部の全窓認識、両対称軸と有限反転点の交叉判定を使用。固定as4の通常側総数を仮定しない。


## 位数三の全数と単冪の四乗根

通常の定スペクトル成分で半単純位数3は全11。完備局所環で四乗根を取り、単冪部分のある一成分を分離。通常全体の下界162。
[二変数形式](../sections/graded_third_binary.tex)、[退化部](../sections/graded_third_boundary.tex)、[計算](guides/third-binary.md)。
内部の係数支持、量子特殊化、動く通常成分の判定を使用。固定as4の通常側総数を仮定しない。


## 対称切断と位数三、六の二重固有値

位数3と6で二重固有値が原始根である通常の定スペクトル成分は順に四つと二つ。通常全体の下界155。
[鉛筆の復元と成分](../sections/graded_symmetric_pencil.tex)、[計算](guides/symmetric-pencil.md)。
内部の有限Frobenius復元、反対核の検査、正次元の全次数判定を使用。固定as4の通常側総数を仮定しない。


## 位数八と十二の定スペクトル成分

通常の定スペクトル成分で半単純位数8は全18、位数12は全2。通常全体の下界149。
[二平面](../sections/graded_eighth_double_planes.tex)、[交代型](../sections/graded_twelfth_skew.tex)、[鉛筆型](../sections/graded_twelfth_pencil.tex)、[検算](guides/twelfth-skew.md)。
内部の有限安定群の復元、量子特殊化、良還元を使用。固定as4の通常側総数を仮定しない。


## 定スペクトルの単純固有値と位数十六・八の重複固有値

通常の定スペクトル成分のうち相異なる四固有値は全55。位数16を全て除外し、位数8で二重固有値一組を除外、三重固有値の四成分を決定。通常全体の下界143。
[単純スペクトル](../sections/graded_simple_stationary.tex)、[位数十六](../sections/graded_sixteenth_order.tex)、[位数八](../sections/graded_eighth_repeated.tex)、[検算](guides/simple-stationary.md)。
内部の良還元、混合グラフ、三文字判定と既知の位数八の二表示を使用。固定as4の通常側総数を仮定しない。


## 中山の特性多項式が動く通常成分と一定の場合の候補

中山特性多項式が動く通常成分は全63（像次元三から順に1、4、58）。一定の場合を原始根選択まで36候補に絞り、位数7,14,20,28で計16成分を決定。通常成分の下界は102。
[全次数判定](../sections/graded_middle_regularity.tex)、[中央二重](../sections/graded_middle_components.tex)、[定スペクトル](../sections/graded_stationary_spectra.tex)、[検算](guides/stationary-spectra.md)。
内部の指標検査、良還元と八方向を用いる。固定as4の通常成分総数の尽性には依存しない。


## 二平面方向の通常成分の全分解

中山の特性多項式の像が一次元で方向(-1,-1,1,1)となる通常成分を全て決定。二平面の部分転置から交代一、対称九、異符号五の計十五。重複を除いた全通常成分の下界は80。
[部分転置](../sections/graded_split_equation.tex)、[直交共役](../sections/graded_split_mobius.tex)、[異符号](../sections/graded_split_signs.tex)、[検算](guides/split-spectrum.md)。
二平面の可逆性と全次数PBW、単冪twist、通常安定群の次元を使用する。分解付き添字同型の既存分類と通常側の成分数を区別し、固定as4の成分総数の尽性は使わない。


## 中山の一母数と三生成代数の組

中山の一次元の方向のうち二文字形式に三乗補正がある四成分、等差数列の五成分、三重みが等しい二十六成分を決定。楕円型十四成分との重複を除いて通常側は少なくとも70成分。
[二文字補正](../sections/graded_binary_correction.tex)、[等差数列](../sections/graded_progression_spectrum.tex)、[三生成](../sections/graded_ternary_spectrum.tex)、[検算](guides/spectral-pairs.md)。
全次数の正則性に三生成の評価グラフ判定、良い特殊化、Diamond補題を使い分ける。三文字の巡回と二つのtwistから斜拡大の中山を直接導出した。固定as4の成分総数を仮定しない。


## 中山の共鳴面と経路指標

中山スペクトル像が二次元以上の通常成分は五個。有限中山成分数の二次係数は奇数7/4、偶数9/4。全AS窓で連結安定群の経路指標は対称冪。一次元の八方向を抽出し三乗補正二つの成分を決定。通常側は少なくとも49成分。
[共鳴面](../sections/graded_spectrum_surfaces.tex)、[経路指標](../sections/equivariant_path_characters.tex)、[一次元方向](../sections/graded_spectrum_directions.tex)、[検算](guides/spectrum-surfaces.md)。
全AS半安定性・評価階数、Euler行列式、一般トーラスの四位置の一致、通常支配表を使う。固定as4の成分一覧に尽性を仮定しない。指標の等式から非簡約群での同型は結論しない。


## 支配する通常成分の全表と中山スペクトル

添字付き成分を支配する通常成分を全て決定。十二成分の上に三十一。さらに片側反転、追加単純と位数四の楕円成分に収まる十四成分を決定し、通常側の下界は四十五。中山のh乗を恒等に制限した通常成分総数は準多項式で最高項はh³/24。
[支配表](../sections/graded_dominant_components.tex)、[閉軌道近傍](../sections/graded_exceptional_sources.tex)、[準多項式](../sections/graded_spectrum_count.tex)、[検算](guides/graded-dominance.md)。
通常表示と一移動の等化子、閉軌道での比較射の系、二切断の横断局所環を使う。最高指標のtwist公式と支持格子は既存節に従う。固定as4の全成分表の尽性は使わない。有限位数の各層と全通常表示の成分数は別に測る。


## 可換点の六枝と通常の支配成分

可換点とPoisson錐を商の共通エタール近傍でスキームとして比較。六枝の一般安定群と全通常表示を決定し、これらを支配する通常成分は七、CY成分は六。指定点での局所分解と大域的合流を区別。
[比較と一般安定群](../sections/polynomial_etale_comparison.tex)、[通常成分](../sections/polynomial_dominating_sources.tex)、[行列と倍点の照合](guides/poisson-etale.md)。
Artinの代数的近似定理を用いる。強エタール比較は同変加群の復元から導いた。星積比較と六族の直接証明を使用。六型の大域的分離と母数の別証には通常表示の一般式を要しない。固定as4の成分数を入力にしない。


## 接次元二・二次核零の全有限窓の同型と降下

四辺有限、接次元2、二次核零の全窓について局所環の実現、成分所属、添字保持同型、周期、通常表示を決定。共通方向なしでは一般の局所環に三つの閉軌道。二方向型で非同時零方向があれば軸交換と巡回を分離し、全例外で七座標の作用を決定。
[互いに素な三次核](../sections/finite_coprime_cubics.tex)と[非同時零方向](../sections/finite_cubic_direction_action.tex)を参照。行列は[相反型](guides/coprime-cubics.md)・[二方向型](guides/cubic-direction-action.md)で照合する。例外族での表現の一定性には全母数の定階数を使用する。


## 共通二方向の全局所環と同時零二方向の全同型

四辺有限、接次元2、二次核零、三次核の共通方向が二つなら局所環の全実現は十五組で最長19。四二次式の同時零点が二つなら長さ13、Walshだけに属し最小周期2、添字保持同型は三乗根と交換で判定。残りは二平面三次曲線の無限遠の交点数と同時零方向の重複度を使用。
[同時零二方向](../sections/finite_two_base_directions.tex)と[指数の実現](../sections/finite_cubic_exponents.tex)を参照。[二方向の作用](guides/two-base-directions.md)と[四表示・十五例](guides/cubic-exponents.md)を検算する。前者の最小周期2は成分全体の最小周期についての主張ではない。


## 共通方向が一つの有限窓の全実現

四辺有限で接次元2、二次核零、三次核の共通方向が一つなら長さ12とm=6を強制。全てBだけに属する滑らかなAS点。七係数の表示の第一係数非零が有限性と同値で、添字保持類は六変数、一移動は三変数の符号反転に共役、周期1の通常表示は一意で中山は恒等。
[証明](../sections/finite_single_direction.tex)と[有理係数検算](guides/single-direction.md)。総長20と無限遠での横断性により長さを特定する。有限性、正則性と次元を別に判定し、通常表示は一移動固定点で復元する。


## 固定接平面の三次式による候補排除

接空間に恒等な四移動と二次核零の下で、平面三次がなければ局所三次式は独立で共通因子は平方自由。四次完全交叉の固定部分の接次元2を直接排除。四辺有限・接次元2・二次核零の全局所環を三型に整理し、二式がともに四次以上の候補を排除。
[証明](../sections/fixed_tangent_cubics.tex)は四位置極限と六重みを使い、有限辺の四移動の恒等性から局所環に適用する。[係数の検算](guides/fixed-cubics.md)は有理関数恒等式のみである。四次以上の仮定に依存する旧八点・半回転の議論は他の箇所が使う局所計算とともに保持する。


## 原始四乗根の量子点における五成分の局所構造

原始四乗根の量子点で十五枝を強エタール切片上で同時線型化。中央PBWと負の交叉は冪零指数3、量子枝への制限は長さ5、商では二重数。最小周期2の二移動の二乗はこの近傍の幾何点で位数2以下、零ファイバーの幾何点で恒等にできる。族では位数4が必要な例がある。
[証明](../sections/quantum_half_orders.tex)は既存の被約接錐と形式枝の分離を使う。[検算](guides/half-quantum.md)は全係数の支持と巡回倍率を扱う。商の交叉と商への逆像は区別する。通常graded分類の尽性を使わない。


## 完備局所基底での一移動と二移動

完備Noether局所環上で周期1の族は線型中山位数8以下の通常表示を持つ。周期が2を割る族では二移動の二乗の射影位数を4以下にでき、この上界は鋭い。始点を保つ五十組の固定スキームで判定。
[位数16の検算](guides/formal-sixteen.md)では従来の閉点の全支持分類を使わず、同じ巡回表から出発する。[二移動の支持検査](guides/half-bound.md)は両始点のKoszul指標と階数1切断を用いる。上界の証明には固定as4の分類定理を使わない。二移動の鋭さは intrinsic_elliptic_fibers の位数4の例による。


## 全次数平坦性と射影一移動の降下

幾何学的各点が標準ASの族では長さ3の局所自由性が全次数に十分。裸の族、射影一移動と通常表示の降下を決定。完備局所環上の周期1の族も射影中山位数4以下の通常表示を持つ。
[証明と補助検算](guides/family-descent.md)。長さ三の判定はKoszul変形原理のこの型での直接証明。一移動と通常表示の対応は four_window のSierra比較を参照。位数は nakayama_support_bound の固定direct321に関連する整数検査を再実行し、direct323、325の分類は用いない。射影障害には中心拡大の標準的な降下を使う。新規性は未判定。


## 共鳴二切断スキームの完備局所環

共鳴背景の二切断スキームの完備横断環を十一の二次式で決定。冪零指数3、埋込素二つ。商の冪零根基は平方零の二次元、全商ファイバーは指数4。
共鳴の四形式枝を使い、被約化で失われる混合次数を二変数形式の積で計算する。高次式の消去には有限次数だけでなく群作用と試験環上の形式曲線を用いる。固定as4は不要。[四組の再現](guides/resonant-artin.md)。


## 共鳴の交叉と有限射影での特殊化判定

共鳴の被約横断芽を四枝に同時斉次化。三成分の全交叉と商点への引戻しをスキームとして決定し、二捩れ点付き楕円四次型の準素分解と冪零指数4を証明。全成分の特殊化を添字保持32座標、通常31座標で判定。各一座標は重み2。
共鳴は quantum_all_incident の二次初期式、central_pbw_components の安定群、quantum_universal_chambers の強エタールな切片を使用。各成分の被約構造を出発点とする。二切断スキーム全体の被約性は未使用。射影は orbit_sample_projection と graded_sample_projection の代表次元に基づく。両方とも固定as4を使わない。[再現](guides/resonant-schemes.md)。


## 四元群の楕円曲線への具体的な移行と証明の接続

四元群の二重被覆に階数10の既知正則窓と階数16の行列式非零点を明示。六定理と五つの証明の続きの参照先を修復し、全体検証で使う計算の範囲を再抽出。
klein_doublet_boundary の有理窓の正則性を入力とし、klein_elliptic_completion の一般点から階数16特殊点の下界を得る。後者の正則性を先取りしない。固定as4を使わない。[参照と係数の再検査](guides/proof-links.md)。


## Walsh表示の全通常ファイバーと二方向からの合流

Walsh表示を持つ添字類の全通常gradedファイバーを決定。有限五層で6,2,5,12,8類、無限三点の全母数、有限層の中山・右twist・根の置換と二合流点への特殊化を決定。
四窓の全移動模型、walsh_invertible_orbits、walsh_rank_divisor、quantum_indexed と rank_twelve_quantum_limit を使用。通常中山の向きを terminal_image_reductions の巡回式と照合。固定as4の尽性を使用しない。十五次元成分全体に対する類数表ではない。


## 可逆な反対切断によるWalsh全表示の分離と射影安定群

正則Walsh表示の全点で平方行列・六非対角積の同時置換比較が添字保持同型の必要十分条件。正規化の全幾何ファイバーが一点。反対階数16の全射影安定群を復元し例外点は位数960。
walsh_rank_divisor の退化域と固定点、walsh_spectral_fibers の最小性・有限正規化、walsh_symmetric_windows の行列表現を使用。反対階数16の正則表示をすべて扱う。固定as4の追加使用なし。


## 正則Walsh表示の階数低下域の全同型と正規化

正則Walsh表示の反対切断が退化する全点で正規化ファイバーは集合として一点。階数8,10の全同型と周期、12,14,15の共通同型曲面・特異点と平坦な特殊化、正規化の移動固定曲線を決定。
walsh_presentation_space、walsh_normal_quadrics、walsh_spectral_fibers の有限正規化と正則性判定を使用。低階数では rank_fifteen_global_invariants、rank_fifteen_all_ordinary、walsh_rank_fourteen_orbits、rank_twelve_quantum_limit の座標と照合。階数16の異なる正規化点の同型は従来の有限比較を保つ。固定as4の追加使用なし。


## 階数15の表示と剰余域

反対階数15の規格化族の192群を六根の偶符号群と三次対称群の半直積で記述。標数3の正規化、野生分岐と局所長を決定し、剰余全点で四中心上の自由性と左右AS性、混標数で標準解消の基底変更を証明。
rank_fifteen_parameter_orbits と rank_fifteen_rational_quotient の標数零の表示比較を使用。剰余点の証明は rank_fifteen_all_ordinary の有限行列の上界と周辺の一変数・二変数の計算に依存する。付値域の表と再検算範囲は guides/rank-fifteen-check.md。標数3での主張は規格化族に限り、別の分類対象を設定しない。固定as4の追加使用なし。


## 五中心商の一括認識と表示の重複度

独立な中心四次式五本上有限な標準AS窓で五中心商の次元は620以上956以下。十六個の最大60次の正方表示があり、転置対応と64次行列式の一致を証明。Walshでは方向を選ばず全点判定でき、二次像なら下界624で等号例を得た。
prop:five-center-bad-hypersurface の一隅の乗法、prop:five-center-border の残余を延長する方法、thm:depth-growth-gap の五次成長を使用。Walshの全点は thm:walsh-all-quartics と cor:walsh-all-regular に依存する。整性を使わない重複度比較と、整な像の次数の帰結を区別する。固定as4の追加使用なし。


## 低次Extと成長、有限中心商での生成検査

標準有限Frobenius窓で片側の深さ3、反対側の深さ2なら標準ASまたはGK次元5以上。片側有限Oreパラメータへ拡張。有限中心商では第二Torの消滅、または商の第一・第二ホモロジーに対する明示的生成検査がそれぞれAS性と同値。
必要性には lem:normal-finite-necessity と thm:onesided-parameter-cutoff の自由性を使う。四次の方向は thm:walsh-all-quartics と cor:middle-normal-six の選択を保持する。二重複体は有界で低次完全列を本文中に導出した。固定as4の新しい外部入力なし。


## 共鳴商ファイバーの特殊化・正規化と交叉

共鳴量子商の全軌道特殊化・正規性・正規化を決定。通過する成分は量子、Ore、負の三つ。Oreと負の各所属部分を被約化した後の交叉は被約で、次元60の二成分が次元57の三重交叉で会う。
強エタール比較は thm:quantum-universal-chambers の商点でのファイバー積、切片は lem:resonant-common-equivariant-coordinates の正台を使う。全成分の判定は thm:component-nerve、thm:central-negative-ore-walsh、thm:quantum-component-intersection、thm:quantum-log-noncommutative による。通常分類からの成分数の転写は行わず、固定as4の追加使用なし。


## 固定射影と補完商の境界

長さ20の射影を固定する辺をPlücker線形切断のアフィン開部分で表示。全補完商は一つの十五次式の非消滅。平方根の符号被覆に連結成分数の下界を与えた。全630群632命令を同一の入力で再実行し照合。
固定射影には高さ3の最大行列式イデアルのEagon--Northcott分解を使う。局所環で単元ピボットを除いた後の極小性と三元生成を比較する。符号群の指標は境界因子の完全列とエタールKummer完全列で数える。固定as4の追加使用なし。計算照合の範囲はvalidation.jsonのclassification_replay.current_bound_reviewを参照。


十四・十五支持点については prop:fifteen-curvilinear-positive-marks で外側七支持と残余長13を区別し、後続の五二重点または十五支持の全結論を参照していた台帳を訂正した。thm:octic-normal-defect は thm:four-square-common-model の完全跡による規格化を使う。同節の別の系の固定入力はこの議論に不要である。

## 有限辺の一印検査と四次行列

有限辺の全グラフ補完で四移動は恒等。任意の一印を使い、片側支持条件下で未知の辺の四次行列一つが延長を判定。補完核上の開条件を十五次式で与える。
隣接二辺の恒等テンソルと点対の有限性、四移動、二印の補完核を使用。全次数の認証は有限窓の分類に戻す。固定as4の追加使用なし。


## 隣接二辺の復元と楕円八次被覆型の一辺判定

支持条件を満たす隣接二辺の三次交叉は高々四次元。等号がグラフ付き有限Frobenius窓への延長の必要十分条件で、第四枠の射影変更を除き一意。三辺の36次小行列式と楕円八次被覆型の一辺の階数20判定も得た。有限なAS辺では被約な台がr点なら延長する規格化根は2のr−1乗個の被約点。
三次の評価核の上界は行列の階数二以下の余次元だけで証明する。全域のAS性には正次元認識と有限側の別検査を用いる。反転の比較は二印の一意性による。固定as4の追加使用なし。


## 固定有限辺の全補完と三次交叉の余剰

全辺グラフの二切断階数6で有限辺を固定した全補完は空か滑らか既約。外枠を除き四次値から35を引いた次元の射影空間の開部分。二印の最小階数は全四移動の共通部分を切る。余分な三次交叉の枝は全てKoszulで次元列は3倍の二冪から2を引いた値。
有限スキームの跡対合と一辺を固定した階数条件の接空間を使う。四移動の非被約部分での一致は共通部分の式と区別する。長さ六の二平面は段数ごとに選び、非可算性を使わない。固定as4の追加使用なし。


## 二印の四移動グラフと一辺射

一辺の独立な二印から四移動のグラフを非被約構造ごと復元。全辺の評価下界と二切断階数6の下、一始点の四次値35で一辺同型の延長と主束を証明。比較先の四次値も固定点定理も不要。
四次の経路空間の表示から両外枠の作用を取り出し、二評価で切る。固定印による復元の六ピボットと辺上のスカラー比較を使用する。全次数AS性をこの四次値だけからは結論しない。固定as4の追加使用なし。


## 一切断の支持条件と三次交叉の復元

一切断の二像の支持条件と他切断の階数上界から全辺評価と有限Frobenius性を直接復元。余分な三次交叉を線織面の自己交叉で排除し、直線を空間三次へ送る例外スキームの長さ上界2と二重点を決定。
第三の交叉を得る向きは点列の行列式と固定因子、有限像または線織面の自己交叉による。正次元での全次数認識は既存の幾何学的定理を使用。二平面の長さ上界の例では四窓への延長は仮定しない。固定as4の追加使用なし。


## 全忘却ファイバーの最小母数と各重複度での最適性

全忘却ファイバーの通常代表次元は3以下。中山の特性多項式を固定し相異なる根がd個なら4−d以下で、全分割で最適。各入力の最小次元を線型系と構成可能な層の次元で決定した。
一移動の中心化群、閉代表での安定群、多項式窓の零錐同型を使用。三母数は各添字保持類を固定した上界であり、全通常表示の代表次元14以下とは別である。固定as4の追加使用なし。


## 通常表示の代表と特性多項式付きの忘却射

全通常表示の代表次元14以下と45評価による特殊化判定を証明。中山の特性多項式を記録した閉軌道商の有限性を示し、非閉の添字保持類では同じ特性多項式でも三母数の実例を得た。
全域の安定群、零錐のPoisson表示、閉代表のAS性、一移動の共役を使用。有限性は特性多項式を残した商についての主張。通常表示の代表次元の最適性は使わない。固定as4の追加使用なし。


## 全域の代表次元と四十七評価、二平方の有限射影

全添字保持類を代表する構成可能集合の最小次元15を証明。全17成分共通の47評価で一辺の十二次式から同型・特殊化・周期を判定。四三割線では二つの平方の有限自由射影から九正則性を再証明。
全AS半安定性、安定群上界、二単位面と共鳴の全表示及び一辺商を使用。47は評価数であり、分離次数は12の15乗を保つ。四位置の二式射影は既存の全解と独立に使える。固定as4の追加使用なし。


## 三色を許した二十印の障害

三色を許した九正則グラフの局所四型を31代表から全列挙し、拡大グラフとの両立から頂点数11a+12bを証明。九組を得た後は三色から四色への行列計算なしに有限非対称一般成分を被覆。
局所四色の伝播と第一拡大グラフを使う。全探索は有限集合上で完結し、係数の特殊化を使わない。九相手と評価の下界は既存の有限一般点の定理から得る。固定as4の追加使用なし。


## 九組の核による反対同定と二十印の拡大グラフ

被約有限窓の九組の核と評価条件の下、七方向または第一拡大の三相手から反対二位置を同定。非同定時の拡大次数上界二により、未知一般成分の二十印を六閉路と四閉路から排除。
四辺有限被約、両像四次元、左右の非零評価次元二以上と九組の二条件を課す。任意の有限窓での拡大次数上界ではない。既存の四位置での階数、三割線、十印一致を使う。固定as4の追加使用なし。


## 純点曲線の局所平面部分とその閉包

局所平面な純点曲線の全類と通過成分を決定。五次はWの二軌道、六次はTの b=-1/p²、七次はC65の二つの係数条件を避ける開部分。AS内での閉包は互いに交わらない四既約成分。
中心文字の中山不変性と局所平面固定因子、Bell単純スペクトル、七次トーラス、全成分交叉を使う。七次の接次元判定と六次のGram計算は有理係数で再現。純曲線という仮定を孤立点や埋込み部分のある点対応へ拡張しない。固定as4の追加使用なし。


## 局所平面六次の四接合と添字保持同型

全位置で平面三次部分曲線を持たない局所平面六次AS点グラフは六直線族のみ。添字保持同型は p≠0,±1 を符号で割り、最小周期は p²=-1 で1、他で2。通常表示は一添字類上の二類。
一般長一の不変直線からの射影、二つの平面への分解の点鉛筆、三文字のPBW簡約を用いる。四単点の小行列式・極と、多重点の有理数係数イデアル所属は別に検算する。平面三次がある場合や接次元3の点がある場合を含めない。固定as4の追加使用なし。


## 不変直線の一般長と六次の射影

どの位置にも平面三次がない局所平面六次AS点グラフで不変直線は全て一般長1。残余五次の射影は一成分で同型、他は互いに交わらず固定点を持たない直線。
固定長4、局所平面随伴、直線でのPBW性を使う。平面三次のある場合と接次元3の場合を除く。混合項の照合は整数係数の恒等式であり、有限体の標本検査を使わない。固定as4の追加使用なし。


## 四移動が交換する二直線と高次数の残余

一次元点グラフで四移動がねじれ二直線を交換するとき、直線以外の成分は高々一つの滑らかな二次曲線で一般点は被約。二直線外の復元と結線パラメータの長さ上界2を得た。
標準AS窓の点グラフが一次元であることと直線制限の階数2を使う。三次の場合に交換割線の既存排除を使う。六次残余の四次分類、楕円四次の反転の分類、固定as4の追加使用は不要。


## 二次曲線の対応と二十印の近傍による検証

有限非対称側の一般点を二次曲線と二十印の近傍で排除。許容辺一本の三割線も二位置だけの重なりも許し、残る二種類の近傍から総数が11と12の非負整数結合になることを示した。
δが1になる前の計算と三割線の存在は引き続き使う。許容辺一本の場合の排除、隣接二位置と反対二位置だけの重なりの排除、四位置の最終次元上界はいずれも不要。固定as4の追加使用なし。


## 分離三次式と九頂点の部分マッチング

有限非対称の一般点を、隣接二位置だけで重なる場合の射影階数を使わず排除。九頂点の四色上界を手証明と全列挙で照合し、分離三次式の二平面から第三印を復元した。
反対二位置からの延長を用いる。四色の上界は標数に依存しない組合せの主張で、直線間の射影同型には標数零を用いる。固定as4への追加依存なし。


## 有限非対称側の二次式による再検証

有限非対称の一般点の排除に別証明。四位置三割線の完全マッチングと二つの階数一縮約を用い、八方向と六方向の矛盾を得る。
四位置への延長までは既存証明に依存する。六方向の上界は標数零の代数閉体上の点数についての主張で、非被約長への拡張は不要。固定as4への追加依存はない。


## 一般点の固定軸の再検証と交叉の双対化層

固定軸の四辺有限Frobenius部分は純次元59の局所完全交叉で双対化層が自明。一般点の一軸を別証明で排除。楕円八次被覆型の全AS辺でWalsh交叉を反標準因子として切り出した。
固定軸の次元上界には成分被覆後の一軸分類を使わず、有限辺、三段加群、二元商の入射と層の一点拡大を使う。反標準因子の主張は楕円八次被覆型と30節点四次三様体型の交叉の同定を使用。固定as4の追加使用なし。


## 微分成分上の全交叉の直接判定

微分成分の全点で通過成分を一変数六次以下で決定。四面体型との交叉のうち無補正型の閉包は零留数の既約因子で、差の具体例も与えた。
発散零表示からの平面制限、中央合流補題、例外の全退化を使用。体上での判定に根の抽出を許す。計算コードは恒等式と具体例を検算し、一般入力での全分岐の正しさは本文で証明する。固定as4の追加使用なし。


## 一次係数関係の全閉部分と微分成分の小解消

一次係数関係を持つAS辺の四成分と全交叉を決定。S(2,3) の全AS点の微分表示・小解消・特異三類・全通常表示・特殊化を証明し、双楕円七次曲線型とともに一辺で線型判定。
三文字の指定を保つ問題と印を忘れた像の交叉を区別した。固有準有限射の有限性、閉点での中山の補題と平滑多様体のJacobianを用いる。固定as4の追加使用なし。


## 二次因子の全特殊化と特異グラフの通常表示

二次因子のある全AS窓の標準形と全特殊化順序を決定。二次曲面だけの特異な二種について全通常表示・中山・有限位数の類数を計算し、十二次式の余分な符号を分離。
滑らかな二次曲面と二次錐の既存証明のうち双対Clifford環、中心正則列、正規二次式商の次数比較を使用。通常表示を単一の指定twistに制限しない。固定as4の追加使用なし。


## 全AS窓の十二次行列式と外枠商

全AS窓で一辺の十二次行列式により添字保持同型・最小周期・全軌道特殊化を判定。外枠の射影商から有限射を得て、AS値上の全幾何点は一つか二つ。
外枠のPlücker半安定性に対する非消滅と境界形式の次数は本文で証明する。射影的な良い商の標準性質を用いる。二つの幾何点の符号を通常表示の類数とは解釈しない。固定as4の追加使用なし。


## 有限辺と全曲線での四点行列式

点グラフが有限または曲線の全AS点で、指定一辺の四点十二次行列式が添字保持同型・軌道特殊化・最小周期を判定する。
双対化の排除には一般平面への制限、滑らかな曲面での局所双対性、点曲線の有限欠陥公式と四正則性を使う。検算例だけから全称命題を導いていない。固定as4の追加使用なし。


## 反転交叉と一辺の係数降下

反転とWalshの全AS交叉はスキームとして滑らか。任意の一辺からの補完判定は係数体の演算で行え、印を忘れた出力には四次エタール代数で足りる。
交叉の延長では通常の優秀性、正則局所環上の余次元二での延長と高さ定理を用いる。外枠の計算では忠実平坦降下と中心的単純代数の分裂、制限と移送を使う。固定as4の追加使用なし。


## 楕円八次被覆型の一辺判定と全特異点

一辺の二重交代化で楕円八次被覆型を判定し、任意の六平面から反転補完を復元。全特異点で横断二次式は階数六。
二切断と全辺評価の仮定は純関係判定に明記した。有限Frobeniusから全次数へは有限点対での例外を別に検査する。Walsh判定の被約性は楕円八次被覆型上の小行列式についてである。固定as4の追加使用なし。


## 全点スキームの正則性と四歩の行列

全AS辺の点イデアル層は四正則。総次数七から飽和前の行列で全切断を回収し、双次数(4,3)で四移動恒等を判定。
平面の余分な構造は中心文字の表示、曲線は純部分と完全交叉の残余による。有限型の認識と軌道分離の点検は正本の global_as_orbits と constructible_as_recognition の範囲であり、すべての入力定理の再証明ではない。固定as4の追加使用なし。


## 恒等四移動の大域判定と二十点への変形

標準四移動が点スキームで恒等となる全域はWalsh・反転・可換軌道の和。前二者の和を一辺の固定行列で判定でき、被約二十点への変形可能性と同値。
十七成分の被覆を使った帰結であり、その被覆証明には戻さない。二捩れ点付き楕円四次型の新判定、Sklyaninの安定商、Hesse表示の三次商、Bell軸と楕円三次の閉代表に依存。外部認識ノートv59の有限四辺での順次中心と積の判定は独立であり、この定理には使わない。固定as4の追加使用なし。


## 二捩れ点付き楕円四次型の固定曲線による全交叉判定

二捩れ点付き楕円四次型の全AS点でWalsh所属は四移動の恒等性および次数3以上の固定曲線と同値。交叉外は二本の固有直線上に各長さ2または全直線。枝保存節点四次の通過成分も決定。
negative_walsh の文字別Schur微分と動く印、walsh_shift_rigidity の恒等性、量子および反転付き重複の全流入分類を使用。二経路の下限には二捩れ点付き楕円四次型の一般固定長4を用いる。固定as4の追加使用なし。


## 大域被覆の純四次と整節点型

四条件を除く純四次は埋込み長が高々二で各一点は長さ一。接次元二で枝を保つ整節点四次の全母数・AS性・添字保持同型・最小周期・全通常表示を決定。
quartic_single_embedded の四因子とSchur補元による必要条件を使用。十分性は点対の六式と二十二次小行列三本から直接検証し、全次数には positive_rank_recognition を使う。固定長が無限の整節点型も節点の三次部から扱う。外部認識ノートv58の半素性を用いた欠損三判定は別の入力であり本証明には使わない。固定as4の追加使用なし。


## Walshの通常表示と中心上の移動の完全列

Walsh全AS点で射影中心上の恒等移動群はWeil類群。全正規列を決定し、長さ七までで核を復元。中心自己同型の共役類ごとに通常表示は高々16類、量子交点で達成。
一般切断のスタックRiemann--Rochは central_cut_kummer_classification と同じ入力で、位数2と4の指標ごとの差だけを使う。量子交点の通常表示全体は quantum_indexed の四面体の例で既知であり、ここでは固定した中心作用の共役類ごとに全個数を決定する。Vitoriaの量子同型判定と通常表示の分類は区別する。固定as4の追加使用なし。


## 30節点四次三様体型の横断単純と分裂の類

Walsh全AS点の横断単純は一軌道でA1の2+2かA3の四薄単純。偏極中心とKummer類で同型、Brauer類で移動を除く同型が決まる。次数二の鉛筆は階数三の二重被覆に固有。
一般超平面接続の平坦性、巡回群の同変Koszul分解、K3の随伴、Bertiniの既約性定理、Kummer列を用いる。閉超平面の任意の商に有限大域次元を要求しない。横断推移性の証明は窓の射影分解と局所のEuler形式を組み合わせる。既存の印付き中心の定理を入力とし、固定as4の追加使用なし。


## 有限四辺の全次数認識と中央対合の未知数

四辺有限のWalsh認識で中央の非零矢の階数は合格時に34以上。長さ6までの商を使う既存の中央対合検査を、各始点で未知数440個以下に縮小。
長さ6への短縮自体は middle_relation_test の既存結果である。ここでは合成整域性と中心四元上の自由性で必要な階数下界を出し、位置ごとの二対合の方程式を縮小する。指定方向の不合格と全方向の不合格を区別する。固定as4の追加使用なし。


## 三割平面の跡と階数十九の因子

指定軸に届く三文字階数19の成分は三割平面の非AS因子だけである。二軸非AS点の全局所環を決定。両向き二元点で四つの非AS因子は常に横断する。
対称軸からの変形に対し軸方程式の零化イデアルを除いた環で三文字行列式を扱う。一般の階数十九のAS性は未決であり、全点の認識定理は引き続き適用する。固定as4の追加使用なし。


## 反対座標積の重複度と三文字階数十九の実現

反対座標積の十一次から十六次の小行列式は軸イデアルの一乗から六乗。三文字階数19はW上に存在し、閉包と指定軸の交叉は二元商の十三次元軌跡に一致。
軸の近傍では二つの有限辺を相対的に比較する。反対座標積と最高テンソルの反対切断は区別する。階数十九の実現は有限Frobenius候補としての主張で、全次数正則性は別問題である。固定as4の追加使用なし。


## 八点の対合と両対称性

八点で台上自明な対合があれば両対称。反対階数6では四表示の全同型と通常ファイバーを決定。階数8も含む必要十分な平面表示と六対の同型判定を与え、階数8の一変数族を構成。
反対積の階数差は階数2の関係の場合のみ使用。平面表示からの全次数正則性には可約な反対核の既証判定を使い、補助計算は有理数上の局所長と記号係数での対称性等を照合する。固定as4の追加使用なし。


## 単元の商と八点以上の台の移送

四空間の単元倍の商を五つの線型形式の既約行列式で構成。台が八点以上なら全点を固定する射影安定群は高々二元で、点を分解せず同型と周期を判定できる。
相対的な商では点環の各幾何学的繊維に完全跡を仮定する。冪和の検算は有理数、台の移送の一般証明は有限エタール代数と一位置での延長による。位数二の核について必要条件を得た段階である。固定as4の追加使用なし。


## 有限辺の二印と乗数判定

有限辺の二印の重みを非被約な点に延長。一般の五領域で190個の重みから二十点の分解体を復元。全有限AS窓で点環同型を固定後は三つの行列で同型判定。
二印の延長は六式の零点が有限な範囲。三重点と六次式の例は辺の計算に限る。分解体は固定束の鉛筆による対称群を用い、全点の乗数判定とは適用範囲が異なる。固定as4の追加使用なし。


## 二段目の三標準形と接触平面

四本の法方向で二段目の三標準形と解消を決定。各座標環は一意分解整域で有理特異点を持つ。両対合が零なら接触を固定した最小階数を全域で決定。
有限AS窓への適用では四移動のスキーム上の恒等性と辺の有限性を使用。三段目の最小値は補助方程式上での値である。標準形の特異点については明示的解消と構造層の高次消滅で証明。固定as4の追加使用なし。


## 四移動の二次係数と残る辺の四次係数

長さ三以上の印で四移動が選ぶ二段目の成分を決定。正規既約な平坦完全交叉。四次係数で長さ四と五以上を区別し、交叉上で三段目の階数を制限。
四縮約の完全交叉と点スキーム上の四移動を用いる。三代表の有理数上の検算と射影特殊化で全域を扱う。補助成分への所属はAS性の十分条件ではない。固定as4の追加使用なし。


## 二重点の奇行列の全低階数点

四辺非零・共通核なしの奇行列で階数24未満の被約部分を決定。十三次元三成分、二連結成分。階数20と22の全点で核込み次元23以下。
第一群の底で全辺非零かつ共通核なしとする。一般点についての旧証明からは点ごとの行列恒等式と商計算のみを使う。有理係数による全イデアル検査。固定as4を追加使用しない。この三成分は補助方程式の成分である。


## 三行列への射影の一般繊維

一般の三行列への射影で階数8以下は対称三空間と三点を除いたねじれ三次曲線の被約和。階数9以下のイデアルはその二乗で階数9の点はない。
三行列の一般性を仮定する。六変数の有理関数体で上界を、良い一点の標数1009で二つの階数下界を検査する。七変数の恒等式は整数係数である。固定as4の追加仮定を使わない。ここで得る解のAS性は主張しない。


## 六次行列の零点の一般七空間切断

八次因子の六次行列の一般七空間切断は次数48種数65の二曲線と十点の被約非交和。飽和イデアルを四次9本と五次22本で生成し、四族の横断階数と二曲線上の退化因子の次数704を決定。
内部の八変数切断と六次行列を使用。固定as4からの追加入力はない。新しい補間は標数101から標数零へ移す。四点での横断二次式は有理数上で計算する。四族が八次因子の全特異成分を尽くすとは主張しない。


## 交換子錐の特異集合と八次因子の法錐

二重点の交換子錐の特異集合を小解消し、可逆な対称部分で奇行列の高次小行列式を二つの差で決定。両差非零で半単純な方向の八次因子の法錐は二つの四変数二次錐の積。
内部の二重点の奇行列と行列分解を使用。固定as4からの追加入力はない。小行列式は被約特異集合に制限して等式を取る。法錐は半単純方向で両差が非零の場合の主張で、局所環全体の積表示は仮定しない。


## 四つの階数一と補完の二次条件

四辺が階数一で共通核のない二重点の階数24未満を決定。階数20の補完スキームは六次元の錐、八次元平面、特殊時の四次元平面と原点の長さ21の平方零部分。AS候補の次元上界はこの枝で17。
内部の三群と二巡回の式を使う。固定as4からの追加入力はない。階数20は第一群の底と奇行列の条件であり、第三群の全解をAS窓とは同定しない。長さ21は固定した底の補完スキームに関する値である。


## 二重点での共通核の階数下界

二重点で共通核の三位置連続を排除。節の仮定下の全AS点で共通核は奇数部分の階数24以上を強制し、規格化後の次元は23以下。冪零交換子の式の転置を訂正。
固定as4からの追加入力はない。内部の反対位置の二縮約を巡回利用する。上三角な枝で第二式から得る列は −Wᵗy であり、可逆な場合も W の行空間が関係する。誤記はこの枝の次元評価の同次性に影響せず、反対位置の定理は冒頭の上三角性しか使わない。


## 長い印の共通行列と低階数軌跡

有限部の長い印で対合比の共通行列を構成。全非零比で階数六以下の台と四頂点の局所環を決定し、比±1の階数6から9を小行列で再証明。比−1は二枝の共通切断上で比較する。
内部の法座標の式と一段目から三段目の消去を使用。低階数の別証明は一般被約性の結論に依存しない。係数環は有理数上で比を可逆化した多項式環。元の切断の有限体計算は独立な照合として保持する。固定as4の追加入力はない。


## 曲線の三次制限と有限台イデアル

点曲線で余因子の最大階数は20−2d。純部分と全体の三次式を復元し、有限台イデアルの乗法から孤立長と埋込み長を分離。曲線から曲線への特殊化で次数一定なら孤立長は増えない。
内部のグラフKoszulホモロジー、偏極の三階差、純曲線の余長と同次数特殊化での局所二倍則に依存する。点の解消への比較と三次式の商による乗法復元を直接証明。検算の完全交叉では逆系の通常の積対合を使う。固定as4の追加入力はない。


## 余因子の乗法表示と有限部の分岐

余因子の二十行行列で四辺有限性を判定し、一組から非被約点環と窓を復元。有限被約開を切る次数360の不変式、非両対称の有限AS域の分岐の純次元74、曲線状の印の補完四十七式の高さ29を得た。
内部の三次分離、二十点の有限完全交叉、対辺の有限性、四文字の評価下界、有限成分の直接決定を使用。一辺の判別式はSegre多様体のHurwitz形式であり、一般論の新規性は主張しない。ここではKoszul分解から次数を導き、Grassmann埋込みの射影正規性と標数零での簡約群の完全可約性を使う。固定as4の追加入力はない。


## 有限三重根の局所長と三平方

有限窓の三重根で旗の等号と長さ6、7、8を判定。全中央支持4・両反対非同定の有限AS窓では右下成分の非零位置が空でない配置のうち長さ8以上の枝に三平方の一致と法座標の零点の一意性を証明し、次元上界を71に改善。
内部の四平面射影、有限点スキームの平面・直線切断と反対平方の支持長を使う。全係数検算は有理数上で、重み付き局所交叉は有限自由置換で通常の局所交叉数に戻す。固定as4への追加依存なし。次元上界からその枝の空性は主張しない。


## 一辺と四枠の半安定商

全AS窓で一辺と四枠の安定性・多重安定性が同値。半安定軌道極限は全て対応し、一辺の極限を与える一径数群を冪変更なしで延長できる。両半安定商は同型。
内部の点グラフの純次数別定理と一辺主束を使用。閉軌道判定にはKempf–Nessとアフィンの一径数群判定を使う。半安定商は閉代表の一致を表す。厳密半安定点の同型判定は別途必要である。固定as4の分類を追加仮定にしない。


## 一辺における安定性の全点検査

一辺だけで四枠安定性を判定。四辺有限な標準有限Frobenius候補では一辺の安定性と同値であり、局所Hilbert関数に3以上の値があれば全次数正則かつWまたはB。全幾何点用の有理係数検査を実装。
内部の四枠での旗による有限検査と局所交点数、最大小行列式、非安定有限窓の二成分定理を使用。局所環の表示にはWeierstrass準備とSmith標準形を使う。固定as4の成分数に依存しない。安定な候補のAS性には別の認識が必要。


## 一辺の半安定性と極限

全AS窓の一辺がPlücker半安定。二段の全極限を四枠へ持ち上げ、一般の重みを九方向に帰着。有限点グラフで安定性は同値。差があれば動く接次元2の平方型で0123のみ。
内部の四枠の二行評価、四移動、正規列、指定辺延長とHilbert–Mumford判定を使用。固定as4の成分数に依存しない。全Plücker閉包でのAS性は主張しない。


## 三重交叉で一移動を保つ接続の制約

負・反転・Walshの三重交叉全域で一移動のPicard作用から通常表示の変形を分離。通常側から非零巻数を得るにはWalsh単独点と可約な環状曲線上の反転接触の双方が必要。
内部の反対曲線・点対応のスキーム・全三重交叉の安定群を使用。Koszul複体でのSerre双対の符号とLuna切片に依存する。通常側の巻数全体は未決定。固定as4の成分数・接続関係を仮定しない。


## 有限位数表示の閉代表と二次曲線からの接続

有限位数中山の各共役類で通常表示の相対閉族が四位置飽和の閉包の閉代表に残る。二次曲線接点の反転合流像は量子・Oreと交わらず、純平方とは例外一類で交わる。原始Walsh二像は中央・Ore・量子と交わらない。
内部のAS半安定性、アフィン極限、最適参照系、鉛筆定理、交叉分類と横断表現に依存する。Kempf–Ness判定とLunaの切片を使用。固定as4の成分名や個数からの推定はない。閉代表への主張は非閉軌道そのものへの延長を含まない。


## 反転とWalshの通常側での接触

二本の二次曲線の有限BW点で、全四通常表示と通過する通常六成分を決定。反転側の中山±iの二成分が合流し、Walsh側は分かれる。五つの飽和像閉包の局所全交叉と一般ファイバーを求めた。
内部の環状鉛筆、有限点での二成分局所環、Hilbert–Mumford判定、Kempf–Ness判定、Lunaの強エタール切片を使用。固定as4の個別成分名との対応を次元だけで仮定しない。原始スカラーの二成分が交わる通常関係を両符号で構成した。全通常成分の交叉表ではない。


## 周期1の像での全体の有限模型

通常表示の像に全AS空間と包含でホモトピー同値な十二点がある。これを含む像を与える通常graded成分は最少九つ。九成分側の周期1の像とその閉包から基本群への全射を得た。
生成点を含むZariski位相での主張。負交換の二端、反転鉛筆の交換対合と対角極限は内部の表示から得た。量子三角積には quantum_indexed.tex に記した既知の同型判定を用いた。固定as4の源の成分分類を仮定せず、通常側自体の閉路の存在も仮定しない。


## 全AS空間の連結性と特殊化

全AS空間は七連結成分。生成点を含むZariski位相で64個の既約閉集合から12点に強変形収縮し、所属集合への写像もホモトピー同値。116交叉、53指定層、九成分の511通りの和を決定。
通常表示からの写像を保つ同時収縮と基本群の像の計算法も得た。枠群での幾何学的同型を扱う。閉点だけの位相や複素解析位相を用いない。一般周期1の十二成分の和は通常表示の像全体とは異なる。有限固定開集合の15連結成分は全体への結論ではない。main の外部入力 538f1713 は保持し、本節の依存には加えない。


## 有限辺における純関係の二分法と六割線成分

二切断階数6で四辺有限なら純関係は空または長さ6。グラフ条件下で標準有限Frobenius条件の外は六割線成分に一致し、その射影次元は77。全標準AS対象の最高テンソルはボーダーランク8以上。
この77次元成分は隣接二切断の階数条件だけで定義した空間における成分で、AS成分に追加しない。分離には二切断階数6と全点での両側評価下界を使う。有限Frobenius条件を通過した有限辺の全次数判定を残す。


## 有限辺の平面切断と純関係

二切断階数6で四辺有限なら純関係は長さ10の平面と同じスキーム。長さは0,1,3,4,5,6に限り、台が空間を張るなら0または6。長さ6の全表示と同値条件を復元し、正次元の認識実装で交差計算を省いた。
長さ6の分類は標準有限Frobenius条件を満たさない入力に関する。有限側でこの条件を通過した入力には引き続き全次数の判定を使う。長さ1,3,4,5の実現性を主張しない。


## 曲線状一点支持での安定群と通常表示

点環が長さ20の一点支持で曲線状なら射影四位置安定群の位数は1または2。三次指標に隣接局所式と反対対合を加え、位数4,5,7,8,10を排除した。最小周期1なら射影安定群は自明で通常表示は一意。
従来の七候補は一位置での三次指標だけの必要条件である。位数7では局所環の零因子での約分を避け、反対位置での平方の比較と三次交差を使う。位数4の計算は有理数体上の多項式恒等式と終結式を用いる。残る位数の実現性は未決である。


## 直線の有無、二次条件と標準四移動

直線を持つ点で全成分を検出する最少数は10。固定直線を保つ通常表示は二切断上の五次以下、三つの直線配置なら二次式だけで極小素を選べる。直線を保つ標準四移動の冪の共通最小指数は6。
三重交叉では閉端点を含めて直線がなく、楕円の四つの閉軌道では通常表示で保たれる直線が標準四移動では必ず動く。三つの配置を使う選択は既存の十七成分定理を用いる。一般の極小素分解を実行したわけではない。


## 正次元の入力と十七成分の局所化

正次元なら二隣接階数6と四つの片側三次係数階数20だけで全次数AS性と同値。曲線の印からの認識も復元前に適用できる。十七成分の閉包は正次元かつ最小周期1の九点の局所化で検出でき、この点数は最少。
純関係を消す議論では、位置を巡回して切った二つの核が直交する。曲線の印の議論では両側複体の縮約空間と本来の交叉を区別する。九点の検出は既存の被覆と交叉表の帰結で、任意入力でのAS検査とは分ける。


## 三点の四次式とPfaffian切断

一辺の十五の最大小行列式が共通因子を持たず、独立なものが十三以上なら三点四次式で外側枠を消去できる。有限辺全体と曲線の一部で、一位置の同型・軌道特殊化の分離次数を十二の十五乗とする。
標数零。切断の中間コホモロジー消滅はGrassmann多様体の標準束と小平消滅、Serre双対から得る。特殊化の復元では最大特異成分の二次式と横断点の一次係数関係を使う。適用域外での十二次の十分性は仮定しない。


## 正次元を含む点グラフの三次交差

二隣接階数6と両側評価階数3以上だけで、三次交差の超過は連続純関係と同値。標準有限Frobenius条件は対辺の純関係不在だけで判定でき、正次元なら全次数AS性とも同値。認識実装では有限時の交差計算を一組に短縮。
切断の二つの持上げを引き、負に捩った接束の切断を得る。特異点の根基を保つ導分、曲線の次数の一致、二次曲線上の束の行列式で排除する。正次元での逆向きに限り既存のAS判定を用いる。


## 有限辺の三次交差と任意入力の判定

二隣接階数6で四辺有限なら、標準有限Frobenius条件は任意の一つの三次交差が次元4であること、または指定一辺の純関係の不在と同値。全入力のAS判定で四次交差計算を省ける。
有限完全交叉と両端作用だけで入口を証明する。有限側の全次数性には従来の別検査を残す。六平方の例は三次交差上限を達成する。


## 楕円八次被覆型の全曲線型での有限性判定

反対階数8の楕円八次被覆型で非被約な反対曲線の全鉛筆の辺の有限性を決定。分岐候補は最大8点、各々平面三次式の最大公約因子で判定。Walsh外の非平面既約曲線は三捩れ一類だけ。二重二次曲線の三直線層は通常五類。
非被約側でも曲線の厚みを保って議論し、固定非零積を与える曲線を全て復元する。二重二次曲線では冪零方向も含む積と安定群を用いる。


## 被約反対曲線の正次元辺

楕円八次被覆型の反対階数8で被約な全曲線・全鉛筆の辺の有限性を決定。整曲線での正次元は巡回四元群による二面体型だけで、最小周期1、通常類は滑らかなら6、節点なら3。環状曲線の支配分割では二捩れと三捩れ例外一類を得た。
曲線の復元・二捩れ交叉・四位置共役と最高直線の巡回式を使用。既知の楕円二面体例からの逆向きは点和とモノドロミーで証明。個別の通常分類表は使わない。


## 楕円八次被覆型の積超曲面

楕円八次被覆型の反対階数8で積超曲面への双有理性と次数を証明。次数は反対鉛筆の二次・三次小行列式の最大公約因子で決まり、全鉛筆の有限性を直線と部分因子で、二平面でのWalsh交叉を貼合せの跡で判定する。
曲線と二束の記述、二捩れの交叉定理を使用。基点の厚みと次数は本文で証明し、有理数上の十一例と重複度10の行列式で検算する。


## 有限二印の全点での帰属

四辺有限な標準有限Frobenius窓で、相異なる二印の反対縮約が零なら非被約でも両対称AS。純テンソルを含む反対核は全点で反転・Walsh二成分に帰着し、その外は全非零一文字で中支持4。
二列の三次テンソルの恒等式と共通直線の一周から証明。異なる印での二軸の強制には通常分類を使わない。同一印には既存の最大接点被覆を適用する。


## 二組の四位置比較と交叉上の通常八類

二次元の第一Extが二組なら共面は第三組に延び、二組だけなら全て二軸AS。四つの二文字制限で全同型・周期・成分を決め、Walsh交叉は倍率が負一と同値。射影一移動64個を実現し通常八類に分離。
通常分類の表を用いず、四端に沿った交換比と二軸を復元する。交叉例で射影一移動、通常同型と中山スペクトルを別々に数える。


## 三組の通常表示と成分の交叉

二次元の第一Extが三組の二型を積表示に縮約。有限被約性の検査前から全次数AS。三組では楕円八次被覆型のみで、通常gradedファイバーは0から3類まで全て実現し中山は位数2か6。
通常分類の尽性を仮定しない。六印の接空間から置換に伴う倍率を除き、四位置の共役作用から通常表示を数える。
三巡回の位数6は一つの通常表示の中山であり、添字類での最小位数ではない。


## 二次元の第一拡大の組数と対称性

被約有限窓の第一Ext次元2の組は四組で完全対称、十組へ延びる。三組なら全て反対階数8の両対称AS窓。二標準形と24置換以下の全同型・周期判定を得て、両周期の例で閾値の鋭さを証明。
通常分類の尽性を仮定しない。四組で対称表示があり、三組では通常表示の有無を一移動の同型で決める。
二例の成分判定を三組全体へ一般化しない。


## 切断の第一拡大と完全対称性

被約有限窓では第一Extが二次元の八組で完全対称となり十組に延びる。隣接三割線の第三印間の第一Extは非零。次元1なら二組以下、2なら六組以下を全復元。三段目の隣接行の階数を例外込みで決定。
固定as4の尽性を使わず、二次元Extを持つ四頂点切断の点加群の組から射影同定を復元する。
通常同型への帰着は完全対称な通常表示同士に限る。非被約窓へこの判定を延長しない。


## 有限一般点の隣接射影

隣接二位置の残余では三段目の階数24・射影階数6が全域で成立。無軸の有限成分の一意性で四位置三割線を隣接七条件と四次の復元から排除。射影は全域9以下、有限なら積1。全繊維の精密評価は補足として保持。
固定as4での通常分類や通常像の閉性は仮定しない。積の例外では三段目の形式解と実際の有限窓を区別する。


## 自由語と指数増大

四つの非AS因子上で経路の指数増大を全点で証明。有軸の有限窓ではASと多項式増大が同値。無軸で五中心商の長さ8までの上界により四因子を一括棄却。
固定as4は用いない。行列表示は四元のうち最後の矢だけを非可換係数で動かす。
失敗率はEuler式で直接得る。外部の相対完全性を要しない。全特殊化への経路下界と四次中心次元5を課した商下界を区別する。無軸での上界通過だけをASの十分条件としない。


## 五行対称表示と四因子

五行対称表示を非被約配置でも一辺から復元。回転で相異なる四つの非AS因子が有軸の全非AS点を覆う。一軸で二重・三重の横断交叉成分を決定。
固定as4の成分表や通常像の尽性に依存しない。標準中間座標の一般周期4は非AS窓の主張である。
五次式の偏導検査は因子上で必要、四標本の近傍では十分。無軸全域での十分性を仮定しない。余因子曲線の次数19への限定にはAS仮定を要する。次数21の反例はAS被覆の結論に影響しない。


## 有限窓の反転と三割平面

有限一軸は非ASでもWalshのみで滑らか、失敗は固定軸ごとに三成分。二軸でも交代二形式で判定。無軸の標準中間座標はWalshの非AS因子を与える。
固定as4の通常分類を使わない。二軸は同じ辺の二向き、一軸は共通軸に沿う二辺を使う。
三割平面では一標本で二印の開条件を持ち上げ、二次式の入射の既約性で全許容値に拡張する。
無軸の非AS集合すべての記述は主張しない。


## 有限一軸の交代形式と二元商

有限一軸の交代形式は各一本。全階数対は順序を除き (10,10) のみAS、非ASは (6,10),(6,8),(8,8)。二元商の印を全点で復元。階数8側は二鉛筆で同型分類。
固定as4の分類や通常像の尽性に依存しない。射影の有限双対性とモナドの導来Homを使う。
四辺有限、一軸だけの仮定を課す。二元商の印は同時の二元座標変更とスカラーを除いて扱う。
双次数 (5,5) の零化式と有理四次の直像対合を使い、階数対を尽くす。


## 対辺の有限性と全点判定の分岐

任意の六関係で点対応の有限性は片側の六次と逆側の四次の二行列で決定。標準有限Frobenius窓では対辺二つの四行列だけで有限性を判定。
固定as4や外部のAS開性定理は不要。有限性の検査では六式のKoszul複体の計算を、偏極の次数の一致を使う前で切り出して用いる。
四辺有限AS点の被覆は各段のbar開集合による一般化安定性と有限性の開性を使う。
全体の開性は両分岐を構成可能とした後に導く。被覆の個別幾何入力全てを再監査したとはしない。


## 最小中山位数を保つ全参照系の下界

周期1の像の参照は最小13個、各類で最小中山位数まで保つには14個。包含極小な系は各16通り。スカラー二種の剛直例も内部構成。
スカラー例は循環語から内部構成し、法97の四中心商と良還元で認証。
非被約点の局所長は6,4,2,4で、固定源のI接点（2,2,4,4）と異なる。
二重八乗根の下界には内部構成の特異鉛筆一つを使う。
特異四値の安定群の台帳は、固定係数からの移送を要さない本文の証明と内部検算に合わせた。


## 二重二組の参照の下界

中山指数1133で全通常表示が共役な二類に尽きる添字類を構成し、1133の必須性を内部で証明。
分解極限での全次数正則性と良還元、四位置群の直接計算を用いる。固定as4との行ごとの対応は入力しない。


## 位数二の最適性と負交換の全一移動

負交換でzが0,±1以外の周期1全域と滑らかな二次曲面全体の全通常表示・twist連結性・中山を決定。最小中山位数2の全添字類に必要な参照は四つで最適。
七次の三例と負交換の一点は全て内部の全次数認証を持つ。固定as4の通常符号型源は入力しない。
z=−1への一般の安定群の特殊化は主張しない。二次曲面は別に全枝を扱い、交換増大点も含む。


## 双楕円七次曲線型での中山位数と位数二の必須参照

双楕円七次曲線型の全通常ファイバーに線型中山公式を与え、全周期1点で最小中山位数2を証明。三つの台から0002、0222、2222がそれぞれ必須。
内部の双楕円七次曲線型の全域表示と全一移動の記述を用いる。as4の三重符号・スカラー負型の通常分類を仮定しない。
194台は行列式が恒等的には消えない台を数える。各点には行列式非零を別途課す。


## 孤立文字四乗の八通常表示と二つの添字類

三重符号の二平面条件を四乗項の有無によらず全次数の必要十分条件とした。孤立文字四乗が残る八通常表示の添字類は反対階数6と8の二つで、両者の全通常ファイバーは八元。
固定DIRECT338のPH1八対象・スカラー負型への移行・反転所属に対応。
今回は通常分類もAS性も内部の巡回式と二次双対の正規列から示し、固定表の係数は入力しない。
固定源のpとここでのvの記号に注意する。全添字比較は追加点を含む点対応を用いる。


## 四単純根の内部分類

四単純根0123の四曲線と28表示を内部証明。二語を加えた非閉類の平坦特殊化、安定群、全通常表示と最小中山位数を決定。十四参照のうち0123は必須。
既存固定版SEMISIMPLE_FOURTH_ROOT_SIMPLEの源との対応は従来の比較定理を参照する。
新しい被覆証明は源の係数、AS判定、尽性を入力しない。二つの切断の線型演算だけを
既存のverify_external_open_orbit_component.pyから再利用し、入力は内部のBell係数表から作る。


## 三重原始四乗根の内部還元

二直線と一平面から全次数を証明し、三重原始四乗根を低位像と一曲線へ内部還元。曲線の添字類はアフィン直線、二例外値を含む全通常表示と最小位数を決定。全周期1類に十四参照。
比較先は既存固定版SEMISIMPLE_QUARTER_SIGNED_HYPERPLANEと同BASES。
今回の係数消去、低位像、両反対対称な残余曲線の全ファイバーは固定表を入力しない。
四次交叉の候補と二次双対の一次生成右イデアルのコロンから全次数を確定する。
二つの例外値の群増大と、最小位数4で1113または1333が必要な層を区別する。


## 原始四乗根行列式の二成分と十五参照

原始四乗根行列式の八スペクトルを最高から直接分類し、四添字類の全通常表示と二成分を内部証明。最小中山位数を保つ参照は全周期1類で15個に縮小。
固定as4のFB1八行の48通常類と整合する。今回は固定六関係を入力せず、最高語と点対から導いた
二直線族で全域を証明。正則性は三生成商の双対の二次完全交叉、Ore添加、良還元による。
第十四・十五成分の両符号で verify_primitive_quarter.py が内部行列を作り、
verify_external_open_orbit_component.py の証明書関数をライブラリとして再利用した。
OS1の添字像との旧比較は prop:order-sixteen-clifford-images に分離して保持する。
旧出典の各係数・変換の再取得やas4全体の独立検証はここに含めない。


## 一移動の共役と通常表示の有限位数

一移動の各連結成分を一トーラスと中心化群の単冪共役で分類。中山位数がnを割る通常表示は成分ごと高々16n³類で鋭い。正階数の四乗根は7参照で成分内最小位数を実現。
外部の通常分類への依存は追加しない。七参照の指数は直下の固定表に従う。
線型代数群の極大トーラスの共役と全射による像、標数零の簡約群のアフィン商の閉軌道分離を使用。
非連結群の半単純共役の還元は本文で証明した。一般の代数群論部分の新規性は主張しない。


## 最小中山位数と固定スペクトル表

全周期1類に最小中山位数を保つ21参照スペクトル。固定as4七型と38行を照合。中山の冪で拡げた64多重集合は38軌道、反対代数込み23軌道。
固定 uedakazushi/as4 commit 57f6b7e615d4b97135d688f11752f98841d9eb6f の
research/proofs/GLOBAL_CLASSIFICATION_ATLAS.tex（blob 77297186b69a9374ecba00dc3d3c93ae7355afd2、
thm:global-classification-atlas、tab:global-terminal-index、右twist規約と中心的合成）および
research/CLASSIFICATION_ATLAS.csv（blob e7936f57142f77f52b7d4fdd8619c95d42ecc6bb）の
位数・指数四組・操作の全38行を再照合。先頭行を除き最初の三欄をカンマ区切り、
末尾を含めLFで揃えたSHA256は a4ad19d0ae51a0468615abe63e43a5c42e9f8080ee8b4dc7f1fec708bd45c1ef。
四乗根の二直線と21参照の存在証明は内部の最高切断、全AS半安定性と最小位数八の証明による。
38行の展開は比較用であり、終端全係数・全AS証明の独立検証や源成分数の移植を含まない。


## 交換子の同時消滅と二つの射影

二つの跡零部分の一致から、交換子が直線に入る部分空間では片方の射影が4次元以下と証明。六・七次元の射影を同じ方法で扱い零縮約を導出。 交換子の直線値の次元上界を適用。as4の終端分類を使わない。


## 重根1と二つの射影

二つの非自明単冪の固定直線が異なる底で、射影差の跡二つから三段目の行列式を復元。禁止条件下の核次元は0,4,8。二十次元族を一般可逆性で排除。 旧階数24の特殊点で二次写像は七次元の線型包に支配的。as4入力の追加なし。


## 単根1の交換と行列式

二印の共通固有方向で三段目の行列式を一次式の八乗と決定。非零核と第二の絡み合いが同値で、核次元は8。未知成分の9+l下界に適用。 係数片側零と二種のJordan型を含む。as4入力の追加なし。


## 重根の四位置の繊維

重根の四位置で三段目の核を8,10,12次元に層別。四段目は非対角で6次元以下、対角で8次元以下。底と補完は22,23次元以下でWalsh一意性を再証明。 κ=1での階数低下を分離し、対角の他の値で定数項の消滅と四段目の可解性を同一視。as4入力の追加なし。


## 四位置の全解と四段目の繊維

四位置の三割線と相異なる二根の入力で三段目の核を十変数で完全に表示。四段目の四変数切断は四軸を台とし、根基との差は長さ一。全繊維は7次元以下、底と補完は24次元以下。 一辺型の単冪積の自由度を訂正し、18次元の族を階数24で排除。 四つの行列の個別の重根は許す。係数の非消滅と二組ずつの基底の独立性を使用する。三段目の全32式と四段目の五つの二次式を検算。as4の追加使用なし。


## 二印の隣接射影と巡回添字

有限非対称一般点の二印で、二方向の延長障害を導出。三割線なし・四辺階数1・反対一組解の下で核次元9以上なら底は17次元以下。巡回添字を訂正し、一本と隣接二本の排除も射影で証明。 一つ目の三割線の強制は階数24の個別例に依存しない。二本目も二方向と十九次元の入力上界だけで強制できる。独立な階数検査は保存。as4入力なし。


## 三割線の補間

三割線上の三次補間行列の特性多項式を決定。重みが二値となる制限係数の全スキームは二点・三直線・二点抜き直線。二印の三角形判定と奇偶性を照合。 二値条件は冪等式で課し、有理数上で全八イデアルを照合。一般被約性と九正則性は独立の入力。as4の使用なし。


## 異なる二印の捩れと貼合せ

有限Frobenius窓の異なる二印で反対縮約が零なら、射影次元上界は階数2で71、階数3で72。両列が無捩れなら両対称、非両対称部分は70以下。 次元は上界で、各層の非空性や等号は主張しない。三次式の縮約の一意性と有限辺の五関係の一致を使用。as4の入力なし。


## 有限点の純テンソル排除

三生成のねじれ巡回テンソルは基底変更前に次元10以下。三次元接点の一辺は43以下、四テンソルは73以下。有限一般点の反対核の証明を三次曲線分類から分離。 全一次元数の上界は有理指数行列と三乗根体で検査。既存の二つの九次元族による強い評価と成分所属は保持。as4追加依存なし。


## 対称部分の微分と有限二成分

有限対称窓で両モナドが束なら微分階数は一軸100・二軸99。一般点で一軸だけの成分を直接排除し、二印の重なりと合わせ有限二成分被覆を短縮。 既存の一軸滑らかさの鎖写像法を有限Frobeniusの束の領域に直接適用。相手軸の有無は点グラフで判定し、符号分類や特殊点の大域所属を経由しない。as4追加依存なし。


## 正次元辺と多項式窓の証明経路

正次元の階数判定を有限Frobeniusの三定理へ直結。多項式窓で切片・Artin変形を分離し、星積とEuler降下から有理同変な完備環比較を適用。 Pym Proposition 2.9 は比較用。形式比較はKontsevichのアフィン形式性を使う。葉層の六成分は一般平面制限と接空間計算で直接決定。自己双対の符号は本文で直接照合。先行性未確認。


## Ore射影商と三曲線

Ore商の正規化はP(1,1,2)。導手は三重面曲線の二倍と負の二対曲線の和。純平方・中央・負の三交叉曲線の全局所長と無限遠のピンチ点を決定。 量子商上の像の被約閉包と、その中の曲線間のスキーム交叉を区別。導手は跡双対の直接比較による。as4新規依存なし。先行性未確認。


## 量子商の正規性と導手

量子射影商の非正規点は可換点のみで欠損長1。正規化は三変数の回転群不変完備環、下の環では二次項だけが欠ける。無限遠三層を含む全局所判定。 Lunaの強エタール横断、簡約群の完全可約性、Pieri則を使用。可換点の証明では45次元接のSchur分解のみを用い、形式量子化は不要。先行性未確認。


## 量子射影商と純平方商の交叉

量子射影商の正規化は二二次式の三次元多様体を位数384の群で割ったもの。無限遠の全閉軌道を決定。純平方商とのスキーム交叉は被約な二尖点曲線。 既知の量子同型の面値による判定はVitoriaと比較。有限作用、商の射影境界と交叉は内部証明。商前のスキーム交叉は主張しない。先行性未確認。


## 純平方射影商の正規化と導手

純平方射影商の正規化はP(1,2,3)。非ASの階数4点だけで長さ1の欠損を持ち、全AS商は同平面から一点を除いた面。量子境界は次数12で切られ、被約閉包は二尖点の有理曲線。 位数192の母数群と等係数面を使用。一般事実としてアフィン直線の標数零でのエタール単連結性、Legendre表示、有限正規化と完備化を使用。as4からの追加入力なし。先行性未確認。


## 純平方安定商と全通常表示

Sklyanin型の全安定商は重み付き射影平面P(2,1,3)の判別式補集合。楕円曲線と非零標点で分類し、対向階数6を含む全安定ファイバーで通常表示は16,8,14,13類。 非退化域の定理を位数4に機械的に適用せず、鉛筆と双対を直接処理。族には整な底上での射影平坦性判定、楕円曲線の局所Weierstrass表示、Zariski主定理を使用。外部as4入力なし。先行性未確認。


## 非退化四生成Sklyaninの入力と全根

非退化四生成Sklyanin表示を楕円曲線と移動点で一様化。gradedはe、indexedは2eで分類し、全gradedファイバーは16類または例外8類。点対応、中心正則列と全次数AS性も内部証明。 Smith–Staffordの既知結果の必要部分を内部証明した。noetherian性やTHCRの圏同値は別入力。全根・比較の先行性は未確認。Staffordの別のS∞に関する未確認入力は使わない。


## 四重直線商と共通閉軌道の内部入力

指定四重直線商の三次剛性と周期1を内部で証明。三次元数と非退化性から位置依存を符号交代に限定。共通閉軌道はアフィン極限定理、接錐は拡大Rees環の証明へ依存を明示。 固定as-decidabilityの四重直線商の結果との比較は維持する。ここでは全AS純関係排除と三次PBW基底を使うので、有限Frobenius性だけの外部定理まで再証明したものではない。Huneke–Swansonの比較とStacksの次元公式等を区別する。固定as4入力の変更なし。


## 三生成商と二つの一次拡大の独立検証

三生成Sklyanin商の滑らかな場合と特異な場合、Hesse表示の全域、中心一次元のPBW判定、可逆Ore拡大の全次数正則性を内部で証明。既知の比較出典を保持。 sections/regularity_inputs.tex は Iyudu–Shkarin、Itaba–Matsuno・Matsuno、Braverman–Gaitsgory、Liu–Wang–Wu の既知結果の必要部分の内部証明であって先行性の主張ではない。通常量子環の中山公式・四生成Sklyaninの結果までこの証明で置換しない。固定as4入力の変更なし。


## 一辺の24次行列式

一辺の24次行列式で全AS軌道を分離。任意の退化辺との比較、微分階数45、62評価と分離次数24^15により同型・周期・特殊化を判定。 四矢の行列式型半不変式を用い、必要な分離は直接証明。既存の36次版を保持。固定as4への追加依存なし。最小性・新規性は未確認。


## 点曲線から特異曲線への有限射

Walshの点グラフは高々一次元で、曲線は一般に被約、次数は6以下で最適。中心の一般K3切断の特異点から次数を復元。楕円五次二類では通常四次中心の特異部分の楕円正規五次へ二倍写像を得た。 K3のPicard数上限と四次中心商を利用。固定as4の追加入力なし。先行性未確認。


## Walsh全体での中心と移動

Walshの全AS点で横断単純の同変持上げにより次数安定化を孤立化し、有限台のサイクルから点スキーム上の四移動の恒等性を証明。全点で四次中心系は基点無し。偏極中心と有限な印による同型・周期判定を得た。 標準スタックでの局所表現を比較に含める。固定as4の追加入力なし。先行性未確認。


## 一隅の行列恒等式と中心の被約ノルム

点グラフの次元によらず一隅の四行列恒等式から中心有限性・合成整性を証明。頂点指数aで長さ4aの中心系は基点無し、四移動のa乗はスキーム上恒等。Walsh全AS点は指数4で中心級数一定。全入力の別判定を得た。 有限辺での小次元単純の不等式と標数零でのPI理論を利用。固定as4の追加入力なし。先行性未確認。


## 楕円五次の標数零での実現と全移動

楕円五次二類の全次数AS性を標数零の四次中心商で認証。各類の通常表示は二類、中山は全て負恒等。正の移動構造は奇数で二類、偶数で四類。両indexed軌道は安定。 既存の良い還元と独立に、四元による商のソクル判定を適用。固定as4の追加入力なし。先行性未確認。


## 整五次と楕円五次の二移動

正次元AS認識の整五次を検証。種数2では余法束で三次鉛筆を構成。楕円五次では二つの移動を独立に許し、四指標の共通零点を次数3の切断から求め、局所長2,1,1を決定。 有限体還元による既存の限定とは独立に、二移動を代数閉体全域で扱う。良い還元による実現の検算も保持。固定as4の追加入力なし。先行性未確認。


## 有限Frobenius窓の六次

正次元AS認識の六次の場合を有限Frobenius条件から直接検証。対合は二つの反不変微分、位数4は全複比の三位置の重なりで排除し、二重被覆の三文字商の次元を束で決定。 二重被覆や反対縮約の既存の計算を利用。固定as4の追加入力なし。先行性未確認。


## 二元障害の係数体上の復元

四辺有限の二元障害を二次曲線上の42行20列の行列または十五個の四次小行列式で判定。成功時の核は二次元で、有理入力から商の両基底を有理数上で復元できる。 既存の有限辺と二元障害の一意性を用いる。固定as4からの追加入力なし。新規性未確定。


## 有限固定開集合の交叉

固定部分が有限な開集合は十五連結成分。交叉は反転とWalsh、Bell二成分の二組のみ。長さ8の三成分は滑らかで開閉。長さ4の境界と固定族の非平坦な基点はちょうど長さ5。 既存の被約交叉と各表示から導く。固定as4からの追加入力なし。先行性未確認。


## 一般固定長と長さ五の閉性

全十七成分に有限固定開部分が稠密。一般固定長4が十二成分、8が三成分、20が二成分。固定長5の滑らかな層は有限固定開集合内で閉じ、長さ8への特殊化はない。 Smith--Staffordの四次元Sklyanin点グラフを従来と同じ範囲で使用。固定as4の追加入力なし。先行性は未確定。


## 固定長五の全層と曲面の三軌道

固定長5の全AS窓は曲線の七行と曲面三軌道で尽き、全て周期1でQのみを通る。被約層は滑らかな既約61次元。滑らかな二次曲面軌道の上では印が射影直線に増える。層内の全特殊化と通常ファイバーを決定。有限固定長8はP,S,双楕円七次曲線型の三開部分の直和。 固定as4の追加入力なし。正則性の降下には固有射の形式関数定理を使用。先行性は未確定。


## 四移動の固定長の値域と長さ五の特殊化

全次元で四移動の有限固定長の値域は4,5,8,20。平面と整二次曲面の全標準形で決定。曲線固定長5はQの滑らかな61次元層で、印は有限平坦二重被覆。七行の閉包と個別軌道の特殊化を決定。 固定as4の追加入力なし。固定イデアルは有理数体上で比較し、打切りは既証の上界から保証。先行性は未確定。


## 曲線の固定長五の添字軌道と通過成分

一次元グラフの四移動固定長5の全窓を添字同型で分類。印付き七行、二印の自由な交換、全安定群と通常ファイバーを決定。可換窓に収縮し、通過する成分は二次錐型（交叉表の Q）のみ。 固定as4の追加入力なし。印交換は有理関数恒等式、平行移動は一般および例外での係数比較による。先行性は未確定。


## 一次元グラフの固定長と長さ五の通常表示

曲線グラフでは四移動の有限固定長は4,5,8に限る。6を二次部で排除し、5を実現。長さ5の全窓を中心文字付きの水平Ore表示で与え、全母数の必要十分条件、最小周期1、共通台と孤立点の有無を決定。 固定as4の追加入力なし。回転の式を中心補正から直接導出し、標数零での係数恒等式と有理例の四次交叉・局所長を検算。先行性は未確定。


## 五次の余長と固定長の増加

曲線グラフで四移動の固定長が5か6なら、純五次に非Gorensteinな接次元3の点があり、唯一の二次曲面は二平面の和。平面三次の中心表示と水平Ore表示を併せ持ち最小周期1。対角三式を Q,la,lb に還元し余長2を直線切断で復元。 固定as4からの追加入力なし。平行移動の排除は二通りの多項式消去で検算し、二次錐の次数評価と中心のイデアル商は直接証明。新規性は未判定。


## 純局所平面曲線の固定部分

純曲線グラフで接次元3の点がない場合を、滑らかな楕円五次の二類、四移動の固定長4の六次、固定長8の七次に限定。一般に四辺有限な二成分では純曲線なら楕円五次を除き三生成水平Ore表示を持つ。二中心の異なる七次の固定曲線例外は三類。 固定as4の追加入力なし。形式座標と余法束の議論は本文で示し、七次の係数は有理数上で記号検算。新規性は未判定。


## 全域の一辺復元と四移動の固定印

全標準AS窓の四移動は固定点を持つ。一辺の81行48列の最大小行列式で固定スキームを復元。全域で一辺の像は局所閉で新二枠の主束を得る。全成分・同型・特殊化・通常ファイバーを一辺に還元し、二辺の商を対合のグラフと同定。 固定as4の追加入力なし。自由作用の一般商の書誌照合はStacks Projectへの接続が403で未了。主束の証明は相対接空間とエタール局所積を直接使い一般商の存在定理を要しない。先行性は未確定。


## 接次元三の配置と一辺の延長

接次元3の任意の二点は四移動不変直線で結ばれる。曲線上で三点以上の全配置、同型類と最小周期1を決定。二点指定は九次元線型関係で全位置を復元。接次元3の点か曲線上の平面三次の印があれば一辺の同型は射影的に一意に延長。 二文字の非退化一関係の標準形は可換化から直接導く。既存の三生成の水平表示と正則正規一次式の結果を利用。固定as4への追加入力なし。先行性は未確定。


## 平面三次の印と不変直線

一次元点グラフの平面三次の印を一辺で認識。印の有限スキームの全長は最大6、共通中心七次以外では最大4。三印以上の全型、二印の全表示、五印以上の軌道・安定群、七次共通中心外の局所長3以上の全類を決定。 一次式系の変曲因子は既知の手法（Pereira, Vector fields, invariant varieties and linear systems）。AIF・Crossrefへの照会はHTTP 403で、書誌細部と先行性は未確認。行列式の非消滅と長さの評価は形式解と局所環で直接証明。固定as4への追加入力なし。


## 引戻し交叉の冪零元と六次の三割線

引戻しを含む31交叉のうち16件は被約、10件は三次に冪零元を持つ。六次の反対縮約の因子が特異点を通る場合にも余法加群での消滅から三割線を構成し、三部分配置を一括排除。 Plücker二次式の既約性、Hilbert–Burch解消、既存の有限窓の七次検出を使う。四次の単射性は有理数上の二族で示し、素数65521による階数下界のみを使用。固定as4への追加入力なし。


## 引戻しの交叉イデアルと共通中心七次

可換窓の商点の全厚化で六枝を比較。引戻し成分を含む交叉イデアルを十五変数へ縮約し、二重五件と六重の被約性、一次中心との交叉と引戻し成分自身の特異集合を決定。共通中心七次の平面七点による同型・特殊化と全通常ファイバーを復元。 標数零の完全可約性、共変式の有限生成、Pieri則、Eagon–Northcott解消、Hilbert–Burch解消とPlücker方程式を用いる。被約な切片の形式比較は既存の自然接錐の補題に依存。固定as4の追加入力なし。三変数テンソルの固有スキームの既存研究についてCrossrefの書誌照会はHTTP 403で未確認、先行性は主張しない。


## 片側四回の評価と一辺の最大小行列式

有限Frobenius窓の両側点ファイバー条件を片側四回の三次式階数20に縮約。一辺の最大小行列式の六次で有限性、一次元なら八次の一数値で次数・算術種数・有限余長を決定。 数値的因子空間の有限次元性、射影束の直像、低次外積のCauchy分解、Serre双対、Koszul複体の超コホモロジーを使用。固定as4の追加入力なし。三次式の判定の先行性は未確定。


## 六次の二割線と有限固定スキーム

四条件を除く純六次で単純な二直線だけが直線なら必ず交わる。一次元点対応の有限固定スキームのソクル次元を決定し、四移動が有限位数なら局所完全交叉で長さ0,4,8に限る。 正規化での単元の完全列、楕円曲線の短いWeierstrass形、正則列とEagon–Northcott解消、Artin局所双対性を用いる。有限位数は点グラフの自己同型に対する条件。固定as4の追加入力はない。先行性は未確定。


## 二辺の行列式と巡回商

二辺の36次行列式で添字保持軌道と全AS点間の特殊化を分離。各辺の滑らかな商の積で全窓を階数20の開部分に降下し、二次障害を四次巡回商に表示。 Kronecker箙の行列式型半不変式を用いる。非消滅・分離・商をここで直接証明。標数零簡約群の完全可約性、正則埋込みの随伴次数環、滑らかな全射のエタール局所切断と忠実平坦降下を標準事実として使う。半不変式の一般論に対する新規性は未確定。固定as4の追加入力はない。


## 二辺の延長・有限群と中央一次数

一位置からの延長は隣接二辺の十六次小行列式だけでスキームとして決定。有限射影安定群は位数9600以下。四次正規商の判定は長さ6まで。 既存の二窓延長のうち三次交差空間による部分だけを使用。標数零の線型代数群の滑らかさ、有限群の完全可約性、Riemann–Hurwitz公式とHurwitz上界、楕円曲線の偏極と自己同型の標準事実を使う。有限線型群のJordan定数は文献取得が403で未確認のため使用しない。先行性は未確定。固定as4の追加入力はない。


## 片側反転の通常表示と中央矢作用

片側反転の全通常表示・twist・中山位数を決定。等調和五直線型のCY二表示と一般周期1の十二成分の位数分布9,1,2を直接証明。中央二次数を貼ると四次商の検査は長さ7まで。 従来の固定as4との条件付き比較は別に維持する。新しい外部入力はない。Bellの変換の台の外でPythonの浮動小数零が生じる箇所を厳密な零に変更し、旧検算も再実行。


## 正規四元と打切り商の片側ソクル

四・二頂点の順次正規四元は次数順を問わず、有限商とAS性を打切り商から同時判定。同次数なら最上次数の片側ソクルだけで足りる。Walsh検査は長さ12まで。 零因子を初めから除かず、正規元の冪による捩れを除いた後の自己同型を使う。Noether性は有限商から証明。次数の二次モーメントは整数次元の恒等式。固定as4の利用、新規の外部定理の追加はない。既知の正規列の結果との先行性比較は未了。


## 有限商のソクルと最初の不完全次数

次数2以上の昇順の四つの順次中心元について、有限商の次元と片側ソクルだけで全次数AS性を判定。順次正規元でも十分。有限Walsh検査の元の経路は長さ5まで。 必要性で中心正則列の二項自由解消による環変更を用いる。十分性では商の完全対合、第一Torの生成元数、短完全列のホモロジーだけを使う。固定as4には依存しない。正規元の部分は十分性に限る。新規性は未確定。


## 有限四辺の中心方向と非有限側の残余

グラフ条件の下で非有限側の残余イデアルは単位。四次中心の検査を35方向に半減。Walsh階数14の例外点で代表と中心元を固定し、非決定的な失敗を修正。 補間の最小性には点集合の分割ごとの可約式の次元を使い、一般超平面切断の外部定理は不要。Walsh例外点では標数97上の軌道、標数零への持上げ、全次数の自由性を区別する。固定as4の終端分類には依存しない。新規性は未確定。


## 通常twistの反復と一移動の共役

一移動の16乗方程式で通常twistの最短距離と必要な出発点数を判定。量子多項式は直径3以下。双楕円七次曲線型は全点で最大三組に分かれ、有限濃度は0,2,4,6,8。 線型代数群の標準事実（連結簡約群のBorel部分群と極大トーラスの対の共役性、旗多様体の固有性、根空間分解、標数零の単冪群の中心列）を使用。非連結群の固定対と必要な同時可換化は本文で証明。四窓の一移動と通常右twistの規約は既載の通り。固定as4の尽性は不要。新規性は未確定。


## 全通常表示への有限還元と濃度

全通常表示を有限個の出発点から一回の右twistで生成。射影四乗の位数上界7は連結成分を保つとき最適。全ファイバーの有限性と濃度を判定。 Sierraの一移動による再構成との区別は四窓節に従う。標数零の線型代数群のJordan分解、半単純元の極大トーラスへの包含、単冪群の三角化を使用。七直線の全次数認証には既載のLiu–Wang–WuのOre拡大定理を用いる。固定as4の終端分類は不要。新規性は未確定。


## 直接証明と固定代表の比較

二次曲線の比較族を量子退化と二点の微分でWalshに直接包含。七次のBell境界・有限辺の次元比較・楕円四軌道から固定出典との照合を分離。 固定 as4 の仮定は比較の四つの系に明記した。既存の固定資料の採用範囲と未検証箇所を引き継ぐ。依存索引による切り分けは全証明の監査ではない。


## 一辺からの点グラフの数値復元

左右の評価検査後、一辺の階数一つで有限性、二つで曲線次数・種数と有限余長を決定。六次の二次係数行列から一辺と四点の鉛筆を復元。 新しい数値判定は通常graded分類に依存しない。二次係数行列による復元には古典的な反射層、双対性と行列式の性質を使う。


## 七次の全点表示

一次係数関係により七次を検出して二中心を復元。全七次を微分Oreと八係数で分類。後者は四次行列式の非消滅だけで65次元成分の全AS点を与え、同型・周期・特殊化・安定群・全gradedファイバーは三次元トーラスと有限交換で決まる。 固定as4の尽性を使わない。旧滑らか表示のうち、完全交叉性と両軸での条件だけで使える証明箇所を明示。先行性の判定は留保。


## 点グラフの四移動の有限固定長

新規の外部分類入力なし。Hilbert–Burch、Eagon–Northcott、Buchsbaum–Rim と Buchsbaum–Eisenbud の標準的完全性判定を使用。二行四列の長さ比較は原稿で変形により証明。平面商例の正則性は内部定理 thm:plane-quotient-all-marked。検算範囲は research/guides/reproduction.md。

## 四辺有限の全標識と二印の四根・十八点

新規外部分類入力なし。標数零で平面曲線の双対性と有限エタール被覆を用いる。二印の独立な数論的検算は python3 computations/verify_two_mark_monodromy.py。F1009の二値とF53の一つの底で、三段目の行列を全交換子から作る。Eagon--Northcott分解による四次商の二十次乗法特性多項式とHensel持上げを主原稿で証明。全二印コードと照合用の四検算は research/guides/reproduction.md。全標識の群は原稿 elliptic_mark_groups.tex の幾何学的証明だけでも従う。

## 楕円八次被覆型の非AS境界と有限二成分の入力

新規外部分類入力なし。点ファイバー開集合内で二方向の錐を同時に保つ双対数変形を計算し、共通一次因子の持上げを証明。射影表示での交叉を扱う。有理数検算は単根と重根で接次元61,73,73,74を比較。関連検算は python3 computations/verify_binary_failure_crossing.py、python3 computations/verify_binary_secant_obstructions.py、python3 computations/verify_binary_apolar_rank_test.py、python3 computations/verify_binary_reverse_orientation.py、python3 computations/verify_binary_component_crossing.py、python3 computations/verify_elliptic_tangent_components.py。有限接次元3の所属に使うHesse特殊化は局所量子表と有限成分下界で閉じる。分類の検証範囲の取得法は research/guides/reproduction.md。

## 正次元の辺の階数判定と全入力の再現

新規外部分類入力なし。証明内で旧AS定理から使える段落を指定し、評価階数から全次数を導いた。python3 computations/finite_rank_recognition.py --as-only INPUT.json で三検査の外、真、偽を区別。入力は下記と同じ。正次元では全八方向で三次小行列の生成空間を九次まで有理数上で反復。検算は python3 computations/verify_positive_rank_recognition.py、python3 computations/verify_finite_rank_recognition.py、python3 computations/verify_binary_sextic_exclusion.py、python3 computations/verify_integral_sextic_exclusion.py、python3 computations/verify_smooth_sextic_exclusion.py、python3 computations/verify_elliptic_quintic_trisecants.py、python3 computations/verify_elliptic_quintic_overlaps.py、python3 computations/verify_elliptic_quintic_as.py、python3 computations/verify_elliptic_quintic_koszul.py。楕円五次の標数181での次数16までの検算から標数零・全次数への移行は elliptic_quintic_regularity.tex の中心切断と持上げによる。

## 曲線印の左右双対と自動正則性

標準のSerre双対、二つのアフィン開集合による層コホモロジー、合成の錐の完全三角、有界射影複体の導来圏とホモトピー圏の比較を使用。新規外部分類入力なし。曲線・曲面の次数上界は有限Frobeniusと点ファイバーだけでの内部証明を使用。三支持では厳密半安定窓の証明中の接次元3の段落だけを使用。経路の有限検査から無限完全性を推定する箇所はない。

## 有限四辺の検査と矢作用

新規外部入力なし。有限側の生成点への移行は一般化閉性のみ。軸の特殊化、二元商の二方向、四次中心と交代形式の判定を併用する。有限性から全所属までの検算は python3 computations/verify_finite_rank_recognition.py（SymPy, python-flint）。入力は python3 computations/finite_rank_recognition.py INPUT.json で有理数256項の配列。65521での全行階数が得られなければ有理数計算に戻る。非正則の錐は有理重根だけを調べれば足り、平方根は四次元の正則表現。正次元の辺は対象外として明示して返す。点検と証明の範囲は finite_rank_recognition.tex。旧有効検査も保持。以下も再実行した。python3 computations/verify_binary_secant_obstructions.py、python3 computations/verify_binary_apolar_rank_test.py、python3 computations/verify_binary_reverse_orientation.py、python3 computations/verify_bisymmetric_finite_test.py。

## アフィン極限、飽和、交叉の共通入力

as-decidability v0.63 固定 01e9ee6f74ddf0a4a3f92f65efc3deddbead6d08 の papers/sections/complementary-cuts.tex（blob cca357aa764aab1f87cd96c8e608de381cdb566a、cc-four の矩形評価）と four-closure.tex（blob 2175a8366e36fe6ca131b8cd0f60fcd2d53c21ec、fc-profile, fc-four の主張と一径数群の場合の証明）を参照。閉包結論と適合基底の方法は同出典の既知結果。affine_as_limits.tex では二行上界から六順序統計量を決め、三重の際は挿入した一文字の移動から直接証明。以後、旧台帳の fc-four(2) 依存は AFFINE-AS-LIMITS で置換できる。商の開性に必要な全点認識や、指定四重直線商に対する別の固定入力の検証とは区別する。再現は補題・定理の一般証明による。有限標本なし。

## 最小中山位数8の全軌道の内部証明

固定as4の尽性・AS性・通常自己同型群は最小中山位数8の全軌道定理には不要。階数2の鉛筆の全抽出は python3 computations/verify_eighth_rank_two.py、三表示と特殊四値の群は python3 computations/verify_intrinsic_eighth_pencil.py。外部検証器からは単項作用検査の関数と体の定義だけを再利用し、入力表を読まない。固定曲線との一致、通常分類全体への比較には引き続き固定出典を使用。EIGHTH-UNIPOTENT-DIRECT では階数低下時の三連交代を排除し、ここでの fc-four(2) の使用も解消。大域飽和自体とは区別する。再現は Python と SymPy、Singular で二コマンドを実行。両対称の全次数定理を有限検算と分ける。

## 平方型から曲線への復元

python3 computations/verify_eighth_square.py は固定源なし。四表示に分け、両階数3での有限群候補を全て決定。比較用 python3 computations/verify_external_eighth_pencil.py --finite FINITE.json --infinity INFINITY.json は既記の反対対称性用の有限・無限遠二入力を再利用。固定as4の曲線の存在・AS性は維持し、両階数3の通常分類の尽性と母数剛性、階数低下点の四根の区別を内部証明に置換。固定 L_RESONANT22 の階数2の尽性は未置換。

## 二重八乗根の偶射影

両射影階数3における平方必然性と、一方が階数3なら非平方分解型を排除する証明を内部化。通常分類の一覧や外部係数を使わない。平方型と階数2の残余、全域の存在と通常比較には引き続き固定REPEATED22を使う。検算は Python、SymPy、Singular で python3 computations/verify_eighth_hyperplanes.py。

## 位数八の実支持と有限群

通常分類の依存を二重二組に限定。固定as4 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/REPEATED22_COMPLETE.tex（thm:repeated22-complete、blob 7a105ff84497e8598d314cd5671d85c9bdb86624）と L_RESONANT22.tex（thm:rank-two22-complete、blob f5970d6ffe46e3567580918adb7a712b9047e4a7）で集約・射影階数別の対象を再照合。全証明の再監査ではない。四単純については verify_eighth_intrinsic.py が全支持から六関係を生成し、従来の外部検算器の旗と量子極限の関数を呼ぶ。係数表不要。二重二組の単冪排除に fc-four(2) を維持。固定の通常分類からの比較と内部還元を区別する。

## 周期一の最適中山位数上界

固定as4のdirect321、323、325と支持・指標・小行列式の方法は共通する。位数16で実支持階数を下げる固有基底の存在、二冪化、奇数六型への還元を内部で検証。全位数上界とその鋭さは外部の通常分類を使わない。verify_order_sixteen_support.py は python-flint と Singular 4.4.1 を使い、係数表の入力なしで全候補から計算する。verify_bell_eighth_intrinsic.py は SymPy で二構造を直接再構成。全達成点の尽性・通常源の表示番号との対応などに既存の固定入力を保持。位数16四型とは内部還元後の四型であり、元の全位数16スペクトルについての主張とは区別する。

## 支持格子と正規一次直線列の最小位数

固定as4 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/SEMISIMPLE_DIRECT321_BOUNDED_SPECTRA.tex（blob 64ee746d8559e9ec6dc635dd2ea5594958a49f3e、1–70行、thm:direct321-bounded-spectra）に支持格子による規格化がある。Koszul指標も同系列の方法であり新規性を主張しない。個別文字での二冪計算と正規一次の五類は本稿で証明。位数16の四型について同じ固定direct323/325のblobと対象スペクトルを再確認した。通常像とF8の等式には両者の局所分類と低支持の従来の入力を残す。第五類のBell同定だけに固定四単純の個数を使用。楕円六軌道の全ファイバーに外部係数表は不要。

## 追加五成分の内部構成

七次族の閉包は次元65の実在と接上界で成分になる。K_mu の代入は固定CN1なしでBell二枝を同定する。位数3,4の四成分は楕円商の証明から内部構成し、通常源の OS1・AZ2 との比較にだけ従来の表示を使う。全点の所属と一般周期の表にもこの構成を適用。十六不変式は fc-four(2) の閉極限入力を保つ。Pym等の従来の文献・他の証明依存を一括して検証済みとせず、固定as4の中山位数比較は別に扱う。

## 十七成分定理の直接証明

SEVENTEEN-DIRECT-COVER は通常graded分類の38終端の尽性を使わない。四次の平面制限と量子極限、半回転の二捩れ点付き楕円四次型への包含により最後の使用を除去。従来の条件付き記録は保持。OS1・AZ2などの個別証人、Poisson側、各成分の全次数認証等の個別入力を独立に監査したという意味はない。通常源との比較・中山位数の上界は別の依存関係を持つ。

## 三生成商と楕円五次の直接被覆

通常分類を外した範囲と個別入力を区別する。FOUR-EXCEPTIONAL-TERNARY-BASES には従来の OS1 と AZ2 の四閉軌道の認証を使用。三十八終端の尽性は使わない。QUINTIC-ONLY-WALSH は有限辺の成分定理と従来の五次の全次数認証を使用。全被覆の通常分類への依存は四次部分曲線の残余（純次数4,6）へ縮小。先行性と外部証明の独立監査は未了。

## 量子窓の全通過成分と有限辺への応用

固定as4の38終端を使わずに二単位面と積一の二対を処理した。ALL-QUANTUM-COMPONENTS-COVERED の旧条件付き記録は保持し、強化は QUANTUM-COVER-WITHOUT-AS4 を参照。七次閉包の同定、有限量子平面の二表、位数4の楕円接点族とその全有限境界も分類入力を外した。共通面値1でのPoisson六成分については従前の文献入力を維持する。全十七成分の上界での通常像被覆の使用は引き続き明示する。

## 星積による形式比較と全流入の変形環

Kontsevich, Deformation quantization of Poisson manifolds, arXiv:q-alg/9709040 のアフィン形式性と普遍星積を標準定理として使用。原文再取得は通常・権限拡張とも403。係数の収束、巡回形式性、Pym Proposition 2.9 を今回の比較証明に用いない。六枝の列挙・大域化ではPymの入力を継続。先行性と外部証明の独立監査は未了。

## 全多重交叉、厳密な所属集合と最小周期

十七成分と閉極限について固定した外部入力を継続。新たな外部分類は不使用。全交叉はAS開内の被約構造。先行性の独立確認は残る。

## 二捩れ点付き楕円四次型の二次式と二成分交叉

閉極限と成分被覆の固定入力を継続。新たな外部分類への依存なし。指標別行列式は整数係数の多項式で検証。純平方と例外の交叉について既存表と五重交叉の証明に反する結論文を訂正。先行性は未確定。

## 中央とWalshの四次式と重複度

閉極限等の固定入力を継続。三次商の中心に関する外部の分類表を用いず、四次までの評価とsocleの消滅から導出。恒等式は有理数および原始三乗根の体で検算。先行性は未確定。

## 対数二成分の全点と交叉

固定入力は継続。階数二の三型の有理数上の線型計算を追加。quantum-log-noncommutative の四面値を quantum-face-resonance の規約に従い一斉に逆数に訂正した。重複、単位面、積が負一の条件と既存の結論は不変。先行性は未確定。

## 平面例外・一般被約性・量子交叉

固定as4、閉極限およびPoisson六枝の外部入力は継続。一般被約性の移行では被約形式比較だけを使う。二つの新規検算は有理数と多項式上であり、全チャートの関係加群と飽和イデアルの事前計算は行っていない。先行性は未確定。

## 純平方の全所属と中央三次式の合流

固定as4・閉極限・Poisson形式比較の外部入力は変更なし。新規計算は有理数上の行列核と例外型の反巡回方程式の逐次線型消去。対数錐の合流と中央との交叉は本文の付値弧と明示族で証明する。先行性の主張は留保。

## 多項式窓の被約形式比較と五重交叉

PymQuantumP3 の Proposition 2.9 は比較用。arXiv、著者ページ、DOI とも再取得は接続403。今回独自に示した自然な一次同定は被約完備局所環の抽象同型だけを使い、引用先の同変性や特定の量子化の微分を仮定しない。9次は零ファイバーの多項式対応の上界で係数表は未算出。五重交叉の尽性には固定十七成分定理と閉極限の仮定を用いる。

## 中心印と負・純平方・反転の交叉

外部追加なし。閉極限は従来と同じ fc-four(2) の仮定。可換流入では既存の六枝と純平方分類を用いる。正規化と特異集合は被約な三次曲面鉛筆型のAS域での主張。

## 負・反転の全交叉と周期表

閉極限の仮定は global_as_invariants.tex と同じ。十七成分の表には固定as4を使用。交叉族の同型と端点の計算は本稿内の厳密計算。

## 成分別の全周期と中央表示

固定出典は従来通り。二捩れ点付き楕円四次型の閉代表からの引戻しに fc-four(2)、全成分表に固定as4を用いる。中央表示は本稿の三生成判定と Braverman–Gaitsgory のPBW定理を用い、固定as4は不要。反転との交叉の被約性はパラメーターへの逆像についての結論。

## 原始量子商と周期四

外部入力の追加なし。非閉全域の閉代表には固定 fc-four(2)、一般周期から閉軌道の他成分を排除する箇所には固定十七成分定理を使用。原始量子商自体の五成分判定は局所接錐定理から独立に導く。

## 一位置比較と対称性

外部入力は変更なし。全AS点から閉代表への移行には、固定 as-decidability の fc-four(2) を従来と同じ条件で使用する。トーラスの判定と閉AS点自体の分類には不要。外積複体の非零モードの必要条件だけを面重複数に依存せず利用し、全量子ファイバーの復元は quantum_universal_chambers.tex による。

## 平面制限と六重交叉

外部の固定入力は変更なし。Poisson枝との一次同定には polynomial_window_poisson_components.tex の星積比較を使う。今回 arXiv 原文の再取得は403で未了。最高重みの共通特殊化自体はこの形式同型を使わない。python3 computations/verify_pullback_intersections.py で平面上の五形式の全入力微分を有理数上で検算し、例外場の座標変換と極限も検算する。

## 最小中山位数八の全表示と二次核

固定 as4 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs 以下の QUANTUM_I33_REDUCTION.tex（5084c249a7e063a9335c218e9501cbd67d59707d）、H_FILTRATION22.tex（d5e2ac624431dc73333e78e371df0a0bc1867c82）、MODULI_THREE_CYCLE_AND_TWENTY.tex（55b88824ff019c447473e619aeb44eaab6648ef3）の通常同型条件と全群を再照合。源の全次数AS証明は既記の固定入力とする。以下「二重八乗根残余の全反転74像と全高位終端の還元」で指定した有限と無限遠のJSONを順に FINITE, INFINITY とし python3 computations/verify_external_eighth_pencil.py --finite FINITE --infinity INFINITY を実行する。母数名lam、根a、元テンソルは同じ規格化で与える。外部の表を保存しない。全語の多項式恒等式、核、小行列式、特異値の全置換候補と整数指標を検算。滑らかな核での全安定群は曲線上で証明する。

## 四単純奇数終端の全共役の区別

固定 as4 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/SEMISIMPLE_EIGHTH_ROOT_ODD_COMPLETE.tex（bc380844651b3f8b4e71563c0a1ea182d50dd4c0）の同型規則・m=4027の二根と四支持を再照合。以下の「四単純八乗根の全像、Bell合流とWalsh量子流入」の quantum_limit 用JSONに edge_flags=true を追加し、python3 computations/verify_external_eighth_images.py --input PATH で旗・Lie階数・対角指標を再現する。入力表は外部に留める。正則性は固定入力、全indexed安定群の計算は内部証明。

## 全AS開集合とBell追加単純の最小位数

固定 as4 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/SEMISIMPLE_EIGHTH_ROOT_ODD_COMPLETE.tex（bc380844651b3f8b4e71563c0a1ea182d50dd4c0、全体）の二文字指標・同型規則・全自己同型を再照合。GLOBAL_CLASSIFICATION_ATLAS.tex の一回のtwistによる全被覆を使用。商の飽和には既記の as-decidability v0.63 fc-four(2) を使用。十六式は存在と停止手順で、係数実算なし。Clifford三族の四位置閉包は内部の全点AS性と基点を用い追加外部入力なし。

## 中山位数と終端像の合成

固定 as4 57f6b7e615d4b97135d688f11752f98841d9eb6f。research/CLASSIFICATION_ATLAS.csv (e7936f57142f77f52b7d4fdd8619c95d42ecc6bb) 全行、research/proofs/ の GLOBAL_CLASSIFICATION_ATLAS.tex 1–160、SCALAR_MINUS_TERMINAL_COVER.tex 1–98、MODULI_MINUS_MIXED_THREE_ZERO.tex 1–70、MODULI_MIXED_FIVE_COMPLETE.tex 1–98、SEMISIMPLE_DIRECT329_BALANCED_BINARY_PLANES.tex 1–115 の分類・閉包・スペクトルを照合。python3 computations/verify_terminal_orders.py --atlas PATH で固定CSVのblob・重複・型別の個数と公開二表示の中山を検算。CSVなしでは巡回式のみ。外部定理内部の再証明は含まない。

## 全成分の交叉

component_nerve.tex。成分表と閉代表は前節の固定as4・as-decidability入力に依存。python3 computations/verify_negative_reflection_incidence.py で有理数上の64語、Q(i)の多項式恒等式と特殊点を検算。全点での通過成分と商像の交叉の区別を維持。

## 双楕円七次曲線型と二つのBell成分の全交叉

septic_transport.tex。閉代表がASであることに [as-decidability v0.63 fc-four(2)](https://github.com/uedakazushi/as-decidability/blob/01e9ee6f74ddf0a4a3f92f65efc3deddbead6d08/papers/sections/four-closure.tex) を使用。固定blob 2175a8366e36fe6ca131b8cd0f60fcd2d53c21ec の重みと極限の証明、cl-transfer の適用範囲を照合。内部の全AS辺定理で出典の仮定を充足。出典内の全依存の独立再検証は未了。成分表は固定as4に依存。

## 全次数認識と全軌道

global_as_orbits.tex。全点判定と軌道分離は内部の定理の合成。固定as4は十七という個数と対応表に使用。全極小素の展開、打切り次数の実算、包括的監査は未実施。

## 全AS成分の決定

seventeen_global_cover.tex。固定as4の全38終端の被覆を cor:all-graded-image-seventeen-cover 経由で周期1と量子窓に使用。固定出典の独立監査・全計算の再実行は未了。各成分全AS点の判定は別義務。

## 七次閉包と低次数の族の帰属

septic_component_closure.tex。python3 computations/verify_septic_component.py と python3 computations/verify_quintic_septic_connection.py 。接階数190だけでなく実在する枠付き65次元族を併用。固定as4は周期1と不変直線の既知所属に使用。新規外部入力・全稿組版・独立監査なし。

## 全量子窓の通過成分と不変直線の排除

quantum_all_incident.tex。python3 computations/verify_quantum_resonant_cone.py は共鳴二重対の全二次障害。単位一対と積1二対の一般周期1から所属への移行のみ固定as4の全終端被覆を使用。三角積による量子同型は既知（Vitoria、quantum_indexed.tex）。追加外部入力、全稿組版、独立監査、先行性確定なし。

## 二平面分解の全通過成分と量子窓への還元

nonfinite_bell_components.tex。非量子の閉軌道に限る。既存の核束計算・局所環定理と全流入表を使用。追加外部入力・計算の全面再実行・全稿組版・独立監査なし。

## 非有限成分の検出と同次数特殊化

nonfinite_component_detector.tex。python3 computations/verify_plane_edge_resultant.py は有理数体で切断長0,2,7の検算。終結式とKoszul複体は古典的手法であり新規性を主張しない。全母数は本文で証明。追加as4入力、全成分の飽和実行、全稿組版、形式証明、独立監査なし。

## 全成分の周期1接点と四辺有限の二成分被覆

finite_two_mark_overlap.tex。python3 computations/verify_two_mark_neighbor_triangle.py は有理階数24、python3 computations/verify_two_mark_overlap.py は記号的な22主元。対角型は本文で別証明。非有限側は NONFINITE-GENERIC-PERIOD-ONE に依存。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 一辺型の排除

finite_two_mark_single_edge.tex。数学版2298で非零係数枝の分解に残る行二つを補い、旧17次元上界を18に訂正。階数24により排除結論を回復。python3 computations/verify_two_mark_single_edge.py で有理階数24,28,26を確認。共通の四式生成を使う既存二例も再検算。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 三割線の二型と九相手の奇偶

finite_two_mark_triangle.tex。三次補間と三割線上の微分。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 全許容組の重根と九相手

finite_two_mark_four_lines.tex。相異なる二根を全域で排除。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 反対二位置の三割線

finite_two_mark_adjacent_lines.tex。python3 computations/verify_two_mark_one_line.py の第二入力も有理数体上で階数24。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 単根と二本の三割線

finite_two_mark_one_line.tex。python3 computations/verify_two_mark_one_line.py は有理数体上で三段目の階数24を検算。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 全許容二印の四辺

finite_two_mark_all_four.tex。印三辺を第二の三割線の有無によらず排除。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 印三辺で保存される核

finite_two_mark_line_kernel.tex。共通固有直線を ker f に指定し、m による移送先も決定。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 印三辺の共通固有直線

finite_two_mark_line_invariant.tex。共通固有直線を持たない場合を射影核の二つの持ち上げで除外。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 三割線の一端への射影

finite_two_mark_line_projection.tex。二辺可逆の排除。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 全許容組の三割線

finite_two_mark_forced_line.tex。python3 computations/verify_two_mark_four_edges.py は有理入力の標数101での階数24を確認。前節の二倍率の積を共通跡の逆数と明記し、跡零で両積が非零の階数1分解は不可能と補正。次元上界は不変。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 階数1の二辺・三辺と三割線

finite_two_mark_two_edges.tex。python3 computations/verify_two_mark_three_edges.py で有理入力を標数101に還元し階数26を確認。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 三割線のない二印の一組解

finite_two_mark_single_block.tex。finite_two_mark_axis.tex で巡回時の転置位置を修正。両対称条件の下では四組が対称なので同節の結論に影響なし。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 許容二印の重みの消滅

finite_two_mark_zero_weight.tex。python3 computations/verify_two_mark_scalar_trace.py は SymPy 1.14.0、標数零の十二変数の有理関数体で八成分全てを照合。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## スカラー積の二形式

finite_two_mark_scalar_pencil.tex。八次式の両端を計算し同時対称性を導出。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 非零重みの四積

finite_two_mark_scalar_weight.tex。二つの対称性による因数分解で非スカラーを排除。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 全許容二印での等跡

finite_two_mark_projection.tex。射影の階数と核を別々に評価。非許容組には外挿しない。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 全許容二印の核次元下界

finite_two_mark_nine.tex。単根1の残りを絡み合いと反対交換で排除。錐の下界を核と区別。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 零縮約と重根1

finite_two_mark_unit_trace.tex。共役式と積の分解で重根を排除。python3 computations/verify_two_mark_unit_trace.py で標数101の階数24,7を照合。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 二変数三次形式と二辺の重み

finite_two_mark_cubic.tex。零縮約での全可逆を排除。非許容組には外挿しない。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 二縮約の階数和

finite_two_mark_six_pair.tex。六次元対の跡零部分と共通一次因子で二直線を排除。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 二直線での四・五次元の排除

finite_two_mark_large_polar.tex。固定平面の伝播と二つの低次元型の排除。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 両縮約が直線のときの七次元の排除

finite_two_mark_two_lines.tex。第一座標での三段目と二頂点のスカラーの場合を点検。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 両縮約の階数上界

finite_two_mark_injective_zero.tex。極化平面と交換子消滅から単射を排除。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 単射と階数一の縮約の排除

finite_two_mark_mixed_trace.tex。七・八次元の射影の極化を比較。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 特異鉛筆と一根の排除

finite_two_mark_single_root.tex。両縮約が単射の場合の排除。SymPy により有理数上の係数を照合。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 二次形式の鉛筆の二根の排除

finite_two_mark_trace_pencil.tex。両縮約二次元、核次元が下限の場合に適用。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 核の下限での底二十次元

finite_two_mark_pair_plane.tex。行と列の不変平面を使い、十九次元の場合を反対交換に帰着。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 交代直交三行と四次元二空間の直積

finite_two_mark_orthogonal.tex。交代形式の直接計算と二元二次式の鉛筆。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 底十九次元での両縮約の消滅

finite_two_mark_polar_line.tex。極化の像が固定直線に入る部分空間を利用。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 交換子の根基と二つの底次元

finite_two_mark_radical.tex。跡零二次行列の交換子と既存の補完核の上界を使用。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 純テンソルの底と同時単射

finite_two_mark_pure.tex。verify_two_mark_pure.py の101上の階数24と6を使用。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 跡零射影の縮約次元別の上界

finite_two_mark_trace_free.tex。数学版2173の無条件の上界7を撤回。和が零のときの縮約の比例を一般の二項に使えない。二つの記録を同じIDで訂正。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 縮約に条件を付けた八次元等号の排除

finite_two_mark_trace_free.tex。三行の交代形式と既存の反対交換への延長を使用。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 四辺の復元と八次元以上の錐

finite_two_mark_cycle.tex。既存の四辺の表と三割線の禁止を用いた直接証明。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 二印の底の二十次元上界

finite_two_mark_unit_node.tex。verify_two_mark_unit_node.py は101上で二次式、二交点、七成分を検査。verify_two_mark_contact.py の従来の検査も再実行。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 同跡と重根

finite_two_mark_equal_double.tex。verify_two_mark_equal_double.py は有理数上で三つの二変数式、verify_two_mark_equal_types.py は101上で八入力と十二評価を検査。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 異跡三曲線

finite_two_mark_distinct_traces.tex。verify_two_mark_distinct_traces.py は101上で独立性、特異曲線の階数と片側スカラーの十六次式を検査。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 単根対とスカラー極限

finite_two_mark_scalar_limit.tex。verify_two_mark_diagonal_jets.py に ab 係数を追加。従来の五係数を含め整数多項式と有理関数で照合。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 同跡曲面の排除

finite_two_mark_equal_surface.tex。verify_two_mark_equal_surface.py と verify_two_mark_equal_commuting.py は101上で二列、単冪交点、両順の可換条件を検査。verify_two_mark_moving_flag.py の既定値は従来通り。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## スペクトル曲面と片側の例外

finite_two_mark_single_special.tex。極の比較の左下非零仮定を除去、結論は保持。verify_two_mark_product_lines.py の八番目はスカラー重根の検査。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 逆順の跡と旗直線

finite_two_mark_trace_rulings.tex。対角点での小行列式の係数を訂正し倍率定数項を追加検算。一般の倍率に対する結論は不変。倍率に依存しない判定には偶奇二部分を使う。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 対角点の二階係数と四積像

finite_two_mark_diagonal_jets.tex。verify_two_mark_diagonal_jets.py で整数係数恒等式、verify_two_mark_exceptional_pencils.py で101上の検査。重根でも因子の可除性を保つ。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 可動絡み合いの曲線と同時倍率不変性

finite_two_mark_radial_curve.tex。verify_two_mark_radial_curve.py による101上の検査。二変数の係数と吹き上げで標数零に移し、有限体上だけの可除性を区別する。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 同時倍率の両端と十三係数

finite_two_mark_radial_span.tex。verify_two_mark_radial_span.py で101上の十三行の小行列式と両端の階数を検査。一般の出発値への移行には本文の位数下界を使用。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 四積の同時倍率と旗の直線

finite_two_mark_radial_rulings.tex。verify_two_mark_radial_rulings.py で101上の分裂入力を使い、全倍率の必要条件を検査。標数零への移行は本文。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 全二印のスペクトルと外積

finite_two_mark_exterior_basis.tex。完全交叉の横断性と三次補間を使用。新規計算、追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 二跡の固定と独立スペクトルの排除

finite_two_mark_trace_bound.tex。枠変更、二つの順序、対角特殊化と二極の比較による証明。新規計算、追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 固有値の順序とスペクトル像

finite_two_mark_eigen_orders.tex。verify_two_mark_eigen_orders.py と移動直線・境界の五列・絡み合い曲線の依存検査を実行。101上の二つの座標の矛盾を本文で一般値に移す。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 絡み合い曲線の排除

finite_two_mark_intertwiner_curve.tex。verify_two_mark_intertwiner_curve.py と依存する五列・移動直線の検査を実行。二入力の検査は同じ四積の上。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 自由な一対と旗の接触

finite_two_mark_boundary_columns.tex。verify_two_mark_boundary_columns.py で101上の五列の復元、七次・八次の小行列式と判別式を検査。無限遠での上界は本文。追加as4入力、全稿組版、形式証明、独立監査、新規性確定なし。

## 絡み合いの極と四積への非支配性

finite_two_mark_pencil_contact.tex。verify_two_mark_pencil_contact.py と引数を一般化した verify_two_mark_contact.py を検査。極での可除性は本文、残余二根は101上。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四積を支配する場合の接触曲線

finite_two_mark_contact.tex。verify_two_mark_contact.py は101上で37・277・15次元の係数空間と境界での核次元6を検査。一般値への適用は本文。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 対角特殊化と核次元七の下界

finite_two_mark_spectral.tex。verify_two_mark_spectral.py で整数係数多項式環の二恒等式と101上の二例外を検査。全スペクトルへの適用と次元評価は本文。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 交換子を動かす旗とスペクトル曲面

finite_two_mark_moving_flag.tex。verify_two_mark_moving_flag.py は101上で五次小行列式392個の共通零点を排除。一般値への移行は本文。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の順序反転と逆順の跡

finite_two_mark_reversal.tex。線型代数と旗の因子による証明。スペクトル一般性を仮定する範囲を明示。追加as4入力・個別計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 四積の同時倍率

finite_two_mark_radial.tex。verify_two_mark_radial.py は101とその二次拡大で倍率微分と四隅を検算。一般の四積からの倍率軌道であり任意の軌道ではない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 旗の接触と四積の像

finite_two_mark_flags.tex。verify_two_mark_flags.py は101上で比の復元・十三点・二つの射影直線を検算。次元10への一般性の移用はしない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 交換子の直線と極の比

finite_two_mark_product_lines.tex。verify_two_mark_product_lines.py は七型を101上で十七点補間し、指定因子除去後の五重根を排除。持ち上げと一般性は本文。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 交換子の固定繊維と四積

finite_two_mark_fixed_products.tex。verify_two_mark_fixed_products.py は101上で五つの行列式と両因子特異の二元形式を検算、入力は有理数に持ち上がる。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 可換な反対二行列

finite_two_mark_proportional.tex 後半。verify_two_mark_commuting.py は101上の三つの二元形式と重根での階数を検算。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 比例する行列対

finite_two_mark_proportional.tex。verify_two_mark_proportional.py は有限体101上で残る二次形式の四乗を全次数で検算し、判別式の非消滅に使う。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の反対交換の延長

finite_two_mark_axis.tex の直接証明。verify_two_mark_axis.py は対称・交代行列の恒等式を整数係数多項式で検算。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の行列分解

finite_two_mark_factorization.tex の手証明。非退化三方向での二行表示を直接構成。位数二の結論を高位数に適用しない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の底の特異点

finite_two_mark_singular_base.tex の微分と二標準形。verify_two_mark_singular_base.py は十変数の有理関数体で検算。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の定数項と六次元核

finite_two_mark_quadrics.tex 後半の手証明。次元は像閉包で測り、接空間の上界だけで成分の存在を推論しない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の射影二次式

finite_two_mark_quadrics.tex の手証明。射影錐に必要な条件を扱いAS十分性は主張しない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の三割線の判定

finite_two_mark_trisecant.tex。python3 computations/verify_two_mark_trisecant.py で上界に使う小行列式を検査。三割線全体の排除ではない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 全許容二印の核次元六以上

finite_two_mark_low_rank.tex 末尾の手証明。特殊点の階数制限ではない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 全底での低階数の余次元

finite_two_mark_low_rank.tex。共通因子は python3 computations/verify_two_mark_discriminant.py && python3 computations/verify_two_mark_content.py で再現。階数27以下の全排除は未達。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四行列上での低階数の次元

finite_two_mark_discriminant.tex。四行列を一般とする。python3 computations/verify_two_mark_four_matrices.py で両組の28×28通りを検査。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 五行列上での低階数の次元

finite_two_mark_discriminant.tex。全候補の非消滅検査は python3 computations/verify_two_mark_curves.py。一般の五行列に限定。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の四次式の判別式

finite_two_mark_discriminant.tex。F1009 上の直線検査を python3 computations/verify_two_mark_discriminant.py で再現。五行列の一般性と絡み合い条件付き。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の階数28の排除

finite_two_mark_constant.tex の倍率と定数項の独立性からの手証明。一般有限非対称の未知成分の幾何学的一般点に限る。低階数は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の定数項消滅の次元

finite_two_mark_constant.tex。二つの切断の同時分解と四辺による復元を手証明。階数28で一式が残る場合と階数27以下は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の行列式の全因子

finite_two_mark_dominance.tex。極での値と固有直線条件を使い例外因子を排除。先の41、53の証明書を再利用。全二印での低階数または四段目の退化は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二印の支配的な成分と四次方程式

finite_two_mark_dominance.tex。verify_two_mark_dominance.py は41での二元十六次の全係数、53でのWalsh二印の三段目と四段目を検証。射影根上の全解を既知成分へ戻す。全例外の排除や特殊点のAS性は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 三次補間の対合と二印の方程式

finite_two_simple_marks.tex。任意の起点から二印を選択できることと二段目の底の正規性を証明。verify_two_simple_marks.py は有理数点で両行列積と三段目の一般階数を検証。解全体のAS性や既知成分への所属は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 有限非対称成分の一般被約性

finite_generic_reduced.tex。verify_long_site_uniform.py、verify_long_site_sides.py、verify_long_site_corner.py が有理係数で t(t²−1) を可逆とした全域の線型消去と極化、重み、小行列式イデアルの包含と次元を検証。特殊点での被約性は仮定しない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 比−1と長さ四以上の排除

finite_long_site.tex。verify_long_site_minus.py が有理数上で二枝、低階数、四つの二次錐、四段目を、F101 で切断上の小行列式の線型包を検証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 対合比の有限性と比一の排除

finite_long_site.tex。verify_long_site_ratio.py が F101 上の二種の切断と有理数上の重みを、verify_long_site_polar.py が有理関数体と有理数体上の共通方向と六つの錐を検証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 片方だけの直交の排除

finite_long_site.tex。verify_long_site_slice.py と long_site_minors.cpp が F101 で次数別の線型包の下界を証明し、verify_long_site_single.py が有理数上で低階数と四つの二次錐、四段目の障害を検証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 反対の対合値の同時消滅の排除

finite_long_site.tex。verify_long_site_orthogonal.py と verify_long_site_orthogonal_ranks.py が有理数上で平面制限と重みごとの行列・小行列式・次元を検証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 三方向の五標準形による排除

finite_long_site.tex。verify_long_site_three_open.py で全階数の次元を検証。verify_long_site_projections.py は自由変数を除く前の写像も返せるようにして既存の検査を再実行。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 三配置の射影による二段目の成分決定

finite_long_site.tex。verify_long_site_projections.py で有理数上の次元・次数と各成分の有理点を検証。ここで数えるのは補完条件の底の成分であり、AS成分数は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 直交二配置と二段目の完全交叉

finite_long_site.tex。verify_long_site_obstructions.py は有理数上の次元・次数と一般点での式の線型包を検証。第三段の上界は必要条件。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 曲線状の長さ三以上の印

finite_long_site.tex。法座標数による消去、三段目の階数と底の余次元の和に対する上界。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一般の長さ二の排除

finite_curvilinear_contractions.tex の末尾。verify_double_site_last_edges.py は有理数上で核とイデアル商を検算する。幾何学的一般点での排除に限る。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四辺可逆の排除

finite_curvilinear_contractions.tex の四辺の排除。二つの対称行列の差から二変数三次形式の縮約へ帰着し奇行列の階数を決定。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 可逆辺の配置と自己共役条件

finite_curvilinear_contractions.tex の可逆辺。verify_double_site_adjacent.py は有理数上で二つの核の検査、二つの行列式、二組の可換対の制限を検証。各配置は必要条件。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 余次元四の被覆と階数二十三

finite_curvilinear_contractions.tex の八変数切断。verify_double_site_triple.py は極化微分、verify_double_site_sextics.py は八次部分の階数1591と650条件を標数101で確認。共通処理を拡張した verify_double_site_singular_section.py の七変数検査も再実行。余次元五以上は未決定。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 定数項と階数二十四

finite_curvilinear_contractions.tex の定数項の二つの退化成分。verify_double_site_constant_section.py は標数101で射影次元0、長さ108を確認。非零定数項を使って等号時の第三群の比例性を得る。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 八次因子の特異集合の最大次元成分

finite_curvilinear_contractions.tex の十六行表示。verify_double_site_singular_section.py は有理数上の二つの階数8、標数101での乗法と商次元800,558,360,206,126,100,96を検証。次数48の二族以外の低次元成分までは未決定。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 三行列の方向と倍率

finite_curvilinear_contractions.tex の三方向。verify_double_site_scaling.py は有理関数体上で二つの階数4と四ブロックの次数、標数1009で291列の独立性を検証。交換子の底を倍率で保存する仮定はない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 交代行列の二検査

finite_curvilinear_contractions.tex の交代行列。verify_double_site_alternating.py は有理数上の階数差221−158と203−168、斉次性と例外点を検証。八行主元の消滅域は別問題。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 特殊三行列の三検査

finite_curvilinear_contractions.tex の三検査。verify_double_site_projection.py は四点の所属と標数1009での階数204,126,92を検査。各超曲面の特殊点は残る。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点の三行列への支配性の排除

finite_curvilinear_contractions.tex の射影束とブローアップ。verify_double_site_projection.py は有理点での消滅と標数1009による二つの階数下界を検証。特殊三行列の被覆は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 可逆な一辺からの十六行への還元

finite_curvilinear_contractions.tex の三二次式と斉次行列。verify_double_site_invertible.py は有理係数多項式環で主元と行列式を検証。残余階数の分類は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四つの階数一の排除

finite_curvilinear_contractions.tex の列方程式。verify_double_site_four_lines.py は有理関数体で両基底の行列と両対可換時の巡回の添字を検証。一般点で少なくとも一つ可逆。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四つの階数一の巡回条件

finite_curvilinear_contractions.tex の巡回条件。verify_double_site_cycle.py は有理数上で局所式と二種類の閉合式を検証。両交換子が非零の冪零型も排除。可換対は残る。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点の可逆対称積の排除

finite_curvilinear_contractions.tex の可逆対称積。verify_double_site_symmetric.py は有理数体上の標準基底と歪対称項による階数上昇を検証。一般点に対する排除である。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点の階数二十四の二つの底

finite_curvilinear_contractions.tex の両型。verify_double_site_extremes.py は五つの有理点、八変数のHessianと定数項の行列式を検証。階数23以下と他の底は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一般の二重点での共通核の排除

finite_curvilinear_contractions.tex の二つの標準形。verify_double_site_blocks.py は有理数係数で標準形の全域にわたり行列の部分の恒等式を検証。片方零を別に扱う。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 反対二縮約と接直線の第三点

finite_curvilinear_contractions.tex で同じ長さ二の支持を第二の反対積から復元し非零冪零交換子を排除。共通核がある全点での直接証明。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 可換対の四族と共通核の階数上界

finite_curvilinear_contractions.tex の共通核。verify_double_site_commuting.py は四つの既約族で有理数上の階数を検証。各族の特殊点の階数一定性は仮定しない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 共通核と非零冪零交換子

finite_curvilinear_contractions.tex の奇数部分の制限。行列の両階数と従属条件を含めた直接証明。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点での隣接二式の共通核

finite_curvilinear_contractions.tex の二組の長さ二と定数項変動。反対積の支持下界と三次評価による直接証明。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点の既約八次式と行列分解

finite_curvilinear_contractions.tex の変形族。verify_double_site_divisor.py は有理数上の四変数二次式と標数1009での開条件を検証。標数13の平面検査による次数下界と組み合わせる。例の全次数AS性は使わない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点の階数二十六の排除

finite_curvilinear_contractions.tex の余次元二のサイクルと定数項。verify_double_site_plane.py の標数13と101の標準基底と射影性により標数零の次元上界を得る。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点の階数二十七の排除

finite_curvilinear_contractions.tex の因子と定数項の余次元。verify_double_site_slices.py は有理数上の重複度と標数101での二つの全線型包からの標数零の証明。共通行列の再検証を含む。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重点の交換子と奇数部分の階数

finite_curvilinear_contractions.tex で二重点の一般階数上界27。verify_double_site_odd_matrix.py は有理数上でせん断の行列式、階数、跡二次曲面内の直線検査を再現。全域での四乗構造・一般被約性は未証明。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 曲線状の重複点での四縮約

finite_curvilinear_contractions.tex で四式の完全交叉と補完の一意性を証明。47成分の独立性、一般被約性、階数だけからのAS性は主張しない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 有限非対称成分の一般点の曲線状性

finite_projected_plane_cycle.tex で三重根型を排除。verify_plane_cycle_triple.py は全22支持の連結成分上界と有理数上の一つの階数証明。一般被約性と特殊点での曲線状性は結論しない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一般の平面型の三重根条件

finite_projected_plane_cycle.tex の従属二対を含む判定。verify_plane_cycle_dependent.py は有理数上の51域、共通の行列を使う独立二対も再検査。三重根の排除と特殊点での同じ結論は未証明。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四平面射影の二切断と反対二対の従属

finite_projected_plane_cycle.tex の二切断比較は交叉次元を問わない。verify_plane_cycle_filtration.py で有理数上の小行列式イデアル所属を検査。両対従属での排除は未証明。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四平面射影の有限交叉の一般点からの排除

finite_projected_plane_cycle.tex で単根型と二重根型を扱う。正次元交叉の排除、三重根型への拡張は未証明。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 二変数三次式と重根方向の障害

finite_opposite_plane_rigidity.tex で接次元2・局所Hilbert最大値2の三型と最小長判定を証明。各型の実現性は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 局所Hilbert最大値三以上の一般点からの排除

finite_opposite_plane_rigidity.tex で係数行列を決定し、主束の像次元下界と比較。特殊点での非存在は主張しない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 四接平面に沿う三座標の同定と乗法の対角化

finite_opposite_plane_rigidity.tex で高接触の全制限階数を扱う。全中央支持4を使う。高接触点の存在・全辺の補完は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 共通八点の射影枠と乗法

finite_opposite_plane_rigidity.tex で接平面による六切断を統一し、finite_plane_bezout.tex で鉛筆に適用。高接触点の排除は未証明。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 横断方向の可逆性と根基の鉛筆

finite_plane_bezout.tex 末尾。横断行列の可逆性と鉛筆の局所長を証明。鉛筆の排除は未証明。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 接次元二での二次項の必要条件

finite_plane_bezout.tex 後半。根基条件から二次項の存在を逆に主張しない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 平面交叉のBézout表示

finite_plane_bezout.tex で差の表示と対角を含む余因子の分解を証明。平面変換の二表示そのものの一致は未証明。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 核三次式の七次元の排除

finite_compound_polar.tex 末尾で長さ20の点環における乗法を使用。七次元を仮定して導く一次一般位置は他の場合に仮定しない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 核三次式の一階縮約

finite_compound_polar.tex 末尾で平面ごとの全射と包の下界を扱う。二重印の六次式の分解を使用。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 核三次式と平面の線束

finite_compound_polar.tex 末尾で縮約行列と相対socleを扱う。線束の同型と部分線型系の一致を区別。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 全階数三軌跡の等方性

finite_compound_polar.tex 末尾の対角計算は三変数を保ち局所埋込み次元を制限しない。平面の射の有限性は単射性や階数三軌跡自体の有限性を意味しない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 六式の勾配像と平坦交叉

finite_compound_polar.tex 末尾で両余因子軌跡有限の場合を扱う。平面の相互交叉は別の台での主張。乗法の核と変換微分の余核の次元は同一視しない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 外積対合の二十関係と直線上の基点排除

finite_compound_polar.tex 後半で跡零自己共役作用素と二元三次式を用いた証明を記載。Jordan型の階数は本文の鎖の公式で検算できる。階数14自体の存在は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二列の外積と低階数係数の排除

finite_compound_polar.tex で印の非被約構造を含めて処理。外積二乗行列の係数の階数と制限階数rを区別する。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 判別式と一般の源成分数

finite_vertex_reflection.tex 後半にGale交換を含む計数を記載。Walshの忘却次数は既存のveronese_pencil_quotient.tex と一致。未知像の個数は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 位置を固定する反射と一般の順序の分離

finite_vertex_reflection.tex で一般の置換像を決定。verify_vertex_reflection.py は22型で線型解の次元を二標数で比較し、標数1009で余次元下界を検証。特殊点の合流は別問題。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 転置不変な辺と五曲面の証明書

finite_transpose_edge_surfaces.tex で辺を保つ反射を排除。verify_transpose_edge_surfaces.py は標数65537の全曲面上の階数証明書を与える。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 有限非対称成分の一般最小周期四

finite_positive_curve_mark.tex で接次元1の固定点を排除し、一般周期4を証明。verify_positive_curve_mark.py は47斉次イデアルの標数32003での次元による標数零の上界。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二つの行列束と平面型固定点の排除

finite_positive_planar_mark.tex で接次元2の固定点を持つ族をアフィン75次元以下に抑えた。接次元1は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 自由な一般二移動の排除

finite_free_large_codimension.tex で余次元5以上のジェットと二段の変形を扱い、固定長零を排除。正の固定長の成分の存在は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 余次元三の排除と六つの階数証人

finite_free_many_doubles.tex で二重点一つの候補を排除。verify_free_single_double.py の標数23の開条件の証人を、指定部分と追加点の滑らかな持上げにより標数零で使用。余次元5以上は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 余次元三の二重点の一意性

finite_free_many_doubles.tex で全母線に会う部分空間の下界と射影中心の除去を証明。二重点一つの配置は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 余次元三の二成分と長さ三の局所点

finite_free_three_sections.tex で二つの入射と残余曲面の包を決定し、その場合の局所長を2以下に制限。二重点を持つ配置の排除は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 一変数型商の長さ三と八列の関係

finite_free_triple_length.tex で重複を含む共線長さ3を排除。射影余次元4も排除した。余次元3と5以上の非被約商は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 非被約商の平面局所点の排除

finite_free_planar_exclusion.tex で接次元2を排除。長さ10の一変数型非被約商の存在は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 自由な二移動における被約商の排除

finite_free_reduced_tangent.tex で十平面の階数評価、共線三点の排除、特異部分の一次条件を合わせて被約商を排除。非被約商と非零固定長、他の一般周期は別問題。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 自由な二移動の純曲線性

finite_free_surface_span.tex で一般超平面と相手の有限逆像による生成空間の次元評価から全曲面型を排除。非整な純曲線の排除は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 整切断の排除と数学版2057の訂正

六変数の四次式は126次元であり、小行列式の階数105から全生成は従わない。finite_free_monodromy.tex と再現計算を訂正し、同じ証人で七次の792次元全生成を確認。依存する結論に変更なし。finite_free_integral_contact.tex で両接触階数と直線上の閉条件を検証し整特異切断も排除。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 整特異切断の四点繊維

finite_free_integral_norm.tex で整切断に対する捩り切断の一様上界と余次元条件を証明。非整切断の除外は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 六次商の局所三元生成

finite_free_pencil_extensions.tex で逆順の上界の局所仮定を解除し、三元を要する点での分裂条件を追加。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 整特異切断の鉛筆と拡大

finite_free_pencil_extensions.tex で四次商の持上げ拡大の次元を計算。逆順は各点で二元生成できる場合の上界。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 整な特異切断の鉛筆

finite_free_integral_pencils.tex で捩れなし層へ次数制約を延長。評価像の局所自由性と順序付き被覆の整性は仮定しない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 滑らかな曲線切断の全排除

finite_free_plane_quintic.tex と finite_free_bielliptic.tex で平面五次、楕円二重被覆を排除。自由な一般二移動に必要な切断の同時退化であり、特異切断を含む不存在は未証。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 標準二次式と反対称モノドロミー

finite_free_monodromy.tex で一般五空間への支配を排除。一般鉛筆と二節点の消滅サイクル、有限体の階数証人を使用。平面五次・楕円二重被覆の実現は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 種数六の捩り切断と支配性

finite_free_genus_six_dominance.tex で次数3以下を排除し、二種類を除く滑らかな曲線切断の場合に固有空間の支配性を証明。追加as4入力・新規計算への依存・全稿組版・独立監査・形式証明・新規性確定なし。

## 五次元側の滑らかな曲線切断

finite_free_genus_six.tex で種数六の特殊線型系を必要条件として抽出。曲線の滑らかさは仮定であり例外の実現は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 自由な一般二移動での指標零

finite_free_balanced.tex で四次元側を持つ仮定から交代関係を抽出し、4+6型を全て排除。5+5型の存在は未決。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 四次元固有空間の過剰切断

finite_free_excess_curve.tex で階数二切断の曲面を排除し、純曲線と長さ10の商との交叉長を評価。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 自由対の商の二表示

finite_free_rank_two_sections.tex で自由な正二移動を二つの対称行列の階数二切断で表示。4+6で四次元側が有限な場合を排除。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 正則束の等号排除と固定長零

finite_veronese_strict_pencils.tex で非巡回根を持つ束の上界を39に強化。一般最小周期2で固定長零なら正の共通二次式の全特異性が必要。存在は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 正則な二次式束と対合の入射

finite_veronese_regular_pencils.tex で全余階数と正則束の次元上界を証明。固定長零の正二移動の制限に使用。等号の排除と全特異系は未決。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 固定局所環の指標と二つのGale配置

finite_positive_trace.tex で局所方程式の表現、固定長、二つの平方空間の指標と二重三次式の跡を比較。有限非対称成分の一般周期2の必要条件。各型の存在・不存在は未定。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 正二移動と単純固定点の排除

finite_positive_fixed_mark.tex で有限非対称成分の一般点の単純固定点を排除。python3 computations/verify_positive_fixed_mark.py は SymPy 1.14.0、非零固有値の変数を持つ有理関数体で全29型の消去主元と経路を検査。重複点での固定部分は排除していない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一般負二移動の排除

finite_negative_exclusion.tex で有限非対称成分の一般点に限って負符号を排除。四点の既存計数は単純点混在に拡張。特殊点の負符号、一般正符号は排除していない。追加as4入力・新規計算・全稿組版・独立監査・形式証明・新規性確定なし。

## 負二移動の固定接線と三軌道上界

finite_negative_tangent_pairs.tex で二印の接線を含む次元と三印の同時独立配置を処理。python3 computations/verify_negative_frame_bound.py は SymPy 1.14.0 で有理数上の接線入り50配置も検査。負二移動成分の存在・不存在は未証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 負二移動の枠と残余支持

finite_negative_frame_dimension.tex で全Pfaffian開、片側平面の退化、固定点と自由点を扱う。python3 computations/verify_negative_frame_bound.py は SymPy 1.14.0 で有理数上の二式と二例、三対の全六線型系を検査。一般点に負二移動がある成分の存在・不存在は未証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一般安定群と二移動の接次元

finite_generic_edge_stabilizer.tex で任意の有限非対称成分の一般射影安定群を決定。python3 computations/verify_balanced_edge_pencil.py は python-flint 0.9.0、最適化なしで素体1009上の全直線を証明。非被約辺で勾配消滅の逆は不使用。一般周期2の不存在は未証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 反転鉛筆での局所環

reflection_local_equations.tex で二捩れの単純性と固定軸交叉を全AS点で証明。全局所環の計算は反対階数8、両負接次元零に限定。一軸だけの有限点も全接空間で検証。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一軸の束条件と全次数判定

single_axis_instanton_dichotomy.tex で一軸の全AS窓を分類。台帳の FINITE-WALSH-TWO-TORSION と REFLECTION-ALL-PENCIL-CLASSIFICATION の依存先を本文通り ELLIPTIC-REVERSIBLE-PENCIL に訂正。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二移動と全AS交叉

reflection_period_separation.tex で二移動の負接方向を計算し、四辺の次元によらずWalsh・反転の全AS交叉を分類。AS点を含まない枝と交叉の冪零構造は主張外。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 楕円八次被覆型の全AS点と有限交叉の一意性

finite_reflection_curve_sheaf.tex で全両対称AS窓を扱い、従来の判定手順を全曲線型共通の鉛筆表示に統合。全ASの評価定理により軸の閉性を証明し楕円八次被覆型の全AS点に適用。交叉の一意性は四辺有限AS点を含む成分での結論。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 反転上のWalsh線型判定と二捩れ交叉

finite_walsh_reflection_test.tex で四辺有限な両対称AS点の所属を一辺から決定。整曲線の非有限鉛筆には二捩れの十分性を延長。境界での他の成分は別途検討。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 有限対称点の通過成分と反転交叉

finite_symmetric_component_separation.tex で特異商の単純性を用い対称軸を局所一式で切る。全通過成分の限定と交叉次元は固定as4に依存せず、追加成分の有限周期一接点の限定にのみ固定被覆を使用。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二階偏導による行列式の検出と順序付き被覆

finite_gale_double_cover.tex で階数713の鉛筆の有限部分に制限し、長さ2の因子とその根で像成分ごとの被約な和を記述。階数降下点、全階数スキームの冪零構造は対象外。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## Gale対の同時復元・忘却と接点の二次障害

finite_gale_pencil_pair.tex で両側の階数条件の共通零スキームに移し、一般配置での成分対応を証明。固定as4の全graded像被覆は追加成分の周期1接点を二成分に絞る段で使う。一般配置の対称表示排除は接次元3を先に除く。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四点型の排除と全有限非対称成分の一般復元

finite_edge_partial_transpose.tex で階数4の形式を斜交四空間に移し、四点の両射影が張る空間と共線三組を分けて全域のパラメータ数を評価。finite_veronese_singular_frames.tex の末尾で一般配置の三重四次条件と二像の形式復元を確定。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 四点型での階数六の排除と四関係の曲面

finite_edge_partial_transpose.tex で台の両射影の線型包を分ける。両平面の表は三つの定数行列の線型式を明記。四関係を任意の二式で補う際に用いるのは局所完全交叉のヤコビ行列式のみ。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 曲線状の台と三巡回型の排除

finite_edge_partial_transpose.tex の根基の束と長さ3の必要条件から一般の台を制限。例の六行列は次元上界のためだけに使う。finite_veronese_singular_frames.tex で一般の直線条件違反に適用。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一辺の部分転置と一般支持数

finite_edge_partial_transpose.tex で一辺の抽象変形の余核双対を関係六空間の外二乗に移した。DDLpencils Theorem 1 の固定参照を使用。python3 computations/verify_edge_partial_transpose.py で特異束十二型を有理数上検査。係数行列と六空間上の交代形式の階数は区別。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 特異な印の配置と五点支持

finite_veronese_singular_frames.tex で長さ4の一次微分を排除し、空間の四座標点と平面の射影枠を別々に処理。台の下界は直線条件の十分条件であり、少数の台の非存在や全成分被覆はこの計算の範囲外。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一つの短い局所因子と三重四次の復元

finite_veronese_higher_jets.tex で単純点の高次項を排除し、局所長2,3では中心の局所成分を丸ごと除き残余長を再評価。共通一次因子は接方向でのみ除算する。全中支持4と両余因子有限が必要。五点以下での非存在や全成分被覆はこの計算の範囲外。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 全単純点での一次微分と被約特殊点

finite_veronese_scalar_pencils.tex の八標準形を有理数上の線型計算と各場合の長さの証明で排除。python3 computations/verify_veronese_scalar_pencils.py で全45係数から解空間と使用する形を検査する。全中支持4および両余因子有限を要する。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 単純点からの非被約射影

finite_veronese_projected_length.tex で残余と射影の順序を区別し、一次部の共通因子を双対数と接方向の二次微分で排除。微分非零の単純点が存在しない場合は別途必要。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 被約一般点の直線条件

finite_veronese_line_condition.tex で双四次式の微分と三割線を比較し、例外配置の次元を27以下に抑えた。順序平均は各指定点で3倍の未完成確率1024/3003と一対完成確率512/3003の和。非被約への拡張、全被約特殊点での成立は主張しない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二像の三重四次からの復元

finite_veronese_ambient_pencil.tex で三重四次の追加解を十二本の三次式の偏導条件と同定。直線条件は片側で鉛筆、両側で形式復元に十分。python3 computations/verify_common_cubic_walsh.py の方向 (1,2,3,4) の微分を四位置で点検。全成分での条件の成立は未証明。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 有限Veronese交叉の三次判定と共通配置

finite_veronese_common_cubics.tex で有限交叉の長さとArtin平坦性を周囲の三次式から決定。局所完全交叉での26は上界。python3 computations/verify_common_cubic_walsh.py で素体53の両対の階数を検算。Walshの114次元は周囲の射影枠を許した配置像。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重化と十九次の排除

finite_nineteen_hilbert_burch.tex で二重化の上の関係行列を調べ、一般点で全四位置の階数2以下の有限性を得た。Hilbert–Burch定理は高さ2の完全イデアルに適用。零化イデアルの双対で支持長7以下を使い、四変数と錐を分離。一般点の結論を全特殊点には移さない。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 種数評価の訂正と十九次への帰着

finite_curve_wedge_bound.tex と finite_section_multipliers.tex で次数零の1を数え直した。従来の弱い上界自体は正しいが、その等号からACM性を導く推論に不足があった。仮定 c≧2 自体が不可能で、従来の排除結果は全て保たれる。鉛筆の議論を条件付きの補足に移し、正しい等号で十九次の純性・ACM性と八次の飽和を示した。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 長さ七の全入射と十七次の排除

finite_section_multipliers.tex で一次因子の最後の法方向と共線三台を処理。八次差27の等号で有理正規曲線上の平方の次数に矛盾。python3 computations/verify_wedge_short_incidence.py で六分割の全入射から候補八つを再現。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 長さ七の高次接触と二点の係数

finite_section_multipliers.tex で局所長4以上および二つの長さ3を排除。python3 computations/verify_wedge_high_jets.py で二点の局所係数、一台点の三種類の整数小行列式を SymPy 1.14.0 で再現。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 一次因子の平面上界と七点の局所係数

finite_section_multipliers.tex の平面長7の排除と被約商の長さ6を点検。python3 computations/verify_wedge_plane_jets.py で全分割の偶奇条件、局所長(4,3)の係数、単一長7での重み3〜7の階数を SymPy 1.14.0 で再現。追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 共線な一次因子の上界と余因子曲線の十六次の排除

finite_section_multipliers.tex で四次式の鉛筆を対角の分離三次式により因数分解し、隣接二平面と平面四次式への制限で長さ10を排除。追加計算・追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 三次補間と曲線状の商

finite_section_multipliers.tex で反対位置の三次補間と四次式への写像から最大種数・曲線状の商・十六次の固定因子を導出。追加計算・追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 平面の対称作用素と八次差二十七

finite_section_multipliers.tex で一般平面のみでの四次完全交叉と三重直線上の長さ15を排除。支持上の乗法と長さ4のイデアルを用い八次差27以上を証明。追加計算・追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 二重平面と整二次曲面による十五次の排除

finite_section_plane_bound.tex 末尾で平面に垂直な一次部と二次曲面上の二次小行列式の評価を比較し、十五次を全排除。重複した直線と非被約な印を含む。追加計算・追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 残余直線と十五次の平面条件

finite_section_plane_bound.tex で四次完全交叉を全て排除。階数1の平面二次曲線と印の交叉長5は十五次の必要条件。上記の二重平面と整二次曲面で排除。次数16以上は v≧14。追加計算・追加as4入力・全稿組版・独立監査・形式証明・新規性確定なし。

## 階数一の非完全交叉と八次差二十五

finite_section_plane_bound.tex で一般入力平面の整二次・三次切断、三重直線、二つの四次式を使い、余因子曲線で八次差25以上を証明。次数15では九余因子が必要。新規性確定・全稿組版・独立監査・形式証明・追加のas4入力・計算機証明なし。

## 一般切断の平面上界と十四次の排除

finite_section_plane_bound.tex で一般切断の二次評価を11以上とし、二切断の乗法と奇数次数の固定点で次数14の全候補を排除。切断は非被約も含み、部分曲線は純閉包で扱う。追加のas4入力・計算機証明・全稿組版・独立監査・形式証明・新規性確定はなし。

## 巡回商と十四次の外積層

finite_curve_wedge_bound.tex で階数1直線も含め非負因子の下界6と次数14の正因子排除を証明。FINITE-WEDGE-SIX-SUMMANDS の候補数を訂正。p=7,k0=1 も d8=22 と両立し、この数値計算単独では三候補。上記の一般切断の議論により全て排除。計算機証明・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 余因子曲線の外積層の短い部分加群

finite_curve_wedge_bound.tex は cofactor_curve_duality.tex の複体を印の被約性を使わずに適用。負の捩りの生成部分の次数は全域で5以下、分裂型の下界6には各一般階数2を仮定。計算機証明・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 余因子曲線の二切断と交代形式

finite_curve_wedge_bound.tex の乗法不等式と五次元表現による定数外積の単射性で次数12,13を排除。一般点での二次倍の上界には finite_split_quadric_divisor.tex の曲面排除を使用。計算機証明・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 余因子曲線の十一条件と外積の五条件

finite_curve_wedge_bound.tex は二列の公約因子上界と finite_octic_defect.tex の切断を再利用し、非被約の場合にも次数11を排除する。計算機証明・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 一般点での余因子の共通因子の排除

finite_split_quadric_divisor.tex で全平面の標準形と拡張上界36を得る。python3 computations/verify_cofactor_plane.py で有理数上の極化二行列を再現。一般点への適用に finite_veronese_incidence.tex を使用。as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 整二次曲面の余因子因子からの排除

finite_split_quadric_divisor.tex は非被約の印も含め、局所埋込次元2以下で積表示を排除し、二直線分岐を二列の一致長に帰着する。全中支持4での一般点への適用は finite_ternary_pair_dimension.tex、finite_fixed_ring_defect.tex を使用。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 六行対称表示による三次共通因子の制限

finite_cubic_cofactor_matrix.tex では有限非対称域で三次共通因子を一点支持の三乗に制限。全中支持4の排除に限って finite_split_separator_slices.tex の二重因子の構造証明を使用。一般点への適用は finite_ternary_pair_dimension.tex による。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 特異な線型写像の一致長と三次余因子

finite_eight_cofactor_exclusion.tex の一致長では平面切断、直線切断と反対同定の排除のみを使用。残余二次曲面の特異性は点環の極大イデアルの平方から証明。錐・二平面・重複平面を未解決として保持。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 全有限非対称域の余因子関係と曲面因子

finite_eight_cofactor_exclusion.tex の後半では余因子の原始部分の外二乗を用いる。finite_veronese_rank_nine.tex の三変数分解は基点から右下主小行列式の消滅までを使用。線織曲面を必要条件として残す。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 八余因子の排除と次数十九以下

finite_eight_cofactor_exclusion.tex で十条件の議論を非被約の印へ拡張。opposite_column_divisor.tex はリンケージだけ、eight_cofactor_excess.tex は行列式が整の場合だけに使用。二次曲線対と重複では局所環上で余因子列を原始化。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 二列の二次固定因子の排除と核四次曲線

finite_two_column_divisor.tex で同一直線の残る列配置を局所環・支持長・三次恒等式で排除。八余因子では直線の残余を二列に適用する。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 二次固定因子の二直線の一致

finite_two_column_divisor.tex で交差積を三次評価の二次数で分け、交わらない場合と二直線が相異なる場合を排除。同一直線の一次近傍と列の位置を制限。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 二列に共通する因子の次数と残余

finite_two_column_divisor.tex は三列の証明の混合積の部分と反対平方の支持長を用いる。階数2以下の軌跡に次元仮定を置かず、二次の共通因子での必要条件を導いた。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 上端の五次式と二次曲面の排除

finite_inverse_quadric.tex で核の三次評価から二次曲面を復元。quadric_conductor_quintic.tex の対称表示と二項構造、unrestricted_binary_formats.tex の入射による四次対合を非被約の場合まで点検。eight_cofactor_excess.tex の適用は整な行列式のみ。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 一般平面の自己準同型と七余因子の排除

finite_sectional_endomorphisms.tex で非被約な印の母線束への引戻し、隣接辺の復元、一般平面上の単純性と五次全射を証明。bezout_scroll_neighbors.tex の商線束以降と degree_twenty_hankel_pairs.tex の異なる構造の四縮約を仮定を点検して再使用。sectional_cofactor_length.tex からは全商環での跡の計算だけを用いる。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 外冪の一般切断と十次の排除

finite_octic_defect.tex で入力四次系の十条件、一般平面の固定核と二次曲線、外冪の非負直和因子を比較。finite_veronese_ten_divisors.tex の三列の下界と滑らかなPlücker二次曲線の束の部分だけを用い、制限階数10は仮定しない。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 動く超平面切断と余因子曲線の次数

finite_octic_defect.tex で切断上の乗法代数と偏微分の交換から平面性を制限。一般切断の非被約性を許し、直線の一般局所環のsocleを除く。長さ6での二次従属は吹上げからの逆射と余因子の零因子で排除。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 二つの切断と余因子の定数関係

finite_octic_defect.tex の一般切断と二平面束は非被約な曲線にも適用。finite_veronese_ten_divisors.tex の核二次式二本を得た後の直線の議論のみを仮定を明示して再利用し、制限階数10を置かない。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 八次の不足と余因子の純曲線

finite_octic_defect.tex は有限辺の四次生成、二関係の共通左核、外積の積、完全跡を使用。cofactor_curve_duality.tex の複体・双対化は階数2以下が一次元の仮定で再点検し、被約印による曲面排除は移していない。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 三重化と変換入射の形式比較

finite_double_sextic_image.tex は全有限の行列式非消滅、二重化の飽和分解、固定配置の接核と十次の消去を使用。python3 computations/verify_double_sextic_walsh.py（python-flint 0.9.0、最適化なし）で素体53の四位置の八次二階偏導と微分階数164・30を追加検算。標数零の証明は二重化の結果から従う。as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 一位置の二重化とWalsh像

finite_double_sextic_image.tex は四つの平方像、二重化の極小分解、Walsh一般配置の二方向を使用。python3 computations/verify_double_sextic_walsh.py（python-flint 0.9.0、最適化なし）で素体53の四位置の六次・八次評価、余因子と二次倍、六次微分を検算。単元小行列と幾何的上界で標数零の一般点へ移す。全標本への一般化・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 制限階数10の排除と全域での十次判定

finite_veronese_ten_divisors.tex で余因子七次元を導き、核の三次曲線からHankelに帰着。seven_cofactor_trisecant_grassmannian.tex のHankel逆行列と束、trisecant_middle_degeneracy.tex の相対三次余核の論証を使用し、八次曲面の整性を必要とする結論は用いない。計算機証明の追加・as4の追加利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 制限階数10の階数二曲面

finite_veronese_ten_divisors.tex で三列の余因子と混合積の支持長、外積対合の不変部分空間、射影直線上の二つの部分束を使用。既存の重複直線の長さ評価は15−r=5で適用。追加の計算機証明・as4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 制限階数9の排除と非被約八次切断

finite_veronese_rank_nine.tex で反交換子の二射影、共通因子の曲面での残余、一般直線上の核の閉埋込みを使用。固定点の全配置は手で証明し、探索計算を根拠に含めない。追加のas4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 外積対合による制限階数8の排除

finite_veronese_rank_nine.tex は六次元の自己共役作用素の反交換子、一般直線の変形、三変数の分解と完全交叉を使用。計算機での試行に依存せず、固定点への移行と全配置を本文で証明。総次数5の条件付き帰結の仮定は実現しない。追加のas4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 非被約な交叉の総次数上界

finite_veronese_uniform_flatness.tex は rank_one_curve_degree_bound.tex の被約な一般列の議論を長さ8の跡で非被約切断に拡張。両方の一次束とその積のコホモロジー、三次評価、一般平面の余剰、純曲線の一層の切断、二次錐の因子類を使用。正の最大次数の条件付き平坦性はこの対象では空。追加の計算機証明・as4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 全制限階数での交叉の平坦性

finite_veronese_uniform_flatness.tex で既存の九次・十次の定理と小拡大の障害を使用。平面上の四次完全交叉の跡、Macaulayの増大、Gotzmannの持続、Castelnuovo–Mumford正則性を使用。次数33は全域の証明上の上界で、全変換を列挙した数値計算ではない。追加の計算機証明・as4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 全制限階数での曲面排除と小行列式の積

finite_veronese_compounds.tex では all_finite_opposite_octics.tex の一般可逆性を既存の内部入力として使用。rank_one_surface_exclusion.tex の被約窓の結果と区別し、両反対非同定ASの全重複型で曲面を排除。補小行列の恒等式とMacaulayの増大定理を使用。辞書式の六単項式の二次倍と平面、直線の増大を本文で計算。追加の計算機証明・as4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 重複印での根基と一点全射

finite_veronese_multiple_radical.tex は一辺の任意の固定印の線型補完、七関係、単純印の三層の既約性と持上げを使用。python3 computations/verify_multiple_radical_completion.py は numpy 2.3.5 と python-flint 0.9.0、最適化なし。素体53で二つの重複印の評価核・二商・補完写像を計算。標数零の非消滅に使用しAS性は主張しない。追加のas4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 可逆根基の補完条件と因子

finite_veronese_simple_radical.tex で同節の既約性と標本を使用。楕円曲線の三等分点の平行移動と平面三次曲線の直接の座標変更を使用。python3 computations/verify_simple_radical_lines.py は numpy 2.3.5 と python-flint 0.9.0、最適化なし。素体53上の接空間と直線の同次小行列式、Hesse形の有理数上での補間・最大公約数、二重点標本を検査する。補間値は全て再代入する。根基階数2でのq方向は非消滅未証明。追加のas4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 単純印での階数八の三層と補完行列

finite_veronese_simple_radical.tex は有限辺の標識模型、marked_point_commutators.tex の行列表示、一般辺像の次元を使用。完全交叉の正規性判定とHenselの補題を使用。python3 computations/verify_simple_radical_companion.py は numpy 2.3.5 と python-flint 0.9.0、最適化なしで各根基階数の標本を整数と素体53で検査。Jacobi階数から標数零に持ち上げる。標本をAS性の証明には使わない。追加のas4利用・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 階数八の余法と七関係の繊維

finite_veronese_eight_contacts.tex は finite_two_word_expansion.tex の片側の核、finite_veronese_eight_form.tex の余次元13、isolated_linear_completion.tex の固定印の補完を使用。支配射の一般滑らかさ、接空間での階数条件、二平面の積での完全交叉次数を使用。追加のas4結果・数値標本なし。全稿再組版・独立監査・形式証明・新規性確定は未実施。

## 階数八の解直線の一般一意性

finite_veronese_eight_form.tex は finite_veronese_point_forms.tex の線型条件、finite_marked_secant_pencil.tex の隣接支持、finite_veronese_six_form.tex の辺像下界と一般点の階数六排除を使用。定階数鉛筆の根基の張る空間を射影直線上の完全列から直接計算。追加のas4利用・数値標本なし。独立監査・形式証明・新規性確定は未実施。

## 階数六の形式の標準形と全成分の一般点からの排除

finite_veronese_six_form.tex は finite_veronese_point_forms.tex の単射、finite_four_square_intersection.tex の不分岐性、finite_four_slot_evaluations.tex の非両対称成分のアフィン次元76以上を使用。Plucker直線の条件と低次関係を直接証明。標本計算・as4の追加利用なし。特殊辺の実現と階数8の排除、独立監査・形式証明・新規性確定は未確認。

## 一点における辺の余法の制限と交代形式

finite_veronese_point_forms.tex は finite_veronese_short_support.tex の余法表示、finite_three_exterior_spaces.tex の一辺の単射、finite_square_tangent_instantons.tex と finite_four_square_intersection.tex の平方根の接空間消滅を使用。二つの等方条件と低階数排除は標数零上の線型代数で直接証明。数値標本・追加のas4結果なし。全稿組版・独立監査・形式証明・新規性確定は未実施。

## 隣接辺の余法と短い支持の同時判定

finite_veronese_short_support.tex は finite_four_square_intersection.tex の四像の局所模型と finite_veronese_conormal.tex の余法長を使用。python3 computations/verify_finite_short_support.py は python-flint 0.9.0、最適化なしで素体53のWalsh標本の四位置と全六点部分集合を検算。標数零では五点までの全射を単元小行列で持ち上げる。六点例外数の不変性、全ASでの同じ全射、全稿組版、独立監査、形式証明、新規性確定は主張しない。

## 平坦な交叉内の有限Gorenstein商と相対的な持上げ

finite_veronese_relative_points.tex では小拡大に対する障害の消滅判定を生成元の関係から直接証明。finite_veronese_conormal.tex の変換微分、finite_veronese_eleven_ranks.tex の平坦性、標準的な形式的滑らかさの局所表示、標数零の一般滑らかさを使用。余長一の相対射影化は関手で確認。固定as4の追加利用・数値標本なし。独立監査・形式証明・新規性確定は未実施。

## 制限階数十一での生成イデアルと十次の平坦性

finite_veronese_eleven_ranks.tex は finite_veronese_multiple_lines.tex の平面差分、finite_veronese_excess.tex の交代行列、finite_veronese_net.tex の二生成元への射影、finite_veronese_incidence.tex の有限完全交叉の跡を使用。二行四列のEagon–NorthcottとBuchsbaum–Rimの複体は深さで直接検証。射影直線上の束の分解、射影空間の直線束のコホモロジーとCastelnuovo–Mumford正則性の標準的な生成定理を使用。平坦性の同値は交叉自体の局所Artin変形について。固定as4・数値標本に依存しない。全稿組版・全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 一般平面での余剰と制限階数十一の総次数

finite_veronese_multiple_lines.tex は finite_veronese_plane_section.tex の平面評価と次数、finite_opposite_conic_exclusion.tex の整曲線の次数、finite_opposite_plane_rigidity.tex の長さ8の二次評価と長さ9の一致、finite_veronese_conormal.tex の垂直接空間と像次元を使用。平面の一次関係の余核は階数二の核束で直接計算。総次数での排除は非被約構造を含む。飽和後のHilbert関数を生成四次式の倍数の階数と同一視しない。固定as4や数値標本に依存しない。全稿組版・全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 共通二次曲線と長さ五での矛盾

finite_opposite_conic_exclusion.tex は finite_opposite_conic_obstruction.tex の外積の全消滅と階数二の長さ1支持排除、finite_opposite_plane_rigidity.tex の長さ8の二次評価と整曲線の次数上界を使用。滑らかな曲線上の因子の重複度を含めて係数行列と特異鉛筆を比較。最後は点環の局所因子で余法加群を使い、共通中心での主イデアル性を別途証明。既存の被約域の結論を全局所型へ延長。固定as4・標本計算に依存しない。全稿組版・全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 共通二次曲線の長さ五と階数二の反対積

finite_opposite_conic_obstruction.tex は finite_opposite_product_gap.tex の全局所型での単射性、finite_opposite_plane_rigidity.tex の残余上の射影同定・支持長下界と次数制限、finite_veronese_plane_section.tex の平面制限の核を使用。反対積の長さ1支持の排除には共通二次曲線を仮定しない。直線の非被約切断も完全跡と巡回加群で扱う。滑らかな二次曲線の場合は被約点環からの排除と非被約点環への必要条件を区別。固定as4・標本計算に依存しない。全稿組版・全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 反対二位置の平面一致と共通交叉の整曲線

finite_opposite_plane_rigidity.tex は finite_four_square_intersection.tex の不分岐性、finite_two_word_expansion.tex の四関係、finite_nine_adjacent.tex の長さ9、finite_marked_secant_pencil.tex の隣接積支持、各切断上界と交代行列表示を使用。長さ7,8の二次評価について finite_quartic_high_generator_bound.tex の被約証明を残余で全局所型へ延長。制限階数12の二次曲線の条件付き記述は論理的な中間結果として保存し、二辺の比較で排除。制限階数11の整三次では二重被覆の分岐も点検。固定as4・数値標本に依存しない。全稿組版・全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 反対変換の繊維と微分

finite_veronese_conormal.tex は finite_four_square_intersection.tex の絶対余法、finite_veronese_incidence.tex の入射と枠、finite_veronese_excess.tex 以降の余剰長を使用。微分の同時上界は被約像閉包の一般点で使用。verify_veronese_rank_differential.py の追加分は素体53で各点の錐座標の微分とその核を使いPの340行を検算。標数零では既存の四次下界と新しい上界を併用。固定as4に依存しない。全計算再実行・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 制限階数十二の九次階数表

finite_veronese_net.tex は finite_veronese_excess.tex の交代行列表示、二生成元の鉛筆、九次の跡、finite_veronese_plane_section.tex の純曲線と二次曲線の和を使用。一次関係の係数と符号、直線上の分裂、外二乗での非一元生成点、Hilbert--Burch分解と積空間のKoszul消滅を点検。候補の実現性とAS成分所属は別問題。計算標本・固定as4に依存しない。全稿組版・全計算再実行・独立監査・形式証明・新規性の確定は未実施。

## 一般平面と制限階数十二の曲線

finite_veronese_plane_section.tex は finite_plane_sections_and_tangent_incidence.tex の平面長上界7、finite_nodal_cuspidal_marks.tex の直線長上界3、finite_veronese_excess.tex の射影化の閉埋込み、finite_two_word_expansion.tex の長さ10の一致を使用。一般切断のHilbert関数と純化、平面曲線のEuler標数、平面二次曲線の和をスキームで点検。固定as4・標本計算には依存しない。全計算再実行・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 制限階数十四と十三の余剰

finite_veronese_excess.tex は finite_veronese_rank_locus.tex のEagon--Northcott分解、finite_nodal_cuspidal_marks.tex の全有限窓の直線切断長、finite_veronese_incidence.tex の九次評価と像次元を使用。交代行列の可分解性と鉛筆をスキームで扱い、点選択の次元上界を別に証明。計算標本・固定as4には依存しない。全計算再実行・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 反対変換の入射と九次・十次

finite_veronese_incidence.tex は finite_veronese_rank_locus.tex の枠と一般ファイバー、finite_four_square_intersection.tex の全八射影、double_point_opposite_reconstruction.tex の三次小行列式による二重化を使用。九次は体上の跡、十次は平坦変形での閉性を保証する。verify_veronese_rank_differential.py の追加分は素体53で二十式の五次倍1120列、六次倍1680列を全て使い、十次の微分には四次からの下界を使う。固定as4は不要。全計算再実行・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 反対変換の制限階数

finite_veronese_rank_locus.tex は finite_four_square_intersection.tex の二像・四像比較と全八射影、veronese_pencil_quotient.tex の有限辺のEagon--Northcott分解、walsh_full_component.tex の成分所属、configuration_quartic_pencil.tex の一般配置復元と veronese_pencil_quotient.tex の巡回・逆転不変性を用いる。verify_veronese_rank_differential.py は python-flint 0.9.0 と既存の行単元検査を使用。素体53の両対で20本の制限、五共通式の全勾配、微分全百行を計算し、標数零の一般点での上界を別に証明。固定as4は不要。全稿組版・全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 四つの平方の交叉

finite_four_square_intersection.tex は finite_hilbert_double_locus.tex の垂直ファイバーと反対三文字像、finite_fixed_ring_defect.tex の固定環接次元、finite_four_slot_evaluations.tex の成分下界を使用。固定as4は追加成分の低階数での下界にのみ使用。verify_four_square_intersection.py は python-flint 0.9.0 で素体53の分裂二十点、全四つの核、全十五通りの和を検査。標数零では単元小行列の下界と30節点四次三様体型の一般点の上界を併用する。全稿組版・全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 三文字像19と中央反復

finite_rank_nineteen_module.tex は finite_binary_line_lifting.tex の直線商と第一関係の具体的持上げ、finite_hilbert_double_locus.tex の三積零化元の支持下界13、finite_cross_edge_prolongation.tex の二辺余核と反対写像を使用。中央を可換に反復する加群の証明で、元の経路代数の高次正則性は主張しない。固定as4・特定の標本に依存しない。全計算再実行、全稿組版、独立監査、形式証明、新規性確定は未実施。

## 中央直線の第一関係の持上げ

finite_binary_line_lifting.tex は二辺の有限グラフと共通射影、主原稿 DDLpencils 定理1 のKronecker標準形、正則列のKoszul分解を使用。直線切断上の余核と第一Torを別に計算し、finite_cross_edge_prolongation.tex の交代条件の全消滅を導出。標数零代数閉体上の証明で、固定as4・特定の有限標本に依存しない。前節のWalsh検算は保存、再実行なし。全稿組版、独立監査、形式証明、新規性確定は未実施。

## 異辺の核と反対写像

finite_cross_edge_prolongation.tex は finite_two_word_expansion.tex の特異行列を含む反対同定、finite_three_slot_evaluations.tex の反対積の直交補の支持長、finite_square_tangent_instantons.tex の二重次数 (1,2) の完全交叉計算を使用。超過は四次元空間の外積の条件で正確に測る。verify_three_exterior_spaces.py の追加検算は python-flint 0.9.0、標数53の分裂二十点上で全十六積、直交補と中央の積、全九十六列の行列を計算。上界と非零小行列で標数零に移す。固定as4は新結果に不要。全計算再実行、全稿組版、独立監査、形式証明、新規性確定は未実施。

## 二係数の片側の像と反対位置の同定

finite_two_word_expansion.tex は finite_nine_adjacent.tex の長さ9と巡回商の証明を使用。片側での評価だけを制約し、相手側は一変数環の完全跡を使って次数を評価。二関係の共通支持には finite_nodal_cuspidal_marks.tex の直線切断長3が必要。四関係による反対同定は有限Frobenius条件だけで成立する。理論証明。固定as4は不要。全計算再実行、全稿組版、独立監査、形式証明、新規性確定は未実施。

## 三空間の和による固定環余核

finite_three_exterior_spaces.tex は finite_point_chart.tex の平方の単元同定、finite_square_tangent_instantons.tex の二重次数 (1,2) の単射、finite_hilbert_double_locus.tex の垂直接零、finite_edge_obstruction_pencils.tex の一辺双対を使用。和の公式と純テンソル排除に固定as4は不要。追加成分への39の上界にのみ従前の依存を維持。Walsh標本の入力は walsh_full_component.tex と verify_walsh_full_component.py の二切断と横断二十点。verify_three_exterior_spaces.py は python-flint 0.9.0 の素体上で全行を検査。標数零には単元小行列と階数上界を併用。全計算再実行・全稿組版・独立監査・形式証明・新規性確定は未実施。

## 九支持への拡張と十一での一致

finite_nine_adjacent.tex は finite_hilbert_double_locus.tex の長さ8の下界、finite_marked_secant_pencil.tex の支持長、平面切断長7を使用。二係数のイデアルの巡回商と固有ベクトルから全ての部分スキームを扱い、二つの三次曲線のグラフを強制して排除。長さ11での一致は以前の長さ13の証明の一線性を拡張。形式的全射性は直下の被約支持上の階数8の系から導く。固定as4は不要。理論証明。全稿組版、既存計算の全再実行、独立監査、形式証明、新規性確定は未実施。

## 全局所型における一辺の変形

finite_edge_obstruction_pencils.tex の thm:all-edge-obstruction-pencils は下記の主係数の結論を使い、非主係数の鉛筆を三次の可換行列または二平面の交叉に帰着。cor:edge-nine-versal-all-types は four_cycle_quantum_component_germs.tex の thm:isolated-shift-separation の正則列比較を六座標の差分へ適用し、完全跡の双対基底で局所長が現れるため標数零を使用。支持数11以上で辺の変形を扱う際に局所型の条件は不要。二辺の同時変形は別に検査する。理論証明。固定as4は今回の二結果に不要。上流全体の再検算、全稿組版、独立監査、形式証明、新規性確定は未実施。

## 一辺の障害鉛筆と二つの十五次元空間

finite_edge_obstruction_pencils.tex は四辺有限Frobenius窓を仮定し、finite_plane_sections_and_tangent_incidence.tex の平面切断、finite_nodal_cuspidal_marks.tex の直線切断、finite_hilbert_double_locus.tex の長さ8の下界を使用。変形自体には補完を要求しない。主イデアル条件から係数を一つの環上で比較、固有値ごとの長さと冪乗の階数差で全Jordan型を処理。曲線状因子の一辺の変形と三文字全射の窓の同時変形を区別。固定as4は新しい四結果には不要。理論証明。全稿組版・上流の全計算再実行・独立監査・形式証明・新規性確定は未実施。

## 固定環での積微分と一般の支持数

finite_fixed_ring_defect.tex は four_cycle_quantum_component_germs.tex の積微分の式を用いる。被約時のHochschild同定は使用せず finite_hilbert_double_locus.tex の三枠の主束、有限平坦な完全交叉と一次変形の完全列で計算。接次元上界は finite_ternary_pair_dimension.tex による。局所環を変える族にも適用するため冪零行列の中心化代数から一点支持の次元を直接評価。階数10,11の応用は固定as4依存と finite_planar_four_seventeen.tex、finite_seventeen_site_pencils.tex の既存の全支持15,16,17以上の結論を使用。理論証明。上流計算の全再実行、全稿組版、独立監査、形式証明、新規性確定は未実施。

## 有限AS成分の一般点からの中支持3の除外

finite_ternary_pair_dimension.tex は ternary_point_subalgebras.tex の三次重なりと評価核、純関係排除を使用。二印の計数は標数零での三次元行列のJordan形と二項四因子の安定化Lie代数、二切断の線型消去。対角印の次元は maximal_tangent_classification.tex と elliptic_tangent_windows.tex の族と特殊化、成分の下界と一般点は clifford_complete_deformation.tex を使用。この次元比較に固定as4は不要。未知成分の階数下界には直下の固定入力と finite_rank_eight_all_marks.tex、finite_rank_nine_all_marks.tex、被約時の finite_five_space_rank_one_curves.tex の結論を適用。理論証明であり上流全体の再検算、全稿組版、形式証明、独立監査、新規性確定は未実施。

## 片側対称な有限AS窓の大域所属

finite_symmetric_two_marks.tex は ternary_point_subalgebras.tex の中支持下界と純関係排除、finite_hilbert_double_locus.tex の支持長による縮約、finite_opposite_product_gap.tex の対称性判定を使う。異なる印の議論は有限Frobenius段階で成立。高階数の対称核は mixed_point_orbits.tex 冒頭、cone_kernel_binary_transfer.tex と smooth_kernel_binary_transfer.tex の二項分解に依存する。対称核なしは finite_quartic_grassmann_windows.tex、平方核の三次元接点は elliptic_tangent_windows.tex で位数4の場合に固定as4を用いる。非安定点全体の除外は double_middle_finite_windows.tex の固定as4依存を維持。今回の追加は理論証明。先行証明の全検算、全稿組版、形式証明、独立監査、新規性確定は未実施。

## 有限な二辺の交叉と反対位置の剛性

finite_hilbert_double_locus.tex は finite_point_chart.tex の平方直交、finite_square_tangent_instantons.tex の接空間、four_cycle_quantum_component_germs.tex の一般辺の一意性と巡回接次元、isolated_linear_completion.tex の主束を使う。中央の有限平坦完全交叉のHilbertスキームを使い、標識不要で重複点を含める。分離性には三次制限だけを用いる。長さ13の剛性は finite_marked_secant_pencil.tex の最小支持と二平面切断、finite_nodal_cuspidal_marks.tex と finite_plane_sections_and_tangent_incidence.tex の切断長、finite_three_slot_evaluations.tex の支持長9の下界から導いた。長さ7の支持で一方のみ平面の場合も含む。今回の追加は理論証明。先行証明の全検算、全稿組版、形式証明、独立監査、新規性確定は未実施。

## 全孤立域と六生成点の一辺復元

isolated_linear_completion.tex では four_cycle_quantum_component_germs.tex のグラフ条件、四移動のKoszulサイクルと単純印での降下、four_window.tex の四次交叉を使用。一般の固定印では四次障害と線型核の比較は不等式を使用。基底上の固定性は相対正則列から導く。有限域での既知成分の絞込みは global_component_coverage.tex による。十個の二重点の例を対角変更し、QQ(i)上で復元を検算した。既存の全次数認証を前提とする。外部as4の追加仮定なし。先行証明の全検算、全稿組版、形式証明、独立監査、新規性確定は未実施。

## 一般非有限の周期1接点

quintic_septic_connection.tex 末尾では binary_sextic_exclusion.tex、nonhyperelliptic_sextic_exclusion.tex の反対縮約とHilbert–Burchによる三割線を利用。二次曲線や二直線に対し空間を張る仮定を移さず、純関係がないことから二次曲線制限の端支持を復元し、二直線の交点は変数を逆にして別途処理した。finite_cubic_separators.tex 冒頭の余因子分解は行列式が零なら三つの交代関係があるところまでを使用。閉点への移行は all_as_semistability.tex、unrestricted_corridor_exclusion.tex、split_binary_pencil_charts.tex、smooth_quadric_quotients.tex、curve_graph_pure_exclusion.tex の非有限域の有限条件による。固定as4は周期1像から既知十七成分への包含に用い、周期1接点から通過成分の一意性を仮定しない。今回の追加は理論証明。先行証明の全検算、全稿組版、形式証明、独立監査、新規性確定は未実施。

## 節点置換の補証と純六次の残余

四次の固定長3・4では二成分保存で二節点交換、二直線交換で三角形の場合が従来の列挙に不足していた。isolated_one_curve_reduction.tex の lem:quartic-node-permutation に両方を補い、QUARTIC-EMBEDDED-THREE と LOW-DEGREE-PERIOD-CONNECTION で明示的に適用。後続結論は不変。verify_singular_quartic_inversion.py 末尾で三角形の倍率自由の場合を有理関数体で、例外値と二節点交換を有理数体で網羅。quintic_septic_connection.tex では line_component_as_test.tex 冒頭の階数2、rational_quartic_exclusion.tex の三割線鉛筆が相補な場合の核束とHankel行列式を利用。四次部分への固定長4の計算は交叉の基因子を除いて二階差自明を証明してから適用。既存の全計算と全組版、独立監査・形式証明・新規性確定は未実施。

## 五次と七次の周期1接続

quintic_septic_connection.tex の五次は genus_one_polygon_exclusion.tex の既存の五角形排除、isolated_one_curve_reduction.tex の交叉長3の貼合せを使用。七次では pure_curve_finite_defect.tex の部分曲線の種数上界、reducible_septic_coverage.tex と integral_septic_boundary.tex の被覆、septic_bielliptic_forms.tex 末尾の周期1例を使用。singular_integral_quintic_exclusion.tex のGorensteinの場合は三次鉛筆までを整五次部分に適用し、五次単独の固定長矛盾や genus_two_quintic_ruling.tex 末尾の次数矛盾は移さない。verify_quintic_septic_connection.py は verify_genus_two_quintic_ruling.py の奇部分の式を読み、偶部分を合わせて有理数体上の多項式と関数体で検算。全次数は septic_point_curves.tex の可換三文字による。外部の分類入力の追加なし。既存の全計算再実行、独立監査、形式証明、新規性確定は未実施。

## 純次数4以下の周期1接続

isolated_one_curve_reduction.tex 末尾では isolated_two_curve_reduction.tex の貼合せ、固定部分の局所表示、四辺の核、cut_serre_criterion.tex の二辺移送を使用。特異四次に対して滑らかな楕円四次の四次式の特殊化を仮定しない。verify_singular_quartic_inversion.py は QQ 上で14行の多項式除算・余因子と評価階数を検査し、残る対合三例も直接検算。verify_additive_quartics.py と verify_tacnode_length_two.py の末尾では固定部分の接次元2となる場合を補う。一般点の純次数制限は特殊点すべての純次数制限を意味しない。新規性・独立監査・形式証明は未確定。

## 孤立点を持つ全通過成分

isolated_one_curve_reduction.tex の五次は pure_curve_finite_defect.tex の prop:embedded-fixed-length、point_graph_curves.tex の偏極漸化式と孤立長2の交換割線を使用。verify_quintic_cubic_conic.py は QQ と16次円分体で交叉長3の全分割を扱い、自由係数は多項式恒等式と核束の階数で処理する。埋込み長3の純四次は quartic_polygon_period.tex の固定イデアル、孤立長2で得た二次曲線二本と加法群三型の座標、verify_additive_quartics.py と verify_tacnode_length_two.py の固定長3の計算を使用。接する二枝の保存で分母係数が異なる場合は、固定長2の定理のうち固定長によらない計算部分を使用する。孤立部分の一般化は quartic_polygon_period.tex 末尾と同じ。新たな外部入力なし。孤立点のない場合や有限辺全体の既知成分への所属は未確定。

## 孤立長2と純四次の残余

isolated_two_curve_reduction.tex では integral_septic_boundary.tex の空間接点の自動認識、elliptic_ore_recognition.tex と maximal_tangent_ore.tex の三生成移送を使用。finite_quantum_closed_limits.tex の有限性を要しない最初の退化だけを一般に適用し三辺の交叉直線で極限を決定。交換割線は line_component_as_test.tex の制限に基づき verify_cubic_swapped_secants.py でQQ上の全線型方程式を検算。四点で対合の場合はQQ(l)の核枠と小行列式を多項式として検査し、l=0,1以外の全値を扱う。二接線は接線方向の追加消滅も使用。

純次数は pure_curve_finite_defect.tex、固定微分は point_graph_fixed_differentials.tex、純有理正規三次は twisted_cubic_two.tex、四角形の文字交換は quartic_polygon_period.tex を参照。各曲線型の実現の全判定・網羅的同型分類、独立監査、新規性確定は未実施。新たな外部入力なし。

二本の二次曲線には quartic_polygon_period.tex の二角形座標と固定イデアル、quartic_single_embedded.tex の二枝接点座標と二捩れ点付き楕円四次型への特殊化、cut_serre_criterion.tex の二窓延長を適用。verify_fixed_node_digon.py はQQ上のLaurent式で全符号の階数・Schur補元・移送を検算し、verify_nodal_quartic_component.py を同一ディレクトリから再実行して特殊点を照合する。verify_tacnode_length_two.py はQQ(i)とQQ[u,e]で例外倍率、枠の小行列式、偏微分、二辺の移送を検算する。

加法群三型は point_graph_curves.tex の偏極漸化式、quartic_polygon_period.tex の固定イデアル、cut_serre_criterion.tex の二辺移送、global_component_coverage.tex のAS一般化を使用。verify_additive_quartics.py で QQ 上の多項式恒等式、非零小行列式の全例外、関数体階数、周期1接続点の三辺を検算。二重曲線は内部の分裂二重構造から直接導き、外部の通常graded持上げ認識を仮定しない。閉包の全点での正則性や通過成分の一意性は使わない。

## 有理正規三次と孤立長2

twisted_cubic_two.tex は graph-shift-koszul-class、fixed-differential、pure-curve-defect を使用。割線三次式の非消滅は elliptic_binary_cubic_pencils.tex の平面像排除、二グラフの物理座標と接点は split_binary_pencil_charts.tex の二つの証明を参照。三支持の巡回移送は ternary_point_subalgebras.tex、全次数は cor:all-one-dimensional-point-graphs。成分接続は global_component_coverage.tex の一般化閉性による。

verify_twisted_cubic_two.py では有理数係数の多項式・有理関数で各Schur補元、六項の辞書式消去、対称行列式と例外パラメータ、二次超曲面の階数を検算。周期1の実例はQQ上で次数5までの交わり・両側ファイバー・曲線外三開のイデアルを検査し、巡回と接次元3の四乗根にはQQ(i)も使用。全特殊点の通過成分、成分名の同定、独立監査、新規性確定は未実施。新たな外部入力なし。

## 節点四次と二枝接点と孤立長3

quartic_single_embedded.tex は point_graph_curves.tex の偏極漸化式と quartic_polygon_period.tex の余法加群判定を使用。二捩れ点付き楕円四次型への所属には rectangle_component_point_geometry.tex の両対称軌跡と rectangle_unrestricted_components.tex の既約成分を使う。verify_nodal_quartic_component.py は指数全体・両切断と例外枝、verify_quartic_tacnode.py は二枝の127次小行列式・例外値の二切断と二重二直線の重み別小行列式を有理数係数の多項式・有理関数で検算。両特殊点の逆捻りと余法線はQQ上。尖点には point_graph_fixed_differentials.tex、固定二次曲線には fixed_conic_completion.tex の既知結果を適用。新たな外部入力なし。全次数の独立監査・新規性確定なし。

## 四次多角形と孤立長4

quartic_polygon_period.tex は reduced_quartic_point_curves.tex の被約四次の選択肢と二角形の貼合せ表示を使用。verify_quartic_polygon_period.py は全語・全非空台の選択とSmith分解をZZ上で検算。verify_quartic_digon.py は三項中二つの相殺を許して全640式を消去し、閉路条件と正規化後の全式、階数例外、二移動指数、QQ(h,a,b,d)の四元群分解を検算。三成分の同定は full_thin_parallel_cover、rectangle_unrestricted_components、elliptic_quartic_klein_cover の平行方向の証明に従う。AS一般化は global_component_coverage.tex:prop:as-components-generic-points を使う。

非被約を含む固定イデアルには genus_one_point_marks.tex の多重次数零束の補題の証明と four_cycle_quantum_component_germs.tex:thm:graph-shift-koszul-class を適用。孤立長4での帰結には pure_curve_finite_defect.tex と fixed_conic_completion.tex、点対応の曲面次数上界と二次曲面商、平面三次と不変直線を使用。孤立長の一般化には射影族の形式関数定理を用いる。固定as4の全終端像被覆から逆向きの成分数は推定しない。新規性確定・独立監査なし。

## 滑らかな楕円四次点成分

sections/elliptic_quartic_klein_cover.tex は四移動が平行移動のとき、elliptic_two_torsion_crossing.tex の四対角計算を点グラフのねじれた終辺へ適用する。二階差が二捩れという部分は既存の opposite_curve_divisor.tex:cor:curve-divisor-monodromy とも一致。偏極は point_graph_curves.tex、埋込みなしの固定点数は point_graph_fixed_differentials.tex。非平行移動では四和写像の双対核と四つの鉛筆からの積表示、二項の階数障害を使う。

欠色では polynomial_all_degree_open.tex:prop:sklyanin-component-polynomial-open と central_pbw_components.tex:thm:central-pbw-pure-square-commutative-graph の証明の水準付き曲面、thm:isolated-edge-descent と thm:pure-square-full-as-classification を使用。二重色では klein_two_doublet_supports.tex の148代表を既存入力とし、verify_elliptic_quartic_klein.py は全代表で各位置の三通りの必要条件を検査し、四比の恒等式をZZ上で確認。残る8代表は parallel_invertible_rectangles、parallel_symmetric_surface と rectangle_unrestricted_components、rectangle_component_point_geometry で既知成分に入る。完備な薄色の全係数被覆は full_thin_parallel_cover、異方向の周期1は klein_sparse_transverse、反転の同定は marked_gram_smoothing を参照。孤立長4では異方向を幾何的に排除し固定as4終端表を要しない。個々の全通過成分は未決定。外部入力の追加、独立監査・新規性確定なし。

非平行移動の残りは同節の thm:elliptic-order-three-impossible、lem:elliptic-inversion-quartic、thm:elliptic-inversion-period-one。四項の加法公式は二倍写像と四点の関数の二次補間から直接証明。verify_elliptic_quartic_rotations.py では位数3を三捩れの三代表へ落とし、QQ(ζ₃)で両切断の全七次小行列式の倍数の線型包に必要式の冪が入ることと残点の階数を検算。反転の全偏極一致の場合はQQ(t)で作った多項式枠、五次行列式の整除、特殊点、巡回を検算。特殊化で次元が増えない根拠は二二次完全交叉と四項のイソジェニー表示。系の十七成分への帰結だけは既採用の ALL-GRADED-IMAGE-SEVENTEEN-COVER に依存。固定as4に変更なし。

## 四移動固定の滑らかな二次曲線

sections/fixed_conic_completion.tex は conic_component_as_test.tex:thm:conic-component-as-test の全次数十分条件を、三次の関係と有限Frobenius開への延長で満たす。平面三次部分曲線がある場合は plane_cubic_mark_normality.tex を使う。四位置の印付き同型は frobenius_tensor.tex で最高テンソルへ戻す。純曲線一本では四移動恒等を四移動のKoszul類から取り、相対Hilbertスキームの固有性により全通過成分で一般辺が有限と分かる。孤立長5以上への帰結にはさらに pure_curve_finite_defect.tex と point_graph_fixed_differentials.tex、直線の周期1接続を使う。

Walshへの接点には内部の terminal_image_reductions.tex:thm:scalar-minus-star-nonzero-walsh の比較族を (b,p,r,h)=(1,-5/4,-17/16,1/8) で使用。固定as4の 57f6b7e615d4b97135d688f11752f98841d9eb6f の research/proofs/SCALAR_MINUS_TWO_MIXED_COMPLETE.tex (blob 32071c76da8bfb24fca95131448ec338e3159960) の五行と非零係数、SCALAR_MINUS_TWO_MIXED_STAR_NONZERO_SQUARE.tex (blob 2cc5f14e2717fea53f20428866a3d95e9bd38391) の十方向の順序・非等方条件、SCALAR_MINUS_TWO_MIXED_STAR_ANISOTROPIC.tex (blob 79180f865806ce91fcc5e144dc94b7cb59ac66bc) の水平階数三の定理と規格化を選択照合。既採用の全次数定理の独立再監査はしていない。as4への書込みなし。verify_fixed_conic_completion.py で有理数上の平面制限、QQ(i)上の七変数の有理関数体での六関係・三次式の係数・一移動、比較族との全256係数、97での階数を検算した。新規性・全域被覆・独立監査・形式証明の確定ではない。

## 孤立点対と一辺降下

正本は four_cycle_quantum_component_germs.tex の thm:isolated-shift-separation から ex:isolated-edge-descent。all_as_semistability.tex:thm:all-as-semistable の空または一点の両端ファイバーと純関係排除を区別する。前者だけで opposite_evaluation.tex:cor:finite-edge-point-sequences の核直線証明が使え、孤立局所環でのKoszul比較と対角消去が四移動と三次分離を与える。単純印の一辺降下は thm:finite-as-edge-component-descent のエタール降下と marked_completion_frobenius.tex の点対有限性を要しない二定理による。行列組の既約性を仮定しない。実例は thm:symmetric-frobenius-chart の二次正則列双対。両印のJacobi行列式と補完・微分はQQで再現する。

長さ評価では純関係排除も用いる。thm:finite-plane-section-seven の平面上の証明と lem:finite-flat-conormals の局所恒等式を適用し、正次元部分を含む全点対族の平坦性を仮定しない。直線グラフの吹上げ・長さ14の鉛筆・非曲線状局所環の排除は本文に証明した。十七成分の次元は thm:finite-seventeen-two-component-filter、周期1についてのみ固定as4被覆 cor:all-graded-image-seventeen-cover を使用。外部入力ノートv26までを保持し、その一般認識結果をこれらの新証明の前提に加えていない。独立監査・形式証明・新規性の確定は行っていない。

孤立長の最適上限は同節の thm:sharp-isolated-length-ten。零次元全長は既存の pure_curve_finite_defect.tex:thm:pure-curve-defect の式を使う。重複証明を統合し、prop:point-graph-total-excess はその残余双対列の局所自己双対までを述べる。line_component_as_test.tex の反対縮約、conic_component_as_test.tex の偏極同定、cross_product_parameters.tex の既知AS入力による。最適性は(1,i,2)の十単純点と直線上の四埋込み点で実現する。

thm:graph-shift-koszul-class は point_graph_fixed_differentials.tex:thm:fixed-differential の被約局所完全交叉の場合を、六関係のKoszulサイクルから係数制限を使って拡張。非被約では制限射の単射を仮定しない。孤立長9・10の二次曲線を排除する際、被約枝には同定理の恒等時の次数式を、二重直線には両平面法線の積と二次式の係数を使う。n≥7は余長定理の次数4以上の上限と plane_cubic_mark_normality.tex、curve_graph_pure_exclusion.tex の全次数認証を使用。

反転付き曲面は split_repeated_surface.tex の全接階数と二母数全域、reflected_collision_fibers.tex の横断指標、verify_split_repeated_surface.py の単元主元での核積行列を確認した。verify_reflected_transverse_order.py は全十二行列式の単純零をQQ[t,c]で検算する。形式消去後の十二混合項がWalsh方程式と他枝を分離する。split_simple_surface、split_surface_all_fibers、split_spectral_line_classification、split_two_eigenvalue_jordan、split_single_eigenvalue_jordan、isolated_split_component の各定理と thm:walsh-component-period-one-anchor を照合。通過成分内で母数を動かし最小周期1実点を得る段階と軌道退化を区別する。新しい外部入力・独立監査・形式証明・包括的な新規性確認はない。

反転付き重複曲面は同節 thm:reflected-klein-component、cor:reflected-negative-fiber で全パラメーターの成分所属まで決定。rectangle_component_point_geometry.tex の thm:klein-bisymmetric-irreducible の総文字・四色階数と rectangle_unrestricted_components.tex の二捩れ点付き楕円四次型次元を使用。verify_reflected_klein_twist.py は28語から両対称表示を復元し、QQ(i)(t,c)で全256語を照合。階数は総和一定により一点で足りる。reflected_collision_fibers.tex の補正二移動と同変接射影を使い、例外二曲線の全流入で交叉を判定する。直線の周期1接続は成分次元の仮定を除いた。全AS点がこれらの成分に入るとは主張しない。

## 巡回四次評価と有限点移動の表現

`prop:four-cycle-finite-evaluation-defect` は内部の `thm:finite-cubic-separators`（スキーム上の四移動恒等）、`thm:finite-four-slot-rank`（四文字像19/20）、`thm:four-cycle-cotangent-traces` を合成する。切れ目をまたぐ関係も消えることから完全列を作る。`prop:four-cycle-point-character-evaluation` の不変自明化は有限X上のLの切断sの四つの引戻しの積で直接構成し、外部の降下定理を追加仮定にしない。左巡回には逆点移動の引戻しを対応させる。一般のgraded Nakayama接合はこの同一関係の巡回表示とは区別する。

`cor:cross-source-finite-point-cycles` は既認証の全FDC/FSC/TN1/EN2/EN3の滑らかさ・四指標と有限AS両対称点のB所属だけを追加入力とする。有限性と被約性は新たに全域認証したのではなく、表の正確な条件である。非被約にも関数表現と不変環の長さは成立するが、点の置換型は被約の場合だけである。これらは自足的な構造証明と単独自己点検であり、新しい外部係数取得・全次数計算・独立監査・文献上の新規性確定を行ったとはしない。新たな大規模計算は不要。

`prop:four-cycle-cut-point-ideal` は三つの線状関係挿入の商A4に第四の巡回挿入を加えるだけの完全列と、`cor:finite-asymmetric-point-ideal` の右・左三/四次生成を用いる。三次生成元へ最初の一文字を掛ければI4へ入るため、全長さ4以上はI4で生成される。新しい全次数AS認識定理は仮定しない。有限FDC/FSC系では同一関係の移動が両反対同定条件を互いに移すので、この復元を適用できる。既知単重み第二族b=1/2は有限辺判別式1/4、両対称、接77なのでK2となる反例であり、新成分の証拠ではない。原結果の所在は `simple_weight_finite_windows.tex:prop:simple-weight-curve-all-component-germs` と `finite_torus_slices.tex:thm:finite-torus-all-component-germs`。これらの全母数証明書は保持し、再実行していない。

`prop:four-cycle-cut-hochschild-three` は内部の四層Koszul補題から二側解消を構成し、最後の二つのHom項の像をR2/R3の関係挿入と直接比較する。HH3≅Q4、HH2-HH1=c4-5はこの明示複体だけから従い、未知のAS性や点加群の圏生成を仮定しない。普遍点加群の最後の係数直線はL3の逆で、相対Ext3は四文字束になる。二側解消との比較写像の最後がw(p3)であるため、Hochschild特性写像は四次評価そのものである。点解消の直接入力はfinite-cut-point-pairings節。全次数のHochschildコホモロジーを形式的な接空間次元や成分次元へ無断で置換しない。

`prop:four-cycle-product-jacobian-defect` は被約有限Xと一つの三文字評価の同型を仮定する。Nは各点加群のEndの直積で、異点間Homを入れない。右加群の二側作用(a f b)(m)=f(ma)bを固定し、Λ→Nの隅別単射から余核Cを作る。自己Ext2=0だけでK=HH2(Λ,C)、三文字同型からCの最高隅が零となり、76/192/120/0の二側Koszulコチェインを得る。異点間Ext直交性・全次数AS性は依存でない。

`cor:four-cycle-smooth-edge-transversality` は一辺の六本の(1,1)完全交叉をGrassmann60次元で動かし、有限エタールな二十点標識と40本の座標直線自明化を選ぶ。四空間二つの基底を忘れるGL4²-torsorの次元32を引いて68を得る。rank10条件からの逆構成はArtin基底でも長さ20の全零点を復元する。120行ヤコビ余核の残余は二つの中間微分像の和の余核となる。これらは自足的な構造証明であり、新しい私有係数・数値標本・大規模計算を入力しない。全域横断性、未知成分での被約性や三文字同型、配置空間の全成分とAS成分の同定は未証明。

`thm:finite-configuration-formal-model` は同じ被約有限・一三文字同型の範囲を任意の局所Artin基底に拡張する。積の階数10、三積の全射、関係挿入48→44の全射から三次交差の階数4が保たれる。四つの枠でテンソルを復元し、逆向きには有限エタール二十点の標識と三組の直線自明化を取る。相対点延長は `opposite_evaluation.tex:cor:finite-edge-point-sequences` の階数3直和因子の証明を基底上で適用する。両構成の逆性から64/60次元の滑らかな共通変形空間を得る。新たな係数表・外部定理の特別な分類・数値標本は使わない。形式的な枝と大域成分を区別する。`cor:finite-configuration-complete-intersection` はdimZ=76を追加し、120本のSchur式の高さと生成数の一致から局所完全交叉を得る。この局所次元の一様性と全次数AS性は未証明である。

`prop:finite-edge-projection-square-fiber` は被約な一辺で、完全跡の比gを一座標で規格化し、その一意な形式平方根hを取ってL=hU'、L²=U²とする。逆向きにはL²=U²からLVが完全跡に関し等方となり、十個の独立な積が張るLagrange直和因子によって積階数10がArtin基底でも従う。従って射影ファイバーは19単元変数と固定平方根の積。`finite_square_tangent_instantons.tex:thm:finite-square-tangent-instantons` の接空間同定の証明を選択的に再読し、各δを交代形式の線型交叉で計算する。四窓への延長はこの一辺の同定の依存でない。

`thm:finite-normalized-edge-intersection` は各Uの二次評価単射性で単元安定化がスカラーだけと示し、H=D×/k×の19次元軌道に形式横断切断を取る。中間45次元、辺30次元、三空間の単元57変数を除く。第二辺では外側U2を可変として(U2,U1)の順に前命題を適用する。各写像の核δと、二写像を合わせた余核Kを区別する。`single_edge_instanton_extension.tex:thm:single-edge-instanton-extension` の証明を再読し、片側対称ASの対称座標には一次元の非退化交代方向が存在することを保持する。全AS辺のδ零は採用しない。これらは構造証明で、計算の再実行・新たな私有係数表・外部分類の採用はない。

`prop:finite-edge-global-double-space` は三次評価同型のGrassmann開Gと有限な積階数10の辺Eを定義する。任意の基底上でaU⊂Uを二次単項式の係数で比較するとaはスカラーとなる。自由な19次元トーラス作用を横断するエタール局所切断の同値関係から、滑らかな代数空間M45とC30を構成する。二辺の降下はC×_M Cで、対角の三積次元は16。開な四窓復元と既存二窓延長定理で、全次数AS点のS20軌道が指定範囲のindexed同型類を与える。

`cor:finite-edge-generically-birational` の直接入力は `finite_window_rigidity.tex:thm:finite-all-square-roots` と `thm:generic-finite-window-obstruction` の最初の固有族の議論。両証明を選択的に再読した。二十点例の固定平方根が全2^19符号倍の被約点で尽きることを保持し、固有性により全根を尽くす開条件を使う。旧80三つ組等の全有限証明を今回再監査したとはしない。追加の厳密検算は `verify_finite_square_chart.py` のframe/products/tangent_dimensionだけを呼び、有理数上で左右とも80変数100式の階数64、基底16変数除去後の接次元0を確認した。全比チャートや非被約対照例は再実行していない。標識被覆の各連結成分が関係Grassmann開へ全射であるため、一般一意性は全C成分に成立する。Cの連結性と非対角部分の既約性は未証明。

`thm:finite-edge-full-monodromy` は一般六双一次式の被約二十点の全標識に適用する。一点・相異なる順序付き二点を含む六平面の接続は階数15/14の評価核上のGrassmann束で既約となり、二重推移性を与える。標数零のBertiniにより一般五超平面切断は滑らかな既約次数20曲線。接線Grassmann写像の微分の核から接点を復元して一般接線の一意性を示し、その接線を含む一般超平面が2sと18単純点を切るとする。sで非零の式で摂動した局所判別式は付値1、慣性は互換である。これでS20となる。全標識の既約性からトーラス/基底torsorと自由単元商を通してCの既約性を得る。Bertiniとエタール被覆のモノドロミーの標準原理の適用であり、一般原理の新規性は主張しない。外部係数表や数値標本は入力しない。

`thm:finite-edge-normalization-gate` は三次評価の独立な二十行から |I|≤binom(r(I)+2,3) と厳密不等式 |I|<5r(I) を得る。貪欲基底の重み公式で全H余指標のHilbert–Mumford不等式を直接示し、既存の安定商の標準入力でMを準射影とする。Eの局所閉条件がM²へ忠実平坦降下してCも準射影、pは分離的。GIT一般原理の今回の原典再監査はしていない。

正規化と準有限射の原典は Stacks Project GitHub `stacks/stacks-project` の固定commit `58aa52616ac4dd2abbe09658e4f090f126371076`。`morphisms.tex`（blob `28685eaee727e47cd141ec25b19857ef3807eeed`）の `lemma-normalization-normal`（特に(4)と証明）、`lemma-nagata-normalization`、`lemma-finite-birational-over-normal`、`lemma-quasi-finite-points-open` を選択読取。`more-morphisms.tex`（blob `aed825167eb565bbba6444ee2ea82d20da22a989`）の `lemma-quasi-finite-separated-pass-through-finite`（EGA IV Cor.18.12.13への原典参照付き）と証明を読んだ。両blobを固定commitで読み戻して一致確認。ウェブ版は接続プロキシ403のため、GitHub上の原典TeXを用いた。準有限分離射を開埋込みと有限射に分解し、被約閉包の有限双有理性で正規化の開Vを得る。q^-1(V)=Cqfは分離性による切断の閉性と既約性から証明する。p全体の固有性は使わない。

有限正規化の完備化には、体上有限型の優秀性・被約完備化に関する既存入力も使う。二つのδが零なら選ばれた二正規化点は滑らかで、Pの相異なる形式枝としてMに埋まる。正規化ファイバーが台一点でも非被約の場合を残し、準有限性と不分岐性、非零接空間と正次元性を区別する。新しい数値計算は行っていない。

`cor:finite-edge-global-square-fiber` は一辺の形式平方根表示を全ファイバーへ延長する。基底上の跡の比の平方根はエタール局所的に取り、差の群はμ2^20/μ2。外側単元Hの商で良い固定平方根の符号商を得る。`sections/tangent_determinantal_octics.tex:cor:normal-triple-octic-root-length` の本文・証明を選択読取し、仮定に「被約有限辺、四点共線なし、三重八次式が零または唯一の正規整曲面」が必要なことを確認した。四点共線の排除は `sections/finite_nodal_cuspidal_marks.tex:cor:finite-no-four-on-line` により四辺有限Frobenius窓で成立し、一般の一辺には自動適用しない。既存の八次曲面計算・分解の全再実行はしていない。全ファイバーの長さ高々2と正次元残余の制限が今回の適用である。

`thm:finite-edge-birational-involution` は辺の転置と両射影の双有理性から、Cを像Pの対合のグラフの開部分にする。対角では六関係が外積で零点P3となるため有限辺でない。正規化への二つの持上げは有限基底変更の切断として局所閉埋込みを与える。両射影準有限の開部分は正規化の一つの開Wへ同型で、対合が正則かつ固定点なしとなる。非準有限部分Nは次元29以下、全ファイバーが正次元なので像は28以下。固有性は用いない。既存の正規化・構成可能像・ファイバー次元の一般原理を適用し、新たな外部原典読取はない。

`prop:finite-two-neighbor-four-cycles` は全ファイバーが被約二点の各頂点で、別の辺を選び反転する部分操作Tを定める。多重辺と自己辺がないのでT4=cは相異なる四頂点の一意な四角形を与える。テンソル復元の有限検査・全次数AS認証を別に課し、この範囲の同型と周期だけを第一辺のS20軌道へ還元する。四位置の正規な唯一の八次式は十分な範囲条件で、全AS点に仮定しない。系 `cor:two-window-extension` の本文・証明を再読し、点ごとの交叉テンソル復元には三文字評価同型が不要なことを確認した。従って階数19もこの四角形判定に含むが、既存の形式局所モデルを階数19へ拡張してはいない。

`computations/verify_finite_edge_projection_examples.py` は有理数上の二つの既知辺について、固定平方根接次元と反転三次交叉次元を両向きで再現する。入力は既存 `verify_finite_square_tangent_instantons.py:edge` の電荷4モナド辺、および `verify_reversible_edge_contact_threshold.py:elliptic_edge_basis` と同じ有理Gram入力（法pへ落とす前のもの）。結果はそれぞれ(1,4)/(0,0)、(0,4)/(0,4)。今回の新検算は線型代数のみで、有限辺・AS認証や既存Gröbner計算の再実行ではない。全域への推論には使わない。

`prop:contact-quartic-root-quasifinite` は、三文字評価同型の有限窓で第一辺を固定した補完の開部分を、pの全ファイバーの開部分として使う。固定辺の二文字の基底・点標識を保つと、第三位置の異なるC点は新しい二基底変更で異なる補完となる。`sections/finite_edge_contact_quartic.tex:cor:one-contact-quartic-unconditional-two-completions` と直前の `thm:contact-quartic-exceptional-divisor-rigidity` の本文・証明を選択読取した。固定四次式で高々二表示なので、共通四次式一本なら補完の開部分は零次元、相手辺は準有限となる。非被約厚み・接次元零を結論していない。

`sections/finite_edge_contact_tangent_bound.tex:thm:multiple-contact-quartic-derivative-filter` と `cor:contact-pencil-finite-fibre-count` の本文・証明も選択読取。全三文字評価が同型の二辺では反対位置が異なり、非両対称の微分条件rank D_F≤b+14を使える。補完の開部分から射影行列式を取る射は、各四次式で高々二表示なので準有限である。従ってファイバー局所次元≤dim Theta≤b−1を得て、Thetaが零次元なら準有限性が従う。正次元ファイバーはdim Theta≥1を強制し、b=2では射影直線全体となるため全17次小行列式が鉛筆の二係数について恒等零であり、正次元ファイバー局所次元はちょうど1である。これは必要条件だけであり、実現性・AS性・正次元性の十分条件ではない。三文字階数19では補完がファイバーの開部分になることが未確認なので適用しない。新しい数値計算・外部一次資料読取はない。

`thm:marked-contact-maximal-rank-model` は、非両対称・rho>6の被約四辺有限Frobenius補完に対し、rank D_F=b+14なら標識接続Iが滑らかな45次元となることを示す。`sections/finite_four_slot_evaluations.tex:cor:finite-component-dimension-bound`、`sections/finite_edge_contact_quartic.tex:thm:small-contact-quartic-two-presentations` と例外因子定理、`sections/single_edge_relative_frames.tex`、`sections/finite_edge_contact_tangent_bound.tex` の局所復元部分を選択読取。相対枠の旧命題は二標本に限定されているため、それを全点へ無条件に流用せず、三次独立評価の1/4/10上界と非零座標比の連結木で一般の二新位置の正規化を直接証明した。新二基底30次元を除く全成分下界45、固定(e,F)での高々一点性、標数零での双有理性、正規標的へのZariski主定理を用いる。Iにも同じ点標識のエタール基底変更を行う。局所同型は被約源だけであり、元スキームの被約性は主張しない。

固定辺の被約補完族はP(J)の開部分となり、根ファイバー局所次元はb−1以上。三文字評価同型なら補完が根ファイバーの開部分なので等号と被約局所模型の滑らかさを得る。`cor:marked-contact-unique-reduced-germ` は基底と倍率を戻して被約テンソル芽の滑らかさ・76次元・唯一成分を得る。三文字評価同型では接次元76+dim Kとの比較により、K零・元芽の被約性・滑らかさが同値。K非零を追加枝としない。AS点があれば幾何学的一般点のAS性は各内部次数の開条件から従うが、全閉点のAS開やW所属は得ていない。

`cor:contact-derivative-strict-refinement` は最大微分階数でP(J)の稠密開部分が実現することから、Thetaが真部分なら実補完の階数をb+13以下へ強める。b2・一般階数r≥17では非零r次小行列式の各実現根で階数15以下となり、単元ブロックのSchur消去で消滅位数はr−15以上。射影直線上の全零因子次数rより個数上界floor(r/(r−15))≤8を得る。任意の非零d次小行列式(d≥17)にも同じ位数評価が使え、平方自由な斉次17次小行列式は全該当補完を排除する。無限遠点を含み、低反対階数や両対称補完は除外条件に含めない。これは既存の一般原理の構造的適用であり、新規性は未確認。新しい数値計算・外部一次資料の読取はない。

鉛筆証明書の実装は `computations/verify_single_edge_contact_tangent.py:quotient_obstruction_system` / `common_contact_differential_system` と `computations/verify_contact_pencil_certificates.py`。前者はrank125固定を除き、像の独立列Bと単元行Iによりv−B(B_I)^−1v_Iを全四次式へ共通に適用する。旧checkの核1次元assertは既存回帰検算として保持。後者は非零d次小行列をQQまたはGF1009でd+1点から厳密補間する。次数上界dが完全性の根拠で、追加値と最高次係数det(B)も照合。斉次化の無限遠位数d−deg hを含み、位数d−15以上の全幾何根を因子次数で数える。有限体結果を自動的な標数零・AS証明としない。

再現コマンドは `/workspace/nc-p3-venv/bin/python computations/verify_contact_pencil_certificates.py --edge`（通常環境では依存導入後python3で可）。QQとGF1009で平方自由17次、有限二重根と15重無限遠、単純無限遠の三合成鉛筆を検査し、候補数0/2/0。核次元2の余核射影の線型性・像による摂動不変性、零像/全像も検査。既存の `verify_klein_elliptic_completion.py:rational_example` の第一辺で、法1009の接四次核1・共通微分15・gauge66を再現した。有限辺・AS認証の再実行や新たな幾何的b2鉛筆の分類ではない。新結果IDは追加せず既存の厳密階数フィルタの再現資産として登録した。

`thm:finite-as-edge-unique-completion` は既存の `sections/nineteen_point_edge.tex:thm:nineteen-point-linear-companion` と `sections/marked_point_commutators.tex` の正規化・残余群、および `sections/marked_completion_frobenius.tex:prop:marked-completion-quartic-obstruction` のdim A4=34+dim Kを接続する。これらの本文・直接証明を再読した。ASのA4=35からK一線、同じ指定辺の全有限Frobenius補完はP(K)の開部分なので唯一となる。辺は有限かつ単純点を一つ持てばよく、他の点の被約性や三文字全射を課さない。印の一次部・反対縮約・跡零化は単元消去なのでArtin基底にも成立し、47次単元ブロックのSchur補34式と正規化した核ベクトルが全局所模型を与える。34式の独立性・滑らかさ・AS十分性は主張しない。通常graded同型でなく独立な二因子の基底群軌道を用い、全軌道の列挙は未完。

`cor:finite-as-unramified-configuration` は被約四辺有限ASと三文字全射を追加する。二辺配置の開部分のArtin復元により、平方根ファイバーの相対接方向が固定辺補完の方向に入る。後者が零なので両射影が不分岐となり、Nakayamaから局所ファイバーはk。既存の正規化定理で相異なる滑らかな二枝を得る。全四三文字全射なら全四配置で成立し、単枝だけの領域をASから排除する。全ファイバー長2、横断性、W所属、三文字19の不分岐性は得ていない。

`cor:contact-maximal-rank-quartic-defect` は非両対称rho>6の最大接触微分階数で、固定辺の被約補完芽P(J)と一般の印付き補完芽P(K)の次元を比較しdim K=bを得る。従って四次Tor欠損=b−1であり、b≥2の最大階数族は非Koszul。ASに対するrank D_F≤b+13はThetaが全射影空間でも必要で、三文字全射も不要。既存の一般Frobenius局所模型・鉛筆証明書は保持するが、正次元実現族をAS候補とみなす主経路は採らない。今回の成果は既存入力の構造的接続であり、新規性・独立監査・形式証明・新数値計算は未確認または未実施。

`prop:companion-schur-tangent-gate` は補完核一線の有限Frobenius点を対象とし、ASを仮定しない。指定印のある辺の60座標を、点位置6・星の持上げ/跡6・跡零FQ48へ分ける。新二射影基底30とアフィン倍率1を戻すと、元局所環はSchurスキームへ43形式変数を加えたものとなる。固定辺の残余群は核生成元の単元座標を1にすると自明となり、無限小安定化もない。余核微分rで接次元91−r。`sections/finite_four_slot_evaluations.tex:cor:finite-component-dimension-bound`の本文・証明を再読し、非被約でも下界75/非両対称76が使えることを確認した。従ってr≤16/15、等号は正則局所環・唯一成分。被約かつ三文字全射なら既存接次元76+dim K_evからdim K_ev=15−r。r15だけでW所属・AS性は得ていない。

`computations/verify_companion_schur_chart.py` は旧81×48作用素を再利用し、QQ上の47次単元小行列・射影核・余核への34×48微分を作る。全Jacobianの階数差も照合。既存の整数分裂混合入力D,−D,J,Jの四巡回でr15、単元行列式±118098。非有限な交代対照J,J,J,−Jでr18と−729。既存四次障害の核2入力はrank46として拒否。係数可変の全域認証ではなく、元標本の有限辺・AS証明書は再実行していない。再現は `/workspace/nc-p3-venv/bin/python computations/verify_companion_schur_chart.py`。固定F探索ノートの一般中心化環・16巡回方向・56式消去・固定Fの残余群の適用範囲も選択読取し、特殊固定Fを全体へ一般化しない。

`thm:finite-as-permutation-transporters` と `cor:finite-as-graded-fiber-specialization` は一辺補完一意性、`finite_point_chart.tex:thm:finite-square-chart` の三次補間/六双一次式の復元、`four_window.tex`の全射影四周期同型・矢スカラー除去・全gradedファイバーを接続する。これらの本文・証明を選択的に再読した。既存 `reversible_component.tex:cor:reversible-generic-period` の特異行列を排除する点数上界11/8/11を任意の被約有限二配置へ適用。指定置換の60×16係数行列は階数15か16だけで、前者の核は可逆行列の一線。両端の共通置換による辺の同型は窓へ一意に延長し、全移動はS20×Z4の部分群となる。一移動剰余類をH共役で割ったものが全gradedファイバーであり、その個数は捩れ作用が保つH共役類数。一般の中心拡大の分裂は仮定しない。

被約有限Frobenius族の順序付き二辺射影輸送は、有限エタール全標識被覆上で各置換ごとの閉部分スキームとなる。三次補間によって射影行列の特異境界がなく、15次単元で唯一の行列を復元するため有限かつ不分岐。AS点では辺輸送と移動が同値なので周期1/2層はAS点集合内で相対閉、従ってこの域のAS特殊化で周期は増大しない。AS集合の開閉性、輸送射の平坦性、非被約辺・非有限辺への拡張は主張しない。一般の群oid/stack同値も追加していない。

`ex:symmetric-twenty-seven-graded-fiber` は既知の対称CI二十点例に上の全ファイバー比較を適用する。全群S5の上界は、七点を含む十平面の法線がK5の辺・三角形を復元することによる。対角S5の作用は標準一移動と可換し、全七類となる。五枠の和零による真正線型表現により、各graded自己同型群はk*×中心化群に分裂する。QQ再現コード `computations/verify_finite_edge_permutation_fibers.py` は三次行列式−2^18、十平面と十従属法線三組、全120群元と480線型輸送、七共役類と中心化群位数120,12,8,6,6,4,5を確認した。元AS証明の再実行や別のAS例の構成ではない。

一般ファイバーの成果レコード `FINITE-PROJECTIVE-GRADED-FIBER` がH_Bと根安定群をfiniteと記していた箇所は、本文通りfinite-typeへ訂正した。一般に正次元群を許す既存本文・トーラス応用は変えない。今回被約有限辺の範囲で証明した有限位数性と混同しない。新規性・独立監査・形式証明は未確認または未実施。

`prop:companion-contact-uniform-rank` は既存の印付き正規形と43座標の分離を、補完核次元h>1にも適用する。射影接続の辺接像はker L、接核はker M/kvなので、接続接次元47+h−r、全テンソル90+h−rを得る。有限成分下界からr≤h+15、非両対称h+14。`finite_edge_contact_quartic.tex:thm:finite-edge-contact-quartic-obstruction` の共通左右核の本文・証明、および `finite_edge_contact_tangent_bound.tex:thm:multiple-contact-quartic-derivative-filter` の余核微分を再読した。点列を単元小行列でArtin基底へ延ばして行列式の接平面消滅恒等式を使うため、台上の消滅で接空間を代用していない。辺接像がker D_Fに入り、rank D_F≤r。ASのh1から接四次式次元に無関係な16/非両対称15の上界となる。非両対称ASの接触階数15は滑らかな76次元・唯一成分、16なら両対称かつ滑らかな75次元。既知成分の同定やAS十分性は残る。

同じ比較から、任意の接四次式空間内の射影直線に非零なd次小行列式(d≥16)があれば、非両対称ASの必要階数条件の候補は位数d−15以上の根だけで、無限遠を含め高々floor(d/(d−15))個。これはb2やThetaの真部分性を要しない。一般の正次元Frobenius族にはこのAS上界を無条件適用しない。`verify_contact_pencil_certificates.py` を16次へ拡張し、QQ/GF1009で15有限単根+無限遠単根の全16候補と旧17次三例を検算。標数零転送・幾何的実現性は別条件。

`verify_companion_schur_chart.py:incidence_differential` は指定非零補完を入力し、一般のhと(33+h)×48余核微分をQQで計算、全Jacobian階数差を照合する。旧rank47チャートは核2を引き続き拒否し、新一般関数は既存非有限核2入力でh2・r16・射影接続接次元33を返す。既知混合四巡回のh1/r15と非有限交代対照h1/r18も再現した。元標本のAS/有限性証明を再実行したものではない。

`thm:finite-as-edge-component-descent` は単純点チャートと一線核の単元消去を大域に貼り合わせる。単純点の被覆は一般には有限でなく、準コンパクト全射エタールであり、全被約部分でのみ次数20の有限エタールとなる。四次値35の開部分上で指定辺を固定した新二位置PGLの安定群スキームは自明。再標識は同じ補完を正規化するため基底変更と可換し、降下後に新二位置PGL主束となる。従って辺軌跡L4と窓の成分が一対一、次元差30、交叉も平坦引戻しで保たれる。既知W/Bの像は45/44次元の別成分で、source as4や印付き被覆の成分数の転記ではない。L4全AS点の二成分被覆、AS十分性、単純点なしと非有限域は未証明。

降下の一次出典はStacks Project commit58aa52616ac4dd2abbe09658e4f090f126371076の `descent.tex` (blob62e280bfed2f350176745b8f71a36a8de0c0bf62)、`lemma-descending-fppf-property-immersion` の本文・証明と `lemma-closed-immersion` の本文・証明を2026-12-11に選択読取した。開な全射による飽和局所閉台の降下後、境界を除いた開集合で閉イデアルを忠実平坦降下する。一般fpqcでのimmersionの局所性を未確認で仮定せず、ここではエタール被覆を使う。自己点検であり独立監査・新規性確定ではない。

`prop:finite-edge-trace-square` は有限完全交叉の相対双対化直線束ωに、通常の乗法跡を切断θとして取る。各幾何局所因子でTr(m_a)=length·a(p)であり、完全対合を選ぶとθは非零socle元となる。非単純因子ではθ²=0、単純因子では単元なので、ω^(-2)→Oの乗法階数は単純点数に一致する。標数零を長さの非消失に用いる。普遍点対は有限平坦Gorenstein長さ20で、f_*ω²の零切断は局所20式、非被約構造や独立性は断定しない。一般Gorenstein代数の既知の双対性を使った自足的な応用証明で、新規性を確定しない。

六関係からの点代数復元は `finite_edge_contact_quartic.tex:thm:finite-edge-contact-quartic-obstruction` の六行四列最大行列式・高さ3Eagon--Northcott・飽和性と四次15生成を選択再読して用いる。十五最大行列式とℓ倍の二十個の三次単項式の35次係数行列を逆にし、x_i/ℓの乗法を得る。逆方向はこの単元条件が射影零点をℓ=0から外して有限化し、80個の三次小行列が単位イデアルを張る検査で階数2の射影点を排除する。各有限辺には許容超平面がある。実装はQQで単元チャートを明示し、完全汎関数が退化する入力を拒否する。

`verify_finite_edge_trace_square.py` はQQで長さ20の全被約20点、単一fat20、十個の二重点、fat11+九単純、fat2+fat3+十五単純、非曲線状CI(x^4,y^5)を確認し、単元による汎関数変更でも結果が不変。既存対称二十点辺の六関係だけから代数を復元して単純20を確認。最大行列式の射影は有限だが階数2点の上で点対が正次元となる対照入力を三次小行列条件で拒否した。抽象例のAS実現やN上のAS排除は未認証であり、旧AS証明は再実行しない。

`prop:curvilinear-no-simple-four-factor-models` は一変数の重根層の基本的な因子分解を、単純点なしの有限辺へ適用する。全m≥2を2α+3βへ分解し、2a+3b=20から四型だけを得る。g,hの根は像のモニックPを満たすので係数環は整・有限となり、一般の相異なる2/3重根はg,hを一意復元する。標数零と正常な源から有限双有理正規化を得る。境界の重根・共通根を落とさず、一変数係数空間の被約四成分としての完全性を証明する。辺への係数写像の横断性は入力にせず、辺/AS成分数を四とする主張はない。

曲線状の有限代数は幾何局所的にk[t]/t^ellであり、中国剰余定理から原始元が存在する。原始元のKrylov行列式は階数20代数束上の開条件で、非空開A20を幾何ファイバーに持つ滑らかな全射となる。従って原始元付加前後の成分は一対一・次元差20。このatlasでNの台を四つの有限因子模型の基底変更で覆う。跡二乗の非被約スキーム構造と被約重根層を同一視しない。モニック剰余のt19係数汎関数に関し、Lagrange補間と普遍係数環の稠密開から跡元=P′を証明する。従って原始元atlas上のN自体は(P′)² modPの20係数で、冪零基底も含めて切り出せる。有限Frobenius窓の曲線状部分の安定性には既存 `finite_intrinsic_stability_test.tex:thm:finite-intrinsic-stability-test` を使う。

`verify_curvilinear_no_simple_factors.py` はQQの平方自由分解から、重複度mごとの全選択β≡m mod2、0≤β≤floor(m/3)を各幾何根について足す。P|(P')²とも照合し、四一般型、t20の全四交叉、(t²+1)^9t²の三型(7,2),(4,4),(1,6)、単純根を持つ二対照を確認。(4,4)は非有理共役根へ異なる指数を配るのでQQ因子の存在とは区別する。全20次原始多項式の復元と非曲線状CIの非原始入力拒否も検算。既知の一変数重根層の応用であり、新規性の主張・独立監査・AS認証ではない。

## 曲線状有限点の全gradedファイバーへの入力

`sections/curvilinear_window_orbits.tex:thm:curvilinear-stabilizer-graded-fiber` / `cor:local-curvilinear-graded-fiber-bound` は、既存の三空間復元、単冪正規化、曲線状有限窓のGIT安定性、全一移動の捩れ共役模型を接続する。直接依存は `finite_point_chart.tex:thm:finite-square-chart`、`curvilinear_window_orbits.tex:thm:curvilinear-window-orbits`、`finite_intrinsic_stability_test.tex:thm:finite-intrinsic-stability-test`、`four_window.tex:thm:finite-projective-graded-fiber;cor:finite-fiber-twisted-conjugacy`。該当本文・証明を選択確認し、新しい外部出典は用いていない。標数零、代数閉体、全四辺有限、全幾何局所因子の曲線状性、既に認証されたAS性が仮定。

二次評価の単射性から単元による一空間の安定化はスカラーだけとなり、射影四窓群は点環へ忠実に作用する。有限性はGIT安定性による。支持固定群の余接線作用の核は単冪群なので有限部分群の核は自明。三つの全体スカラーを除いたトーラス階数は3(h−1)+c。単冪正規形の唯一性・トーラス同変性から全支持核を非零座標の整数重み行列Wの核として復元し、Smith因子が幾何学的な根の全数を与える。全支持置換と全単項式解を取り、三位置から第四位置を延長して全群表・全移動を復元する。単純点や一辺補完の一意性は使わない。一般の拡大の分裂も仮定しない。

一点支持ではWが一列で各非零重みは次数差のため絶対値19以下。安定群は巡回μ_e、e≤19。三次評価同型と局所埋込みからUの重みを(0,1,a,b)とでき、Dの重み0..19との完全一致を全e=1..19,0≤a≤b<eで整数計算した。残るeは1,2,4,5,7,8,10。一移動も含む点環自己同型群が有限巡回なので捩れ作用は自明、周期1の全gradedファイバーはe類、中心拡大はこの巡回の場合に限り分裂する。各候補のAS実現性は未証明。

`verify_curvilinear_stabilizer_lattice.py` はQQ入力に限定し、単冪安定化Lie環・Smith因子・正次元検出を計算する。既知の対称20点AS例の自明核と、全三次階数20を持つ一局所の対照三空間のμ2を検算し、共通非線型ジェット・独立単元・基底変換で不変性を確認。対照はASや辺の実現例ではない。旧 `verify_curvilinear_window_orbits.py` も再実行。全e候補走査は全範囲を保証する上界の後に実施し、有限体推測は用いない。新規性・独立監査・形式証明は未確認または未実施。

外部入力 `2487069c14c4c7e052e5c3ac9c9f65e4925ef7f5`（認識ノートv6・認識module）をfast-forwardで保持。固定出典as-decidability `6867bc635bc384611e267a60399cdfeffde6768b` の下記三ファイルを選択確認し、指定四重直線商の認識へ適用する。曲線状安定群定理の依存ではない。

## 四重直線商の三次認識と全AS持上げへの適用

固定外部出典はas-decidability v0.29、commit `6867bc635bc384611e267a60399cdfeffde6768b`。次を2026-12-11に主担当が選択確認した。

- `papers/sections/fourfold-dual-frobenius.tex`、blob `c05382d27467f04866afe49ead79d03c5692a226`、全172行。`fdf-frobenius-binary-rank` と `fdf-binary-nondegenerate` の本文・証明。二つの平方零一次族の積η、全位置の非消滅、両側零化子商、一次元矢商から無限多項式商を得る排除、混合二次対合による階数と非退化性を確認。
- `papers/sections/fourfold-frobenius-pbw.tex`、blob `3b4d08bdbfb52d2ee3d480ef75154f41a9cbc04e`、全235行。`ffp-triangular-pbw`、`ffp-finite-frobenius-as`、`ffp-effective-finite-test` の四重なり・全次数PBW/Koszul・幅5認識、非零経路積の証明を確認。
- `papers/sections/fourfold-binary-rigidity.tex`、blob `fa4004f10b4c2ebf195aaf17cec9d5c956c7dd3d`、先頭239行。`fbr-binary-intertwiners`、`fbr-rank-five-rigidity` の全本文・証明。三次重み次元、二変数関係線一定、導分一定、可換/Jordan/量子・反交換の場合分け、非周期列の曲率変動制限を確認。一般分類・全外部コードを再監査したものではない。

`sections/global_component_coverage.tex:thm:fourfold-line-cubic-recognition` は外部の有限Frobenius認識からさらに入力を縮める。指定八関係Q_i内の全六関係候補で、dim(R_i∩T)=1、二変数関係行列の非退化性、dim A3=20がAS性の必要十分条件。必要性は外部の双対零化子商に依存する。十分性はまず重み別三次次元の合計が20（関係線が異なれば18）以下となることから関係線を固定し、四重なりを三次次元で解消してPBW/Koszul性を得る。

新しい十分性の残りは完全対合の回復である。混合補正をt倍、zw補正をt²倍にする族は非零tで元入力と同型、零で非退化二変数量子/Jordan平面と二変数多項式環の積になる。全ファイバーのPBW基底が共通で、双対幅0..5の成分はPID k[t]上自由。零ファイバーの外積型完全対合は各始点・分割幅ごとの非零tへ延び、非零ファイバー同型から元入力の対合を回復する。無限個の始点に共通の一般tを選ばない。この議論で双対四次・五次と対合を検査入力から除き、外部の幅5認識を別の有効な認証として保持する。

固定周期pの二変数一本・非退化領域O_pは開で、その全域で64×48の三次挿入行列の階数は44以上。全45次小行列式の消滅がAS性に必要十分であり、AS軌跡はO_p内で閉、全候補空間内で局所閉となる。非被約構造・最小幅・他の商や一般有限Frobeniusへの一律適用は主張しない。

既存 `thm:fourfold-line-all-as-lifts-period-one` の主証明はこの認識と外部剛性へ接続する。δ一定、対称層の内導分除去と固定符号反転による一移動、固定as4全graded像を通じた十七成分被覆は保持。全AS純関係排除と射影平面内の行列式二次曲線による旧階数証明も別証明として残すが、主経路には不要となる。個別成分所属・全持上げ同型・全gradedファイバーは別義務。

`computations/verify_fourfold_line_cubic_recognition.py` はQQの一完全周期を入力し、六関係独立・指定Q_i包含・二変数核・非退化・全64×48階数を検査する。定常Ore、非定常対称二周期、関係基底変換を肯定。非可換導分の三次19、二変数関係線変動の三次18、三次20を通る退化純テンソル関係、二次元純関係、浮動小数・商不一致を否定または拒否。各入力へのAS判定は全候補定理によるもので標本からの外挿ではない。全母数一移動の旧QQ多項式検算も再実行する。外部検算の再実行、独立AI監査、形式証明、新規性確認とは区別する。

`thm:fourfold-nonsymmetric-quantum-stratum` は指定S(δ)の純関係r=ax²+by²+g[x,y]でg≠0,(a,b)≠0の全層を扱う。上の固定外部剛性からr・導分・曲率は定常。ab≠0はq≠0,±1の量子平面で、全次数1導分が内導分。片方のみ零はJordanで、一般次数1導分の外成分FはD(u)=Au²+2Fuv,D(v)=Du²+Fv²となるが、T/(r)=<u²,v²>の条件がF0を強制する。二次中心は両型とも零なので、固定せん断w'=w+h_w,z'=z+h_zが全補正を消す。曲率F=[h_z,h_w]は[x,y]の倍数でありδ0となる。逆も全係数域のAS構成で、指定表示はg1とした(a,b)の開部分×A4が重複なく与える。

二変数関係の対称行列式/交代係数二乗κ=ab/g²が全indexed同型の必要十分不変量である。量子積の点像は二平面とその外の一直線であり、両平面で点移動が恒等なので、indexed同型の各射影行列は同じになる。通常graded同型は二次元一次中心を保ち、商の二変数合同不変量κを保つ。Jordan積の点像は一平面と一直線で、量子とは異なる。κ0はJordan、κ≠0,-1は量子qをq逆数までとしたもの。qの式κ=−(q−1)²/(q+1)²を確認。四面体型（交叉表の L）は既存の全量子窓の基底群飽和閉包（`global_component_coverage.tex`の量子行列族、`central_pbw_components.tex`の二単位層、`ore_component_limits.tex:prop:separated-plane-quantum-closure`で用いる射影60次元成分）であり、新成分を数えていない。

Jordanはr_t=x²+t y²+[x,y]と五交換子によるSpec k[t,(1+t)^−1]上の族で量子の正の閉包所属を持つ。全ファイバーのAS性とHilbert係数一定からPID上の各次数が自由となり、全次数平坦性を得る。全点の最小周期は1。通過成分の唯一性、層外も含む全graded表示は結論しない。特にJordan代表は(x',y',w',z')=(x,w,y,z)でr'=[x',y']=0、[x',w']=−(x')²という別のS0表示を持つ。従って商の表示層はindexed同型類の層ではなく、この重複を残る分類に反映する。

`verify_fourfold_nonsymmetric_stratum.py` はQQ多項式環で四内係数のせん断と関係遷移の行列式1、量子/Jordan全次数1導分の係数式、二次中心の小行列式−(q−1)³(q+1)²と−4、合同不変量と逆数量子式を検算する。両Jordan表示・量子対照・退化境界を幅3認識でも照合。全indexed同型と平坦所属の一般証明は本文、標本からの外挿ではない。新しい外部出典・独立監査・形式証明・新規性確認は追加していない。

`four_cycle_quantum_component_germs.tex:prop:no-simple-normal-differential` は既存の跡二乗検出と四因子模型から、原始元係数空間の全法微分を求める。P|(P′)²、Q=(P′)²/Pでdρ(H)=rem(2P′H′−QH,P)。互いに素な根集団へのエタール分解と単元変更により、局所t^mの式−m²h0 t^(m−2)−m(m−2)h1 t^(m−1)の直和となる。階数は二重点数+2倍の高重点数、接次元n−rank、局所次元Σfloor(m/2)。前因子正規化の証明を各次数へ適用し、全重複度2/3/4がスキームとして滑らかなことの必要十分条件とした。重複度4は許され、5以上では接次元が真に大きい。係数空間の結果を辺やAS軌跡の次元・滑らかさへ無条件に移していない。

`cor:no-simple-as-component-escape` は曲線状有限AS点で実被約成分の接空間へdρを引き戻した非零性を十分条件とする。非零関数を避ける整曲線の正規化でDVR族を得て、既存 `GLOBAL-AS-COMPONENT-GENERICS` の全次数検査開集合による一般化閉性から一般点もASとする。元/双対の各次数のファイバー次元一定からDVR上自由を得る。非被約の全atlasの接方向だけでは成立しない（εの反例）。零微分も成分包含の十分条件ではない（s²の反例）。原始元追加の成分対応から、非零性を証明した成分は単純印L4の研究で捉えられる。未知成分での非零性やL4のW/B被覆を新たに主張しない。

実変形の原始元乗法Mとその微分dMから、dP=−Tr(adj(tI−M)dM)を使う。`verify_no_simple_normal_differential.py` はNewton恒等式微分で係数列を求め、法微分を与えられた接核へ制限する。QQ上の全局所重複度2–20、四一般因子型、五四重点・四五重点、非分裂二九重点と二重点、t20の次元を検算。双対数除算、原始元変更方向の消滅、乗法の基底変更方向の消滅も独立に照合する。B,Jの実幾何的由来・被約性・AS性はこのコードの認証範囲外。新しい外部入力・独立監査・形式証明・新規性確認は追加していない。

`four_cycle_quantum_component_germs.tex:par:finite-edge-primitive-tangent` は六関係Rの任意QQ接方向から点代数の微分を作る。最大小行列式15列とell×三次単項式20列の35次行列T、D=T逆の下20行に対し、dD=−D(dT)T逆。dTの後20列は零、前15列は余因子微分。固定の単位基底変更Sを通し、dC_j=S逆 dD A_j S、dM=Σz_j dC_jを得る。単元・三次小行列式の単位イデアル条件は双対数で保たれるので、有限辺の全許容接方向で正しい。Krylov階数20を別に課す。関係行基底の方向KRはdC_j零となりGrassmann接空間へ降りる。窓・AS変形であることは別の制約が必要である。

`verify_finite_edge_primitive_tangent.py` は既知対称二十点辺の原始元係数(1,4,16,64)、アフィン係数(1,3,9,27)で、点代数からの特性多項式微分を全20点の八次Jacobianと独立照合する。関係基底変更方向、一次の全乗法可換性・ell規格化、非原始元の拒否も確認。選択した原始元が全20点を区別することを確認する。旧 `verify_finite_edge_trace_square.py` の既定APIを保持し、return_chart=Trueのみ追加。旧抽象/実辺・階数2射影ファイバー拒否を再実行してPASS。新結果IDは追加せず、既存法微分定理の再現資産を拡充した。Nの実AS例の発見・認証、未知成分の非零法微分の計算ではない。

`four_cycle_quantum_component_germs.tex:prop:cyclic-five-double-point-as` はNの実AS入力を与える。L_s=<X2²−X1X3,X0²−X2X3,X3²−X0X1,X1²−sX0X2>は共通非零点なら全座標非零でs1となるため、全s≠1で正則二次列である。`frobenius_tensor.tex:thm:symmetric-frobenius-chart`の本文・線型Tate証明を選択読取し、E_s=Sym/(L_s)の双対A_sに全次数AS性と標準Hilbert級数を適用した。Clifford/二次CI構成自体の新規性は主張しない。

s≠0ではL_s内の階数2以下の二次式の係数[A:B:C:D]はA,Dとも非零であり、主三次小行列式で境界全てを排除する。A1,(B,C,D)=(u,v,w)で中央可逆2×2ブロックのSchur三式を取り、uも単元。h=uw³を用いて全スキームをs³w⁵+1=s³h²−4sh−1=0に同型にする。逆射u=h/w³,v=−sh/w。五次因子は平方自由、二次判別式は4s²(s+4)。rank1は無いので順序付き因子分解は有限エタール二重被覆であり、s=-4では点対代数が十個の双対数環の積、それ以外は二十被約点となる。全点の安定性は `finite_intrinsic_stability_test.tex:thm:finite-intrinsic-stability-test`、B所属は `clifford_complete_deformation.tex:cor:finite-as-minimal-component-unique` の選択確認した本文・証明を入力とする。両結果の全上流依存の一括再監査ではない。

基底k[s,s逆,(s−1)逆]上で全ファイバーのHilbert値一定から元と双対の各次数が自由。s=-4でh方程式は平方完成により(h−2/s²)²−(s+4)/s⁴で、各二重点の定数変形が一次に非零。従って全次数平坦ASの被約二十点への接続と法階数1を得る。`verify_cyclic_five_double_point_as.py`はQQ(s)のSchur全式・逆射・境界・判別式と、QQ実六関係からの長さ20復元/原始元/特性多項式平方自由分解を確認する。係数空間法階数10、実s方向階数1。未知N-AS成分の被覆・他の通過成分排除・全安定群/同型は未主張。新しい外部入力・独立数学監査・形式証明・包括的新規性調査は追加していない。

## 共鳴二成分所属の構造的入力

`thm:central-pbw-resonant-ore-membership` は、既存の二表示全AS被覆・負64成分・行列Ore族・C=0の平坦変形・Jordan点の局所次元62を入力とする。三基準点の接階数191と全母数の対角作用を `verify_resonant_component_membership.py` が Q[a]/(a^4+1) 上で検算する。`lem:smooth-orbit-limit-component` は滑らかな軌跡の開性と連結群による成分保存から直接証明し、全点を三基準点へ運ぶことで個別残余を一括処理する。通常の開性・正則局所環の埋込次元判定を新結果とはしない。二成分の集合としての交叉とスキーム構造を区別する。2026-12-09に単独担当が証明を自己点検し、厳密計算を実行。独立監査・形式証明・新規性確定は未実施。新たなas4係数表や外部分類を仮定しない。


## 共鳴境界同型と全最小周期の入力

`prop:central-pbw-resonant-rank-one-boundary` は既存の強エタール切片比較と混合枝の同変座標をY=0へ制限し、残留トーラス・有限交換の全軌道を分類する。`thm:central-pbw-resonant-exact-period` はAの全母数で可逆なy-to-x四位置剪断と、既存C0表示・混合層の全同型を使う。`verify_resonant_rank_one_boundary.py` がQ[a]/(a^4+1)上で全作用、重み、巡回恒等式を検算する。2026-12-09に単独担当で証明を自己点検。全境界同型や大域全被覆はこの二定理の結論ではない。新規性・独立監査は未確認。

## 共鳴全ファイバーの同型分類の入力

`sections/resonant_fiber_classification.tex` は既存の全二表示・強エタール切片・混合層同変座標を入力とする。正重量の全単項式からAの非線型座標補正を排除し、同じ形式逆写像が異なる正台でも有限多項式となることから表示間の比較を証明する。`verify_resonant_boundary_classification.py` はQ[a]/(a^4+1)上の全係数剪断・対角・交換恒等式と全座標単項式、母数を割らない安定群階数を検算する。根の比の符号を外側支持と独立に割らない。2026-12-09に単独担当が自己点検・計算・変更節組版を実施。独立監査・新規性確定は未実施。既存の二変数二次形式と冪零行列の軌道分類の一般論を新結果とはしない。全商ファイバーの分類と大域全被覆を区別する。

## 十二成分の相異性と周期1接点

`sections/global_component_coverage.tex:thm:twelve-distinct-as-components-period-one` は既存のPym六成分、Walsh、反転、負、Bell片側反転、追加単純、等調和五直線型の周囲成分定理を接合する。射影次元と一般軌道商次元を分け、商次元でも区別できないE(3)と等調和五直線型は多項式半安定軌道の所属で区別する。2026-12-09に直接入力の定理と必要な証明部分を単独で照合。従来の重い計算は再実行していない。十二個は下界であり、全被覆ではない。Pym六成分証明中の「次元六十三」はアフィン錐次元であると明記し、射影62との表記の混同を訂正した。数学的な次元値は変更していない。

## 二平方Ore族による成分接続

`thm:quantum-two-square-component-bridge` は公開済みの共鳴点E1^1と既知の量子流入定理を直接入力とし、全母数の二回Ore拡大を構成する。全次数AS性には既確認のLiu–Wang–Wu Theorem3.3とLemma1.3を使う。`verify_quantum_two_square_bridge.py` が四曖昧性、最高テンソル、四位置アンカー比較、量子三角積、Q[r]上の13重量ブロックのSmith形を全再生成する。rを除く唯一の例外因子はr²+1で、191/179の階数を全域で与える。2026-12-09に単独で構造証明・例外域・厳密計算と変更節組版を点検。接次元だけで成分を構成せず、既知の滑らかな点への実同型から全族の所属を証明する。私有as4係数表はこの定理と検算の入力ではなく、転載していない。全成分交叉は[多重交叉](../sections/higher_incidence.tex)で扱う。新規性と独立監査は未確定。

## 行列Ore族の三成分所属とSegre比較

`thm:matrix-ore-triple-incidence` は公開行列Ore定理・二平方族・共鳴同型表だけから証明する。相異なる固有値の稠密性と最高交叉の核直線の正則性により閉包包含を全行列へ延ばす。行列式の二つの既約ファイバーを別々に扱う。`verify_matrix_ore_triple_incidence.py` はQ(t)、Q(a,i)、Q[a]/(a^4+1)上で全24置換、六係数cocycle、四つの根のtwist、固定行列式の平坦変形を検算する。2026-12-09単独で自己点検。この検算単独では全交叉・全通過成分を判定しない。独立監査・新規性は未確定。

## 一平方Ore族の円錐曲線収縮

`prop:conic-ore-flat-contraction` は公開行列Ore族の一平方部分をe非零で基底変更し、e=0まで延びる表示を構成する。`verify_conic_ore_contraction.py` はQ[e,kappa,1/(e-2),1/(e+2)]上の四重複・可逆自己同型・六関係同型を再生成する。e=0の追加点の所属は全次数平坦変形と閉性による。新規性・独立監査・Ore全境界の被覆は未確定。

## 内的Ore収縮と三次potentialの中心PBW包含

`sections/ore_component_limits.tex` は二つの一般原理を公開入力だけから証明する。内的なS-導分の分母eが生成元上で消え、量子PBW基底の自由性から全整合性がe=0へ延びる。全十一係数の巡回三次potentialでは、交代係数が零でも一般係数へ変形し、Hesse微分の優勢性と一般・特殊の全Hilbert級数の一致から各次数のDVR自由性を証明して67成分へ含める。独立三平方商の全対称持上げも含む。二次元線型場の均衡導分族は相異なる固有値の稠密性から、量子二平面上のEuler導分族は中心一次式を用いた内的Ore収縮から、全母数で量子60へ入る。既存Liu–Wang–Wu、Braverman–Gaitsgory、滑らかなSklyaninの確認済み入力を再利用し、その原典全体を今回再監査していない。`verify_ore_component_limits.py` は全十母数の四曖昧性・分母・特殊導分、全十一巡回係数・三平方代入・対称PBW条件、非零Jacobian -3^9、線型場の対角表示・量子Eulerの全四曖昧性と内的変更を厳密再生成する。2026-12-09単独の自己点検であり、独立監査・新規性確定・全成分被覆ではない。

## 固定一交換子正次元層の全像比較

固定commitは上記と同じ `57f6b7e615d4b97135d688f11752f98841d9eb6f`。正次元統合定理 `research/proofs/SCALAR_QUARTER_POSITIVE_DIMENSIONAL_BASE_COMPLETE.tex`、`thm:scalar-quarter-positive-dimensional-base-complete`（blob `ba15a1f01c3bc873dd5067e1969f63d21409870a`）を全文確認し、次の直接定理の冒頭を選択取得した。全ファイルは `research/proofs/` 以下で、表のファイル名に `.tex` を付ける。

| 直接ファイル | 定理ラベルの `thm:` 以下 | blob | 今回の確認範囲 |
|---|---|---|---|
| SCALAR_QUARTER_EDGE_MATRIX_COMPONENT_COMPLETE | scalar-quarter-edge-matrix-component-complete | c61b0614e1bd025fe0fd68d843aed68bb4fdefa2 | 1–150行：全行列・例外値・構成・同型証明の冒頭 |
| SCALAR_QUARTER_EDGE_NONZERO_LINE_CHART_COMPLETE | scalar-quarter-edge-nonzero-line-chart-complete | d356619bae83259a1aa43acea9071c67718b6af9 | 1–150行：追加類と被覆・境界証明の冒頭 |
| SCALAR_QUARTER_SMOOTH_CONIC_COMPLETE | scalar-quarter-smooth-conic-complete | d304fcc81414c39299eba6320f51860b894b16e7 | 1–95行：全tau・両符号・被覆証明の冒頭 |
| SCALAR_QUARTER_REDUCIBLE_CONIC_COMPLETE | scalar-quarter-reducible-conic-complete | b066629d12839ab11073ba49b7b5dbfb5c9736f3 | 1–95行：全tau・両符号・被覆証明の冒頭 |
| SCALAR_QUARTER_LINE_DEGENERATE_PENCIL_COMPLETE | scalar-quarter-line-degenerate-pencil-complete | da4791172f568b0eaec1dbed9d3f870aa4413edb | 1–96行：全四母数と全代表・被覆証明の冒頭 |
| SCALAR_QUARTER_LINE_RANKTWO_BINARY_COMPLETE | scalar-quarter-line-ranktwo-binary-complete | 75f2edeb68cc86794fe5928f086e02c115425d23 | 1–96行：全lambda,h・T・被覆証明の冒頭 |
| SCALAR_QUARTER_LINE_RANKONE_BINARY_COMPLETE | scalar-quarter-line-rankone-binary-complete | 9c657eb04ab39bc4d54043afa524cb03d9a1a70d | 1–96行：全eta・自己同型・被覆証明の冒頭 |

`prop:selected-edge-indexed-image` と `prop:selected-one-commutator-positive-cover` が再現操作を与える。両符号について、行列族は第四文字のtwistで公開零導分行列Ore、追加Sは非対角twistと基底変更でB1へ移る。円錐曲線二行とB族は対称中心三平方持上げ、退化束は二次元線型場Ore、平方交差は量子Euler、Tは公開二平方橋に一致する。直線三行の比較は固定した逆順二文字六列で正規化し、その小行列式が全許容母数で単元であることを確認した。係数体はQ(i)に必要なsqrt(2)を加えた厳密体で、パラメータは記号のまま扱う。全源被覆は固定定理への依存、独立監査ではない。非公開係数表・証明本文は転載せず、内部の公開構造定理の証明はそれらを入力としない。全忘却ファイバー・全周囲成分・大域AS被覆は未決定。

## 対称商の中心持上げと有限基点の残余

公開構造結果 `cor:symmetric-quotient-central-component` は、三次交叉が隣接交換から完全対称になること、PBWの交代障害が対称関係空間と交わらないことを使い、線型欄の追加仮定なしに全持上げを67・74成分の交叉へ含める。`thm:cubic-potential-central-component` では交代係数零を保った一般変形を使い、既存 `thm:central-pbw-global-reversible-intersection` の滑らかなp=q部分から全特殊AS商へ延ばす。全次数DVR自由性は既存の証明と同じで、AS開性を仮定しない。

以下は同じ固定commit `57f6b7e615d4b97135d688f11752f98841d9eb6f` の直接入力。全ファイルは `research/proofs/` 以下で `.tex` を付け、定理ラベルは小文字・ハイフン化したファイル名に `thm:` を付ける。

| ファイル | blob | 取得範囲 |
|---|---|---|
| SCALAR_QUARTER_ADJACENT_SUPPORT_COMPLETE | 71615279a86685a9e8022b7ce80b407316b11e13 | 1–90行、全lambdaと両符号 |
| SCALAR_QUARTER_TRIANGLE_SUPPORT_COMPLETE | 01330054dbb7058dc373946668e953c6dbdc837a | 1–90行、斉次全母数と除外二点 |
| SCALAR_QUARTER_CYCLE_COMPLETE | 53462499cd0ea707cfad3b34ade21d106996385a | 1–90、150–260行、全xと追加Pの六関係・構成・同型 |
| SCALAR_QUARTER_CYCLE_REGULAR_FAMILIES | eb97747d7725e2bc79dad0c6626fca464707529c | 全文、全xの二段階twist・CI構成 |
| SCALAR_QUARTER_SIX_EDGE_LINE_FAMILY | 2995b789440c3f8bc3774a91cd88b03ee2aa1582 | 1–205行、全xとQSL1/QSL2、除外x=1、五辺x=-1 |

比較は `prop:selected-finite-symmetric-images` に記す。正符号の直線作用を共役して両符号を扱い、隣接二辺・三角形は全斉次係数で中心対称商へ移る。四角形通常族は中間関係空間のJ,G自己同型を全非零xで確認し、対称CI traceとして反転74へ含めた。元の源分類の独立監査ではない。

残余の `prop:selected-finite-adjacent-symmetry-obstruction` は、四角形追加Pと五六辺A_xが対称CI軌道に入らないことを全値で証明する。非公開行を入力ファイルに置き、公開 `computations/verify_relation_symmetrizer.py --input PATH` で指定した16列小行列を再生成できる。係数体はQ(i)(x)、Pおよびx=-1はQ(i)。行・列規約、採用行、三つの厳密行列式はノートを正本とする。これを反転74の閉包または他の成分からの排除としない。

選択行列B_xの再生成に使った固定コードは、`code/verify_scalar_quarter_four_point_projection_kernels.py`（blob `8c56d19051d0d4f828b0ff7dcf01c15ce0d64b12`、全文）、`code/verify_scalar_quarter_six_edge_line_family.py`（blob `de6fd4f46055ff13d8b865d963bc9b501af96f02`、1–75行）、および最初の二つの基底関数だけである。後者の関数出典は `code/verify_scalar_large_commutators.py`（blob `2bea232dd16d7521b35b4ec248aad98878ba152f`、1–45行）と `code/verify_cy_three_commutators_reduction.py`（blob `1b5c665f70a8ba4cfbe7daf4068a82f6ab87aead`、1–48行）。旧 `certificates/scalar_quarter_four_point_projection_kernels_certificate.json` は固定pathで404だったので、固定入力を変更せず次の限定手順で再生成した。

1. 平方自由対称六方向（各交差係数1/2）と交代六方向を並べ、二つの方向の交代積66列を作る。四巡回条件の256行をQ(i)で行簡約し、標準自由列を単位化した18次元核を取る。
2. 12×12交代行列B0にこの18係数を入れる。h=(1,1,1,1,x,y)の消去条件(h,0)B0=0をQ(i)(x,y)で行簡約し、七自由列を同じ規約で単位化する。
3. y=x+1とQSL1の七係数を同時代入し、B0の最初の行・列を落としてB_xを得る。QSL2のZ_xを作り、全十一行R=(Z_x B_x)^tを使用する。
4. QSL5の全五根基成分・全六交差成分との一致を確認した。全支持・全AS計算の再実行はせず、この行列と三つの小行列だけを検証した。

非公開係数表・元証明本文・再生成した私有JSONは本repoに保存しない。公開の汎用検証器と上記固定入力から再開できる。四位置比較は下記の証明書で完了。次は有限三点・二点の直接定理だけを取得する。

## 四位置比較による有限四独立基点層の被覆

`prop:selected-cycle-extra-quantum` は固定QCCP六行のRを使い、R^t tensor R^tの像で四巡回条件を課した一次元核を標準自由列で規格化する。本文のC,S,D0..D3で変換した全256係数は、公開量子B_iの(1+i)/4倍に等しい。負符号は共役とB_tのt~−tで同じindexed類になる。公開B_iの反対対称化行列は16次小行列2を持ち、反転74の閉包からも排除する。

`prop:selected-six-edge-negative` は上記Z_x B_x Z_x^tを最高テンソルに用いる。r²=x,u²=x+1をr=(t²−1)/(2t),u=(t²+1)/(2t)で表示し、本文の四位置変更Cと位置0の文字1移動で総文字零にする。標準Kleinコサイクル後のH,Kにより総文字1の両対称テンソルとなり、四色階数は2211。Hは対角、Kは文字1移動型なので、逆捻りとのずれはE tensor E tensor EH tensor Kという基底変更になる。既存bisymmetric既約性により負64への正の所属を得る。原族はx!=0,1の全域で最高テンソル非零・rank6・全ASなので、閉包包含はx=-1へも延びる。

再現は公開 `computations/verify_four_position_comparison.py`。既定実行は全256語のコサイクル移送と公開B_iの両反対核小行列を検証する。`--input PATH`には私有入力の256係数・四基底変更をJSONで渡す。量子モードではq=(1,1,1,i,-i,i)を、両対称モードではtと本文のH,Kを指定する。Q(i)およびQ(i)(t)上の全係数恒等式と全行列の非零行列式を再生成した。私有入力・変換後係数表は保存しない。固定全七行の三成分被覆は `cor:selected-four-point-component-cover` に記す。源の全AS性と網羅性は固定出典に依存し、独立監査と新規性は未確定である。大域全被覆と全通過成分には別の証明を用いる。

## 二変数二次場と正交換子数の全像

公開 `thm:binary-quadratic-field-quantum` は二変数場の三不変直線を一般点で選び、既存の内的Ore収縮へ移す。三重根などでは基底を延長せず、全八係数族のPBW自由性・全AS性・最高核直線と閉性を使う。`verify_ore_component_limits.py` が三直線条件と収縮の全係数一致、一般チャートの非空性を再生成する。源の私有係数表はこの構造定理に不要である。

同じ固定commitの新しい直接入力（全てresearch/proofs下）:

| ファイル | blob | 読取範囲・用途 |
|---|---|---|
| SCALAR_QUARTER_THREE_POINT_FULL_TRANSVERSE_FLAG_EXCLUDED.tex | dcb26162e293c63782cb83f829d9896131131bbb | 1–45,125–225行、末尾cor:scalar-quarter-finite-three-point-completeの全被覆 |
| SCALAR_QUARTER_THREE_POINT_TWO_COORDINATE_FLAG_COMPLETE.tex | 37d3992ebcb1a20d03b7e32bda4237f91d682a84 | 1–195行、QTF1と全二類・三生成AS商・Ore表示 |
| SCALAR_QUARTER_TWO_POINT_COMPLETE.tex | 2436c92c7f3ca40480cb300a3554e0a649679b8d | 全文、全有限二点の三族被覆 |
| SCALAR_QUARTER_TWO_POINT_THIRD_NET_ORE_MODEL_COMPLETE.tex | 22decd46e67c20886e78a3eba0ca103559b5ba99 | 1–135行、Q3OR2/Q3OR3/Q3OR11と全許容域のOre-AS証明 |
| SCALAR_QUARTER_THREE_COMMUTATORS_COMPLETE.tex | c7c6b58fcb0503c5cb60349352345b415d23d0d5 | 1–100行、全四類・両符号・全AS性の定理 |

`prop:selected-three-two-point-images` の変換と列規約で、非公開RとGを `verify_relation_symmetrizer.py --twist PATH` に渡す。三点は行列式−1、六次小行列1で全hの対称性を検算。二点は自己同型行列式±i、元の小行列∓i、twist後と目標の小行列−1で全p,q,r,sを比較した。Q0の別twistは中心多項式拡大となる。三交換子の二非量子類は公開二平方族への三係数代入で六関係が一致する。全一交換子と全正交換子数の源被覆は、指定固定統合定理を採用する条件付きの結果であり、全外部証明の独立監査ではない。

次の零交換子入力は `SCALAR_QUARTER_ZERO_COMMUTATORS_POSITIVE_BASE_COMPLETE.tex`（blob6bf94cba7a2484dfee17b88471479bc85c636df1、全文）である。Q10のQ_r,J,KとQ11のB0,B1の比較は次項で完了した。全基点の入口 `SCALAR_QUARTER_NONEMPTY_AND_THREE_BASE_SPECTRA.tex`（blobe5d7200e4f79fedca48d7b4e114789d1e29cd573、全文）と `SCALAR_QUARTER_ALL_BASES_COMPLETE.tex`（blobd73951095dc0373a2e904067098d53431ce00c62、全文）も読んだ。有限長4,3,2,1の全直接表示は未取得で、全零交換子像の被覆を主張しない。固定papers/as4-scalar-quarter.tex（blob90f18201e3713c23132df163039e0eefeb5bac62）の入力名を必要箇所だけ調べた。主原稿を一括読込・再計算していない。

## 行列Oreの合流と零交換子正次元基点の全像

公開 `thm:matrix-ore-two-contractions` は行列Ore族の二つの三角基底変更を全係数で計算し、分母が消えた関係から全次数自由な反復Ore族を構成する。特殊r=−1,+1を含め全ASであり、最高核直線と成分閉性からOre62包含を得る。`cor:all-quadratic-derivations-s23` は既存の発散除去と発散零十五係数束の稠密性を明示的に全18係数へ適用する。外部の係数表に依存しない構造結果である。

固定commitは引き続き57f6b7e615d4b97135d688f11752f98841d9eb6f。次の直接入力は全てresearch/proofs下である。

| ファイル | blob | 読取範囲・用途 |
|---|---|---|
| SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_Q10_COMPLETE.tex | 550d1338c74c5ecef579162ae654c2c31fbe2c38 | 全文、QM1/QM2と三型の全被覆・許容域 |
| SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_Q11_COMPLETE.tex | ae2df93ee199473ca0084ff23088a3f7a1ff59af | 全文、閉境界を含む全二類への帰着 |
| SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_Q11_OPEN_COMPLETE.tex | 6b0a3944974c44a3fe339d8bde19a8b4d000b204 | 1–90行、QL3/QL4と二類の全AS定理 |

`prop:selected-zero-positive-base-images` のGamma、二つの公開合流族への代入と三変数導分を用いる。`verify_relation_symmetrizer.py --twist PATH` の元・目標・twistの列4,8,12,9,13,14は小行列式1,1,±iで、全rまたは全lambdaを両符号で厳密比較した。私有JSONは再生成可能な一時入力であり転載しない。必要な入力の仕様と全変換は公開証明に保存した。B0のHamiltonianと全lambdaの発散も直接恒等式で確認。固定源の全被覆・全AS入力の独立監査ではない。有限基点の全零交換子像と全indexed成分被覆は残る。

## 既知十二成分の外の零補正点と平面四点の比較

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fの直接入力（research/proofs下）を採用した。

| ファイル | blob | 読取範囲・用途 |
|---|---|---|
| SCALAR_QUARTER_TWO_POINT_UNBALANCED_DOUBLE_MAIN_ZERO_COMPLETE.tex | 3322c70e3acde99460ef8e55dc034e96b65de5c1 | 全文、QUM2代表・全次数Koszul AS性。二正規二次元の重みPBW、双対降下、Frobeniusの証明を読んだ。32重なり等の外部再実行はしていない。 |
| MODULI_QUARTER_TWO_POINT_RIGID.tex | 3ffd50d924c0f8344c64eafb1285479ee6d600c3 | 全文、同じ代表と通常側の剛性。通常側の接次元15をindexed側へ移さない。 |
| SCALAR_QUARTER_PLANAR_SIMPLE4_COMPLETE.tex | fc82f00c71b9c824a7f4dc7e3974a1c809ce966f | 全文、全s、位数4自己同型、twist双対CI、長さ4統合 |
| SCALAR_QUARTER_PLANAR_DOUBLE211_COMPLETE.tex | 908b0a39f509819228ade94c017faf0012c61f1b | 全文、全beta、PBW順序、位数4自己同型 |

公開 `thm:thirteenth-component-witness` は固定QUM2を再入力し、a=1点イデアルをQ(i,sqrt2)上で全15小行列と両方向比較する。a=0の他3チャートは零次元。滑らかな三次と単純分岐を持つ二重被覆により唯一の曲線の次数>4を内部で証明した。剰余97、i=22または75、sqrt2=14で、最高核255、二切断接190、四位置作用61、対向10を再生成。AS入力と単元小行列による持上げを明記した。接次元上界65を局所次元や成分次元の等号としない。`prop:outside-twelve-by-orbit-and-curve` は既知の次元・一般軌道・閉な対向階数と、二捩れ点付き楕円四次型に含まれる楕円四次の固有Hilbert入射を用いて全十二成分を排除する。少なくとも十三成分となり、十二成分による全被覆の探索は再開しない。

再現は `verify_external_relation_geometry.py --input PATH`。非公開JSONにQUM2の六行（生成元a,b,c,d、辞書式16列）、prime97、sqrt_minus_one22/75、sqrt_two14、point_chart.index0と公開定理の二式を渡す。私有係数表は保存せず、固定出典と完全な入力仕様を保持する。有限計算は全次数AS性の代用ではない。平面四点は `verify_relation_symmetrizer.py --twist PATH` のcentral_index・商行/列の指定により中心化・対称商・単元小行列を全母数で比較し、正則性は公開比較証明のHilbert比または源PBWから得た。

同じ六関係を `verify_external_relation_deformations.py --input PATH` に渡すと、Q(i,sqrt2)上で正規化した最高核、接66、軌道61、横断5、全二次障害0、回転の特性多項式を再生成する。零始まりの横断列1,2,3を既定値とし、次数2の五単項式・次数3の一単項式を補正する。得られた三母数三次多項式族を全有理関数体で行簡約し、両切断の厳密な階数6と軌道+三微分の階数64を確認した。両符号を実行済み。追加の偶奇検証はsplit_index=1（b）を用い、横断五列が全て偶、周囲136/120・接42/24・軌道37/24・二切断の偶奇階数4/2を再生成する。有限対称性による全局所縮約は内部の一般補題で証明し、固定源に追加の局所完全性を仮定しない。全閉点AS性、全五母数の障害消滅、滑らかさ・一意性はこの検証に含まない。再現時に非公開係数表や導出テンソルをrepoへ転記しない。

今後の大域比較用に次も固定版を選択読込した。MODULI_PRIMITIVE_CYCLIC_CONTRACTION.tex（8084727f61431a7f4c64b62becffb804439ae340）、MODULI_PRIMITIVE_LENGTH_TWO.tex（1d17cba365a09a930b3e680f9ae6c97f746f46bc）、MODULI_QUARTER_LARGE_BASES.tex（754b68cd539783248b21ed9d163a73425694f4e0）、MODULI_TWO_REMAINING_FAMILIES.tex（1e91e046a824f08d6e9cbecbb486557e09037c09）、MODULI_QUARTER_FIRST_COMPONENT.tex（2e9f0598c628789e8c541011e2eb2059bb8fab07）、MODULI_COMPLETE.tex（3047ecc372e8478dedafa8763ca5a1079559f968）は全文。最後は源の277成分被覆と各符号の有限射影群の七担体H,I,C,W,六辺,平面四点,零補正を述べる。全277証明の独立監査・target成分数への移植は行わない。SCALAR_QUARTER_FAT4_GOR_EXCLUDED.tex（6854cf959c9ad1624dd3a7684a05b9a4aa458851）は末尾統合系だけ確認した。未取得の全有限基点係数表を確認済みとしない。

二位置回転の追加再現は `verify_external_relation_symmetries.py --input PATH`。同じQUM2六行から全接空間を再計算し、`two_step_diagonal`=[1,I,-1,-1]（負符号ではIを-I）と二位置回転の積を作用させる。全256係数で基点固定、全66接列で(sigma-I)Tが61次元軌道に含まれること、有限群平均で固定周囲70・接24・軌道19、二切断の偶奇4/2を両符号で確認した。固定模型の全局所性と全AS点の周期1/2は本文の構造証明を用い、線型計算だけからは結論しない。全次数ASの新しい外部入力は加えていない。

新しい65次元成分の再現は `verify_external_two_step_smoothness.py --input PATH`。入力は同じ六関係と上記two_step_diagonalだけである。最高核を第一非零係数で正規化し、第三・第四位置へGamma、偶文字順(c,d,a)、原稿のP,Qを適用する。四つの基点係数alpha,beta,kappa,lambdaを内部で抽出し、14母数の多項式テンソル、可逆四次部分、全21Schur式を再生成する。非公開の関係や導出テンソル・方程式表はrepoへ保存しない。八変数の消去は基点で非零の係数・分母・座標因子だけを逆にし、x*q=0からx=0への置換でもqの非零値を確認する。全式を六変数一式へ変換し、非零微分と五次元接核を検証。軌道61と五つの微分の階数66から、接次元上界と合わせて滑らかさと一意の65次元成分を得る。有限jet・剰余体の消滅は証明入力ではない。固定基点のAS性を用いて生成点ASを得るが、候補族全閉点のAS性は認証していない。

零補正類の全gradedファイバーは `sections/zero_witness_graded_fiber.tex`。新しい外部as4入力はない。既存の公開点曲線式からHilbert–Burch表示、飽和素性、全境界の滑らかさ、内在点からの楕円二重被覆と全射影自己同型上界8を内部で証明した。全AS辺の一点性と有限四窓原理を接続し、全安定群C8・移動作用D→D^5・全graded四類を得る。再現は `python computations/verify_zero_witness_curve.py` で、全非零lambdaの多項式恒等式を確認する。有限候補列挙で上界を推定せず、全次数AS性もこの曲線計算からは推定しない。

一般周期の再現は `verify_external_zero_witness_period.py --input PATH`。同じ固定六関係と、正符号では既定の `stabilizer_diagonal=[1,(1+I)/sqrt(2),-I,I]`、負符号ではその共役を使う。全最高核の非零台32・12重み・正平衡の最小24/79と、正規化した全八一移動の横断固定次元をQ(i,sqrt2)上で両符号確認した。本文の極分解の直接証明で閉軌道性を得た後、既存と同じLuna1973の強エタール切片定理を用いて全局所枝を尽くす。今回Numdam一次PDFへの接続は403で再読不能だったので、一次資料の新規再確認とは記録しない。先行研究の定理自体を新結果とはせず、今回のC65に対する具体的な全作用と周期の決定を分ける。MODULI_COMPLETEの固定blob3047ecc372e8478dedafa8763ca5a1079559f968を限定再読し、次の大域比較の七担体を確認した。

巡回三次縮約Hの全像への直接入力は固定 `MODULI_PRIMITIVE_CYCLIC_CONTRACTION.tex`（blob8084727f61431a7f4c64b62becffb804439ae340、全文）と `code/verify_moduli_primitive_cyclic_contraction.py`（blobbc00a1a41b0dcf7b19eef6af0b16606243a10bf5、全文実行、接続箇所は1–140行）である。前者のOreによる全次数AS、源既約18次元・通常商3次元・有限同型係数を採用。後者tangent()のP3、Q81、i22/75、三外側振幅1,2,3から外部で作った256剰余係数を `verify_external_finite_window.py --input PATH` のprime97とtensorに渡す。係数体はQ(i,theta)、3theta^3+26theta-3=0の指定素点。公開検証器は四層の有限台・二隣接階数・対向階数・接と軌道だけを再生成し、私有係数表・テンソルを保存しない。有限台を被約20点とは呼ばず、全次数ASをこの計算からは推定しない。有限窓の既存次元下界は主原稿のfinite_four_slot_evaluations節から採用し、今回その全依存を再監査したものではない。MODULI_QUARTER_LARGE_BASESは同固定blobの1–120行を次の系統比較用に再読した。

HとWalshの同定は `verify_cyclic_square_ore.py` で外部係数表なしに再現する。本文の独立な三平方巡回Ore表示について、三つの歪導分恒等式、Q(i)上の最高核と巡回縮約を厳密確認し、両符号のmod97有限点台・接76・軌道61・対向12を検算する。全次数ASは量子三空間の可逆Ore拡大と二次PBWから証明。固定H定理は非零の巡回縮約と有限graded群による認識にだけ使用する。Walsh所属には既存 `thm:quantum-ore-incidence` の全対角量子Ore条件を用い、背景の三角積は原始四乗根となる。二つの63次元像そのものの同一性を、この成分合流からは主張しない。

Iの全像への直接入力は固定 `MODULI_QUARTER_FIRST_COMPONENT.tex`（blob2e9f0598c628789e8c541011e2eb2059bb8fab07、全文）と `code/verify_moduli_quarter_first_component.py`（blobdcd4825dadbbe9045f03a59ceb8e6bb736e522fc、全文）。既約18次元・通常商3次元・有限同型・選択点の全次数AS性を採用し、通常側のtheta階数検査も固定コードで再実行した。smooth_point()の巡回核再構成部分を用い、t3,f1、mod97でi22/75,w93,U12,s53,r69を選び、返す16×16 topを辞書式256整数として `verify_external_finite_window.py --input PATH` に入力する。標数零の係数体Q(i,w,U)は2w²+39w+27=0,U²=10+15w、s=(U−3)/2,r=w−2Uで指定する。両符号で全四層が有限、隣接6/6、対向12、接上界76、軌道下界61を得た。源の全同型分類・全AS証明の独立監査はしていない。私有関係・テンソル表は保存しない。

補助検算 `verify_external_quartic_center.py --input PATH` は同じ入力で全四位置の次数1–5の経路商と896×140中心交換行列を生成する。Iと既存Hの選択点でmod97中心次元5を得た。これは標数零の中心次元の上界だけで、五つの中心の持上げやWalsh所属を認証しない。次の接続用に固定 `MODULI_QUARTER_TRANSVERSE_PARENTS.tex`（blobca54f212ddf0fba36192d56f3abfea538de0fcae）と `MODULI_QUARTER_BALANCED_BOUNDARIES.tex`（blobde0062eae07a002200726913286e3ed4dd394979）を全文確認した。前者は双対平方零二点・正比率横断親・六語非退化によるI認識であり、今回の75成分の認証には不要。C/W用の固定 `MODULI_PRIMITIVE_LENGTH_TWO.tex` は1–150行を再読した。

C/Wの全像には固定 `MODULI_PRIMITIVE_LENGTH_TWO.tex`（blob1d17cba365a09a930b3e680f9ae6c97f746f46bc、1–150行）と `code/verify_moduli_primitive_length_two.py`（blobc4cf8eb6788402c29fd62b381073ac26a9aad8f2、全文）を使用。源C/Wの既約18/16次元・通常商3/1次元・C選択点AS・B1全五行包含を採用。固定コードでordinary theta階数・B1五表を含め再検算した。Cはtop('C',1,3,2)、Wはtop('W',0,0,0)とその共役を使う。mod97のi22/75でC有限四層・接75・軌道61、W接68・軌道60を認証。Wに有限台検査を適用せず `--ranks-only` を使う。Cの所属は有限窓の構造的次元下界と既存の全両対称AS閉包定理から得る。

`verify_external_graded_image.py --input PATH` のcentral_potential入力はmode,relations（六行16列）、automorphism（正符号diag(i,1,−i,i)と負符号の共役）,central_index1,ore_index3。Wトップの転置の行簡約から六関係を得る。QQ_I上でgraded自己同型・右twist・中心y・可換二平面上のOre商・発散零・三次核の巡回性・対称中心補正（この点では零）を全行比較する。全次数正則性と中央67所属は既存のOre/PBWおよびcubic-potential-central-component定理から証明し、外部AS入力の有限検査への置換ではない。tensor_family入力は同固定コードtangent_and_w_curve()のW分裂族を256式とsymbols[t],point{t:0}で与える。QQ_I(t)で軌道61・微分追加62、t0で軌道60・微分追加61を両符号認証。私有係数・テンソルを公開保存しない。有限窓検証器の分離した線型部はC両符号とI正符号で回帰確認した。

I/H境界の次手を絞るため、固定 `code/verify_moduli_quarter_balanced_boundaries.py`（blob3ae013609486afb68b2788374e065dfd0567e31b、全文）を取得。tensor_quadの正規化は `code/verify_cy_three_commutators_reduction.py`（blob1b5c665f70a8ba4cfbe7daf4068a82f6ab87aead、1–55行）、交代枠は `code/verify_scalar_large_commutators.py`（blob2bea232dd16d7521b35b4ec248aad98878ba152f、1–55行）で確認した。balanced()で第二表示のy=0,1,2（main()のmarkedのy項と射影のyを同時に変更）とfourth_form()の第四表示を再構成する。256整数とprime97をcyclic_tangentモードへ渡すと、固定巡回固有空間の接上界19・ordinary軌道下界16を得る。源Hのアフィン次元19が下界なので、これらの表示されたgraded点で源H成分は一意となり、Iとの直接交点探索には使えない。indexed全根の排除ではない。

同じ正確なQQ_I係数256式をdiagonal_stabilizerモードへ渡すと、四位置ごとに最後の基底尺度を除いた12文字の差格子のSmith形を計算する。第二y0の非単元不変因子は3、第二y1/y2と第四は全て1である。非対角安定群・全gradedファイバーは未計算。これらの補助検算は通常接19とindexed接76を区別し、固定基底の対角群を全群としない。ordinary thetaの外部依存検算や全係数域の再監査は実行していない。

Iの有理接点と付値障害の直接入力は固定 `MODULI_QUARTER_LARGE_BASES.tex`（blob754b68cd539783248b21ed9d163a73425694f4e0、全文）と `code/verify_moduli_quarter_large_bases.py`（blob5e95b66a8ff0d63a2fadeb027dd247bb8e4c03aa、wedge_kernel/classified_point/large_base_witnessesの94–148行）。平方自由対称六形式とi倍交換子六形式の枠でwedge_kernelを取り、large_base_witnessesのten配列を代入した256係数が正符号のs=1入力、係数共役が負符号である。源I認識と源既約性は固定定理を採用。全次数ASの直接依存 `SCALAR_QUARTER_CUBIC_EXTENSION_REGULARITY.tex`（blobab48d5a2b1205fd1058bd5a642783520c5d5e330、全文）を読んだ。T31文献依存・十三規則の全重なり・普遍両側自由性・節点商のスペクトル系列・全母数Frobeniusという証明を採用し、これらの外部計算やT31原典は今回独立再監査していない。

`verify_external_quartic_center.py --graded-exact --input PATH` は上記の256個のQ(i)式をtensorとして取り、原始スカラー巡回性、次数1–5の全商、四つの224×35交換核を厳密計算する。正符号は(2,1,2,0)、負符号は(2,0,2,1)。mod97全四位置896×140検算とも中心5で一致する。有限窓も両符号で全四層有限・接76・軌道61・対向12を認証。有限台を被約20点とは呼ばない。全I点の中心5やWalsh所属はこの一点の計算から主張しない。

付値障害の曲線入力は `SCALAR_QUARTER_ZERO_COMMUTATOR_HIGHER_WEIGHTS.tex`（blobbfad787a70ba593b9e0f828d83a0b6825795b450、全文）の十反復座標を同じ正規化巡回核へ代入する。`verify_external_graded_image.py` のmode=diagonal_quantum_obstruction、symbols=[s]、tensorの全256式で、全置換係数の非零定数比と反対反復多重次数の積恒等式をQ(i)(s)上で確認する。`SCALAR_QUARTER_TEN_WEIGHT_ALL_FROBENIUS.tex`（blobd288bc0ea6bf2236e5de26297c24fe48162e8d75、全文）と `SCALAR_QUARTER_ZERO_COMMUTATOR_TEN_WEIGHT_TENSOR_ORBITS.tex`（blob3bf48e84b8c7156a8d200c19bce79aee47635645、全文）も係数域・九反復境界・源の同型条件の確認に限定して読んだ。源の通常同型条件をindexedへ移していない。私有係数表・変換後表は本repoへ保存しない。

正親対の縮約障害の背景には固定 `MODULI_QUARTER_TRANSVERSE_PARENTS.tex`（blobca54f212ddf0fba36192d56f3abfea538de0fcae、全文）と `code/verify_moduli_quarter_transverse_parents.py`（blobfc6bd23503675f1d39e4f6786a4ba07a2d7c4d13、全文）を選択取得した。巡回軌道規約は `code/verify_moduli_scalar_sections.py`（blobc7fc449c8d10a2656d82ef91b75653f9ff6c969d、1–75行）。公開verify_parent_contraction_obstruction.pyは私有五母数グラフを使わず、60巡回軌道と四apolar関係から全線型空間を構成し、三恒等式を全係数・両符号で厳密検証する。全グラフ境界を分類したとの主張はしない。

Iの全gradedファイバー一類には、既存four_windowの全根模型と、固定MODULI_QUARTER_FIRST_COMPONENT.tex（blob2e9f0598c628789e8c541011e2eb2059bb8fab07、1–65行を再確認）の一般全自己同型Gm、および前記TEN_WEIGHT_TENSOR_ORBITSとTEN_WEIGHT_ALL_FROBENIUSのs1全群Gmを採用。群の濃度による推移性は本repoで証明する。通常源の成分が異なることをそのままtarget成分へ移さず、構成可能な63次元像閉包の相違だけを証明した。

`verify_external_center_tangent.py --input PATH` の入力は有理I点をi22/75、prime97へ還元した256係数。二隣接Schurの全接空間76と軌道61から15補空間方向を選び、四位置の全次数1–5商の一次平坦性と896×140中心行列の核から余核への微分を計算する。両符号で中心5、微分階数0を得る。これは有限体上の探索証明書で、零の標数零持上げ・高次中心持上げ・Walsh所属・全次数AS認証には使わない。源の係数表を保存しない。

Iの全形式中心持上げは新しい外部分類を入力しない。`prop:euler-central-open-criterion` は既存Euler持上げ、Artin基底上の全次数平坦性、中心自由性からの左右Koszul完全性を一般の成分へ整理したもの。`thm:i-component-central-open` の固定入力は前記Q(i)有理接点だけである。`verify_external_center_open.py --input PATH --prime 97 --i-residue 22` が正確な五中心の単元分母還元、四中心商の全位置・次数16、導分四系の全階数189、零中心ファイバーT4、非零ファイバー核4/trace64、平面四次切断の五値と全層滑らかさを確認する。既存AS Hilbert下界と中心自由性が非零因子を保証し、導分上界140を内135+Euler5の下界と合わせて全導分を決定する。Euler命題で全次数持上げが従う。中心・可除次数の証明はquartic_center_orderの同じ有限条件を再確認して適用。負符号は係数共役。単独自己点検であり独立監査・新規性確定・Walsh所属の証明ではない。

I局所周期層には新たなas4入力を加えない。固定源のスカラー全自己同型と既存AS/平滑性を保持する。`verify_external_period_slice.py --input PATH --i-residue 22` はprime97の両符号で、全四開チャートの点イデアルとJacobi二次小行列式の単位性、両隣接全接方程式、全64軌道列と四固有射影を確認する。余接層第二外冪の固有台で標数零へ持ち上げ、既存finite_intrinsic_stability_testを適用。スカラー全自己同型から根四乗1とH奇数位数を導き、全coset固定空間をSylow共役で一つにまとめる。Luna形式切片は既存walsh_full_componentと同じモデル。根を指定四乗に制限しておらず、非被約周期層や全安定群は未分類。Walsh九次元半周期の正符号対称表示を負符号I枝へ転用しない。

I負二周期点平滑化には追加のas4入力を用いない。既存固定有理接点を `verify_external_point_smoothing.py --input PATH --prime 97 --i-residue 22` に渡す。Q(i)の全四開チャートで特異台、六双線型式の形式消去で局所長さ2/2/4/4、R+R^opとSmith格子を厳密検査する。全負二回転120係数の両隣接接条件から40次元を取り、全局所T1写像の階数6・定数項階数4と全軌道31の消滅をmod97で確認。単元持上げと既存平滑性を別根拠として使う。点の全四移動恒等性は `thm:finite-cubic-separators` であり、反対階数6だけの別命題は使わない。有限平坦な対合付き曲線状環の偶モニック多項式表示は本文で直接証明する。原稿の方程式は新たな変形標準形であり、私有係数表の転載ではない。

負二周期の自由点対枠は追加のas4入力を使わない。被約固定点排除は `thm:finite-cubic-separators` の階数3と三次交代行列の階数上界2から直接証明。`verify_negative_two_frame.py` は新しい普遍38係数・三十式と公開された量子指数からQ/Q(i)で計算し、私有行を含まない。`verify_external_point_smoothing.py` に追加した二接線の非交叉は既存固定Iテンソルを外部入力として確認する。Iの二周期枝の平滑化と有限エタール標識を用いて稠密開の枠を得る。さらに全負二周期接空間と局所定数項写像から二次ジェットを作り、全枠消失条件と五主係数の非零を両符号mod97で確認。指定素点での単元持上げと既存滑らかさから真の形式弧を得て、Iを同じ量子開へ入れる。有限ジェットだけで積分可能性や成分同定を結論しない。

量子点の五中心枠の局所正則性は追加のas4入力を使わない。`prop:negative-two-quantum-central-branch` は既存の量子五中心76次元局所定理と、公開量子テンソルのQ(i)上の接計算を用いる。点対の十二式による次元下界を別途証明し、有限体の切断や接次元だけを局所正則性の根拠にしていない。

量子枝の十六エタール座標も公開テンソルのQ(i)接計算だけに依存する。`verify_negative_two_fiber.py` と付随Singularコードは普遍Pfaffian式の一固定F97切断を完全再生成し、全既約因子の拡大体で低次数商・中心を確認する診断である。これらの有限体結果を標数零の大域既約性や全AS性へ格上げしていない。

`verify_external_reduced_frame.py --input PATH` は同じ固定Iテンソルから被約四周期枠を探索する。両符号で点対Jacobi6、枠独立、全38係数・十Pluecker・Delta非零、L階数18を97で確認する。エタール持上げを本文で別に証明し、私有点座標や枠係数表を出力・転載しない。底超曲面の具体的方程式は公開係数だけから `verify_negative_two_divisor.py` で厳密決定する。Q(a,b,c,d,e,f,w,A,H)上で十八式を解き、残る六分子の最大公約因子Phiを得る。通常対角七指標の階数と有理解も確認する。三二次式の消失と両符号の周囲成分同定は、既存I像の次元・稠密性と滑らかな接点を使う本文の証明による。新規の外部as4入力・私有係数表は使わない。I/Walsh一致は `verify_negative_two_quantum_bridge.py` と本文の成分証明で確定する。公開物理半不変式Psi、全Q(i)(h)曲線の24線型・3二次恒等式、全38係数の可除性、量子ファイバー極限と物理収縮重みを厳密確認。全次数平坦性は既存良還元、周囲成分の一致はI中心開と量子五中心枝の局所一意性による。分母・階数境界の全分類は未完。固定MODULI_COMPLETEの同一blob3047ecc372e8478dedafa8763ca5a1079559f968を再読し、次手の五分類群63+7、159、14、20、2×7と七担体を確認した。全277証明の再監査ではない。

Grassmann底の相互逆座標と量子底の全ファイバーは公開普遍係数だけで検算する。全点ASは既存のunrestricted good reduction、Walsh所属は既存五中心局所枝と不変主イデアルによる内部証明であり、新たなas4の係数表を使わない。Iでは同じ固定入力・同じ二次ジェットのz9,z37,Delta非消失だけを追加確認する。

同時合同トーラスと19+19の線型核表示は新しい外部入力を使わない。全重み・量子曲線・ブロック恒等式は公開普遍テンソルからQ/Q(i)で検算する。I側では既存固定入力の同じ二次ジェットから六次Pfaffianの四次非消失を取り、既存の単元持上げでrank U=6の稠密開へ入れる。係数表を転載せず、全成分同定は未完のままである。

## 交互移動によるCN表示と四母数AS族

固定commit `57f6b7e615d4b97135d688f11752f98841d9eb6f` を継続使用する。

| path（research/proofs下、最終行を除く） | blob | 読取範囲・採用 |
|---|---|---|
| SEMISIMPLE_DIRECT338_POSITIVE_HYPERPLANE_COMPLETE.tex | 17674d607642219cd4d855ee8177c776f52bc7d2 | 全文。中山(1,1,1,-1)の分類入口とCNへの分岐。PH1の係数は今回不使用。 |
| SEMISIMPLE_DIRECT335_CUBIC_NONNORMAL_HYPERPLANES.tex | 09036ddd227fe706b605dd1970efbe53925ac982 | 全文。CN1両符号・全許容母数の全次数AS証明を採用。三正規正則二次元、Ore二次拡大の融合積、Hilbert・Koszul・Frobeniusを確認。源の重なり計算を独立再実行していない。 |
| SEMISIMPLE_DIRECT337_NEGATIVE_HYPERPLANE_COMPLETE.tex | 099ee2c7babb2f89787f903700bb7ffcc6c600ad | 全文。負三重中山のQH2五行被覆、全AS直接証明を確認。今回の族には第一行を採用。 |
| SEMISIMPLE_DIRECT336_QUARTIC_HYPERPLANE_MODELS.tex | 7d88b411c26125ed85b4b4a98bb531f60354bbcb | 1–85行。QH2第一行の母数と正規形を確認。全AS性は337の直接証明を入力とする。 |
| papers/as4-moduli.tex | 20ab871c28532d2cc0c2bba63bdf557d78eed6f0 | subsec:moduli-hyperplane-boundaries、prop:moduli-five-boundariesと証明のみ。D3第二変形のCN負行とD4基底変更を採用。全原稿を読んだとはしない。 |

`sections/alternating_graded_descent.tex` に全整数の交互移動と公開基底変更を保存する。
`verify_external_relation_families.py --input PATH` の入力は六行16列の `relations`、4行4列の `first` と `second`、比較先の `target_relations` と列基底の `target_basis`、四係数の `cyclic_diagonal`。
QUM2の正負両符号とj=1,3を公開表の行列で指定する。CN1は表のepsilon,m,h_CN、a_CN=D=0を選ぶ。全四比較、交差行空間、通常作用の合併階数9、最高核1、巡回256等式と第一切断階数4を厳密に再生成する。

母数モードはD3第二変形CN負行の六行を `relations` に、`parameters`=[u,a,d,ell] と各零の `point` を指定する。m=-sqrt(2),h_CN=-Iを固定し、Dの二係数をd,ellとする。全AS域は1-a*u**2!=0であり、域外を主張しない。生成元は(x,y,z,t)、列は辞書式の二文字で、係数はSymPyのI,sqrt(2)と母数で表す。一定小行列式2、最高核1、軌道61、四微分を加えた階数65を確認した。全母数AS性と平坦性は固定直接証明・D4の全係数比較・一定Hilbert級数からの本文の証明であり、微分計算だけからは推定しない。非公開の係数表・証明本文・導出テンソルを転載しない。

## 二後続の現行依存

`free_two_residual` は原H7、全残余長さ二LCI、末端独立性から七チャートと実H5/H6被覆を直接証明する。`free_two_endomorphisms` の未知切断下降は共同タクノードの全欠損二を用い、各原空間の全Endを実窓仮定下で同定する。`free_two_monic` と `satellite_two_monic` は両型H5を全母数・全中心で排除し、末端独立性を合わせてH6二チャートへ帰着する。原一次枠の支持包含と四次rank61による下界9を、`finite_quartic_high_generator_bound` の上界8と比較する。原係数からの再実行と証明点検を行い、全R2枠の新計算や形式証明は不要として実施していない。Endの深さ・有限点を越える延長の既知入力は Stacks Project [Tag 0EBC](https://stacks.math.columbia.edu/tag/0EBC) と [Tag 0E9I](https://stacks.math.columbia.edu/tag/0E9I)。2026-12-03に一次本文の仮定を再確認した。この一般深さ論自体は新結果ではなく、具体的分類結果の新規性は未確定。

`satellite_two_six_projection` の低中心制限階数と特異共通根の排除は、既存 `two_quadric_low_rank_projection` の整性だけを仮定する二補題を使う。新たな原式の境界計算でlinear型は特異直線、square型は特異平面を持つことを証明し、後者を正規と仮定しない。正規性判定に用いる既知入力は Stacks Project, Lemma 10.157.4, [Tag 031S](https://stacks.math.columbia.edu/tag/031S)（Noether環の正規性とR1/S2の同値）と Lemma 10.135.3, [Section 00S8](https://stacks.math.columbia.edu/tag/00S8)（体上有限型局所完全交叉のCohen–Macaulay性）。2026-12-03に一次本文を確認した。この一般論自体は本研究の新結果ではない。自由H6の原式では旧核を保つ剪断のみを用い、nuとb^2+1=0の閉層を保持する。

## 非三角無限遠根の四次極係数障害

`sections/sectional_seventeen_cubic_cone_genus_two_nontriangular_infinite.tex` は、被約有限窓の二次評価の非零台が六点以上であることを、既存 `finite_point_chart.tex:thm:finite-square-chart` / `finite_quintic_exactness.tex:lem:finite-mixed-colon` の完全traceと `finite_nodal_cuspidal_marks.tex:cor:finite-no-four-on-line` から直接証明する。四次余りの係数消失は三次元加群ファイバーの巡回性を使い、支持スキームのファイバー長と区別する。中心超平面の一様排除、非巡回台四点上界の非空開集合、二つの固定模型の全中心排除を分ける。新規性は未確認。

`sections/finite_conic_marks_and_quartic_support.tex` は、純二テンソル関係の不在と P1 上の束の Euler 標数から平面二次曲線上の六印上界を証明する。二次評価の最小非零台六から、m点支持の評価部分空間は max(0,m-5) 次元以下となる（線型評価符号の基本的な短縮次元評価を直接証明）。これと一次四次余りの禁止から dim V<=max(5,m) を得る。一般の符号の次元評価自体を新結果とはしない。`sections/sectional_seventeen_cubic_cone_genus_two_cusp_infinite_residual.tex` は原97×70四次作用素の多項式核・単元係数minorと組み合わせ、尖点の全閉層を排除する。節点の二節 `sectional_seventeen_cubic_cone_genus_two_node_infinite_{quartics,strata}.tex` は必要Schur成分による台の包含と、整な係数環で大きいminorが恒等的に零となることによる四次核次元下界を用いる。全Schur idealの等式や一般核枠の全特殊化での独立性は主張しない。既存結果の仮定を含む証明と記号計算を今回点検したが、新規性の最終確認・形式化は未実施。

`sections/finite_quartic_high_generator_bound.tex` は、D3像上の印数による一次四次余りの上界に加え、平面七印・二次曲線六印から七印/八印の二次評価階数6/7を直接証明する。隣接位置の重み付き直交性からsigma(m)を得て、dim V<=rank(first jet)+m3+sigma(m2)へ強めた。Gr(5,70)の普遍部分束上で原係数作用素とJacobian外積を零にする閉条件を用い、そのような5次元部分空間の存在を全母数へ特殊化する。射影的射の固有性と普遍閉性は既知の一般論であり、Stacks [Tag 01WC](https://stacks.math.columbia.edu/tag/01WC), [Tag 01W1](https://stacks.math.columbia.edu/tag/01W1) の一次本文を2026-12-03に再確認した。選んだ枠の特殊化独立性や全I4のjet階数上界とは異なる。後者には `research/notes/node_finite_nonscalar_quartic_jet.tex` のQQ反例がある。

有限節点・尖点の原関係節は、降下五条件と単元pivotからH5・一次4本・二次24本を全母数で再構成し、D3lowを終結式閉層の一点に限定する。両型の `finite_quartic_dependence` 節は原97x70行列の一般核5と全係数の二次恒等式（節点319、尖点282行）から、全有限母数に従属5-planeの存在を得る。共通根層の原四次階数63/61は全特殊化の核次元下界7/9を与える。新しい台の被覆は単元Schur式と全射影境界の付着を直接証明し、三次式の恒等零層は一様非零二次零化式と有理曲線の印数上界で処理した。節点の `finite_nonscalar_m_zero`、尖点の `finite_nonscalar_support` の統合定理は、固定T1(1,1)/j=d=1、有限非零相異母数、g12!=0の全残余根配置を排除する。低次台から全次数台への包含と、実窓での低次表示の一致を区別する。正則なg12変形と固有入射により下三角族にも従属5-planeが存在する。下三角のm0では原一次・二次枠を全母数で構成し、D3の空/一点と、普遍直線・平面二次曲線・二固定点によるD2被覆を得た。原I4の一様下界8、節点の二次曲線例外の下界11を用いる。mneq0では完備原一次枠と全原係数を零化する指定二次関係から二次基底式と各根の点/直線を得る。全射影境界と恒等零族を有理曲線で覆い、一様I4下界7/9/11と印数上界を比較した。`sectional_seventeen_cubic_cone_genus_two_distinct_joints_excluded.tex` が本二型の有限非零相異母数を全接合・全残余配置で総括する。元の幾何的母数範囲は `joint_five_sections` 節の節点T1(1,1)における特異方向s=0,t=0の除外と、尖点の斉次十切断を今回再確認した。同母数の一般接合は `attached_general` で原五条件から再構成し、joint共役・根中心化・法一次条件を保持した。`attached_node_relations` / `attached_cusp_relations` / `cusp_attached_infinite` が全域R1/R2と低次D3を与える。`attached_quartic_specialization` は原差商条件と既存proper Grassmann補題から、有限と無限遠の全attachedに従属五四次系を延長する。尖点の有限同母数は零/非零法jetを全排除し、無限遠同母数では非零法jetを排除した。零法jetの共点直線と原I4下界7/8/9は `attached_cusp_zero_jet_support` にある。相異無限遠母数は `cusp_mother_infinite_source` の原斉次六チャートを使い、右上非零の単純/二重無限遠残根を `cusp_mother_infinite_relations`、対称有限二根を `cusp_mother_infinite_finite_symmetric` で排除した。現在の全許容母数の統合は `thm:f2-fixed-two-centre-all-mothers-excluded` にある。下三角・無限遠残根の短い主証明は既存 `prop:f2-quadratic-relations-no-common-zero` を、完全原24枠の共通零点へ適用する。一次rank15閉層には `thm:f2-five-linear-relations-invertible-centre` の原積次元16を用い、核4次元を仮定する同定補題を循環的に適用しない。節点T1(1,3)では原末端条件から新しいH5・有限双対・End同定を証明し、旧(1,1)用のdet条件を流用しない。`thm:f2-node-one-three-residue-reduction`、`thm:f2-node-one-three-endomorphisms` が新依存の正本である。従属五平面の全域存在は原四次の非零二次関係と既存 `lem:quartic-jacobian-dependent-five-plane-specialization`、長さ三鎖排除は原全支持と `prop:finite-quartic-first-jet-bound` に依存する。別固有点型の全排除と節点方向の全被覆は `thm:f2-node-one-three-all-centres-excluded`、`cor:f2-genus-two-nodal-direction-excluded` に統合した。共同二重中心排除から全共同対が両側単純となる橋には `cor:f2-nodal-double-centre-smooth-direction` を用い、尖点や他の数値候補へ拡張しない。尖点j1d2の新原H5・有限双対・End同定は各 cusp_one_two 節で独立に導出し、全排除 `thm:f2-cusp-one-two-all-centres-excluded` と必要帰着 `cor:f2-genus-two-only-cusp-double-joint` へ統合した。共同二重中心の全必要近接配置は実導手2e0と元の垂直成分類から導く `thm:f2-cusp-double-joint-proximity` を用い、実現性は未確定。共同二重中心の相反鉛筆と非対角留数は `cusp_double_joint_residue` で原二重極から導いた。後続零個の `zero_source`、`zero_endomorphisms`、`zero_relations` は全7chartのH5・新tacnode下降・完全原4/24枠を与える。`zero_quartics` は原二次恒等式と、明示した四点平坦族のrank7条件を既存properGrass論へ接続する。二自由鎖と二後続衛星のjet・留数は別の原末端から導き、衛星のH6閉層は未解決として保持した。後続零型の全排除は `thm:f2-cusp-double-joint-zero-all-centres-excluded` に統合した。四負切断chartは完全原二次共通零点、monic3chartは原可逆基底変更・単元Schurによる全支持・既存有限印上界を使う。p=uの一様I4下界8も原作用素から検証した。四後続自由型・衛星型はそれぞれの原末端jet・二留数・未知切断下降からH5/Endを同定し、原単元R1/R2・I4下界9と既存有限四次上界で全排除した。衛星二後続H6は専用の三jet下降と二追加作用によって扱い、五切断上界を流用しない。これらは内部の原係数と証明の依存であり、新規性の文献確認を追加したことは意味しない。全原恒等式を厳密に再実行し、書かれた証明を独立AI監査した。形式証明・第三者査読・新規性確定は未了。

部分消去との比較には Aldo Conca and Jessica Sidman, *Generic initial ideals of points and curves*, Journal of Symbolic Computation 40(3) (2005), 1023–1038, DOI https://doi.org/10.1016/j.jsc.2005.01.009, https://arxiv.org/abs/math/0402418v2 を使う。2026-12-03に一次PDFの §3.1, Theorem 3.5（PDF第7頁）を確認した。対象は外点射影される被約スキームで、検出するのはスキーム論的ファイバーの長さである。任意中心の像の多重度や加群ファイバー次元との同一視は行わない。一般論そのものを本研究の成果としない。

非巡回台を含む射影的行列式スキームが指定ファイバー近傍で有限となることには、The Stacks Project, Lemma 37.44.2, Tag 02UP, https://stacks.math.columbia.edu/tag/02UP を使う。2026-12-03に固有性と有限なファイバーという仮定を一次本文で確認した。長さ八以下への縮小は有限直像加群の八生成元とNakayamaで本文に直接証明する。原関係の全核の特殊化や階数一定性を仮定しない。

## 戻り次数の有限Koszul認証とPI射程

`sections/finite_koszul_return_certificate.tex` に、有限端点からの導来テンソル比較、可換四元の四切片による十分認証、可構成性と冪による倍数閉性、PI強制、非PI量子例との分離を証明する。全分類をこの可換形式へ制限しない。四段の一般証明書を持つ軌跡との違い、量子一母数族での根の一の非可構成性も同節に置く。新規性は未確定。

2026-12-01に Grant–Iyama, *Higher preprojective algebras, Koszul algebras, and superpotentials*, arXiv:1902.07878v3, https://arxiv.org/pdf/1902.07878 の Proposition 3.12, Definition 5.1, Theorem 5.2(a)–(c), Theorem 5.4 を確認した。Koszul切断では前射影代数自身が二次であり、標準有限Frobenius候補の trivial extension が二次であることから、AS性を仮定せず全射性と二次双対の同定を得る。内的符号捩れ・相反環・戻り次数を明記してcanonical foldへ移す。任意の二窓に対し trivial extension の二次性を確認せず使用することはしない。

Herschend–Iyama–Oppermann, arXiv:1205.1272v1, https://arxiv.org/pdf/1205.1272 の Theorem 6.1 は、graded coherentという仮定のもとでqgr同値と逆Serre反復の次数移動を与える。本節の有限切片の証明自体はこの同値を必要としない。量子例のNakayama公式は Liu–Wang–Wu, *Twisted Calabi–Yau property of Ore extensions*, J. Noncommut. Geom. 8 (2014), 587–609, Proposition 4.1, https://ems.press/content/serial-article-files/30578?nt=1 の本文と規約を確認した。量子平面の非PI性と証明書のPI強制は本文で直接証明する。

## スカラー可換四元の有限認証

`sections/skew_koszul_return_certificate.tex` に明示的なskew Koszul微分・鎖写像、有限認証、右量子多項式解消による冪の実filtration、可構成性を証明する。高次数商の消滅とPBW成長から補助量子多項式環の単射性を証明し、有限左生成性・左Noether性・ΠのPI性と六交換係数の有限位数性との同値を得る。既知の量子多項式環の一般理論や族自体の新規性は主張しない。

一般六パラメータの適用では `research/notes/quantum_filtration.tex` の既知入力を用いる。2026-12-01に Orlov, arXiv:math/0503632v3, Corollary 2.7、Reyes–Rogalski–Zhang, arXiv:1302.0437v2, Definition 3.3/Lemma 3.5、Yekutieli–Zhang の著者公開PDF Theorem 4.2/Corollary 4.3を再確認した。右End加群、平衡双対化束の逆捩れ、F=(-)_μ(4) の向きを保つ。掲載書誌・URLは主稿の参考文献と上記研究ノートを正本とする。有限認証の一般定理はこのqgr同値を入力にしない。

## 有限型filtration証明書の可構成性

`sections/moving_filtration_growth.tex` は次元型の数値グラフにより、移動族の四成長型・一様次元上界・四型の一意な遷移・最小定数型の前方不変性を直接証明する。異なるファイバー由来の列の反復を実filtrationと解釈せず、数値等式だけを使う。既存楕円例が四型の下限を達成することの数値確認は `scripts/check_filtration_growth_graph.py`。

`research/notes/moving_family_certificates.tex` の台への正規化・有界多項式形式・条件付き一様性には、下記054K・0901を使う。係数を固定した底の残差体の有限拡大へ選び直す主張には Stacks Project, Lemma 29.21.3, Tag 01TF, https://stacks.math.columbia.edu/tag/01TF を使う。2026-12-02に三タグの本文と仮定を再確認した。全被覆と表示複雑度の具体的上界は未証明で、新規性は未確定。

同ノートの楕円四型における固有対応は、既存の加群・随伴式・二切断に依存する。順序付き零因子の閉入射空間を用い、重複点を含む普遍因子の有限局所自由性には Stacks Project, Lemma 44.3.2, Tag 0B9E, https://stacks.math.columbia.edu/tag/0B9E を使う。2026-12-02に本文の相対滑らかな曲線という仮定を確認した。普遍切断の O(-1) twist と中間線束の H¹ 消滅を明記し、同型選択の GL 因子を導入せず実旗を得る。新しいAS枝の認証ではない。
相対旗の局所自由性と任意底変換との可換性には、同日確認した Lemma 36.32.3, Tag 0B9S, https://stacks.math.columbia.edu/tag/0B9S を適用する。射は固有有限表示、係数層は有限表示かつ底上平坦で、全ファイバーの導来直像は次数零だけにある。

全幾何学的AS点の有限証明書による被覆と一様な生成元数・bar次数の同値には、Stacks Project, Lemma 5.23.2, Tag 0901, https://stacks.math.columbia.edu/tag/0901 のconstructible topologyの準コンパクト性を用いる（2026-12-01本文確認）。普遍Q空間から複素数への移送は有限係数体と証明書入射の幾何学的非空性によって本文で証明した。四段cone梯子の端点純粋性・通常加群による入射表示と、高次正規旗の実切断・中心固定・冪への置換は新ノートの直接証明に置く。全標準空間での有限固定加群証明書の全存在は、下記の楕円商の反例により否定される。条件付き同値と構成の新規性は未確認。

2026-12-01に Stacks Project の Theorem 29.23.3, Tag 054K, https://stacks.math.columbia.edu/tag/054K と §5.16, Tag 053X, https://stacks.math.columbia.edu/tag/053X の本文を確認した。前者は有限表示・準コンパクト射の可構成像、後者は Noether 空間上の可構成集合を扱う。
`research/notes/finite_type_filtration.tex` では、有限型加群族の商を持つ旗の入射、低次Extの被約階数層、悪いファイバーの可構成像から認証軌跡を構成する。一般点を含む可構成集合が非空開集合を含むことは直接証明した。パラメータ空間の固有性は不要で、有限型の移動する族による全AS被覆は未証明である。有限個の固定加群による全AS被覆とは区別し、後者は楕円商の反例により否定された。固定生成元数に対する可構成性は `research/notes/filtration_growth_graph.tex` の実filtrationによる一様次元上界も使う。一般論や本適用の新規性は確定していない。

## 有限辺の五次障害と評価核

`sections/finite_quintic_exactness.tex` は、六(1,1)式の有限完全交叉とその完全traceから混合colon `(UV:U)=V` を得て、四辺有限の標準Frobenius候補に対し五次H3=0、d3階数36を証明する。四次正確性・被約性・印付き表示を仮定しない。直接依存は `opposite_evaluation.tex:cor:finite-edge-point-sequences`、`finite_point_chart.tex:thm:finite-square-chart` の完全交叉の証明、`finite_three_slot_evaluations.tex` の混合積の計算。元代数Aへの戻しは二次評価の単射性を使い、一般に非単射な三次評価へ拡張しない。`scripts/check_finite_quintic_h3.py` は既存の被約二十点CI入力と既存d3実装を再利用し、両colonと四切断の階数を厳密検算する。一般・非被約の証明は本文であり、標本検算や形式証明と区別する。新規性は未確認。 同節のEuler式は四次未通過でも h5=56+4δ+dimH2 を与える。H2は評価核へのΘの核であり、非同定対では列数24、同定対では24+dim ker Altとなる。両対同定では実際の三次交叉に一致して追加欠損4、四次通過時64×28となる。これらは非被約も含む。直接依存の平面切断長≤7と長さ≥9の零化部分スキームを使い、閉点の個数へ置き換えない。

## 印付き補完の有限Frobenius判定と四次障害

`sections/marked_completion_frobenius.tex` は、標数零で四三組が跡零かつ交換子補完式を満たすことだけから、隣接切断階数6、三次交叉の次元 `4+c_Q` と巡回版、純三文字の三次表示を直接証明する。四中心化環がスカラーなら四次交叉はテンソルの直線、五次交叉は零、相補対合は完全となり、標準有限Frobenius性の必要十分条件を得る。純三文字表示は有限辺の仮定を使わず、既存 `prop:point-kernel-cubic-presentation` はこの一般証明を参照する。

同節の `prop:marked-completion-quartic-obstruction` は一般に `dim A₀₄=34+dim K_{F,Q}`、四中心化環がスカラーの下で `dim Torᴬ₃,₄(S₀,DS₄)=dim K−1` を証明する。Torの同定は最小syzygyの直接比較による。`scripts/check_marked_completion_frobenius.py` は既存の関係挿入・交叉・補完作用素で正例と退化例の四切断を厳密検算する。一般定理の形式化、独立したTor計算、新規性確定、有限辺や新AS枝の認定は行っていない。既存 `verify_rectangle_antidiagonal_obstruction.py` の形112の有理標本を印付き正規形に直すと、四中心化環がスカラーかつ四補完核が二次元となる。`--source` による元テンソルとの同一視だけが既存生成器の python-flint 依存を要する。これは既存反例の補完核による説明である。二つの直線ファイバーを六関係へ記号代入して非有限性も確認し、四辺有限の反例ではないと区別した。 同じcheckerの `--quintic` は既存 `verify_nonkoszul_boundary.py::tensor_at(0)` と四つの有理基底変換を使い、全c=0・全K=1・A4=35を保つ五次障害 A5=(63,56,56,56) を変換後入力から直接再現する。この例は F3=0 と Q の共通不変直線により一辺にP²ファイバーを持つため、四辺有限残余の反例ではない。構造的な疎行列除外と非有限境界の変形障害は `research/notes/finite_edge_completion_search.tex` に、直接依存と再現方法を含めて保持する。

`scripts/binary_point_algebra.py` と `check_binary_quintic_reduction.py` は既存binary入力から共通点環を再生成する。二つの射影の四次イデアル一致・完全trace・全四辺有限被約をQQ上で検査し、微分積と評価の整合もQQ/整数で確認する。素数1009で全分母・ピボットが単元となる基底を選び、上界と一致する下界および四つの非零Θ最大minorからQQ上の単射性を認証する。片対同定の欠損は(0,0,2,0)、Θは60×24/26。既存の標準Frobenius性・七次での失敗とは別の検査である。SymPy/NumPy/python-flintを要し、default約64–103秒、任意の直接有理消去約286秒。容易再生成できる点環cacheを正本に保存しない。

## 反対階数十五の負校正と固定Fの残余縮約

`sections/rank_z_one_boundary.tex` は単一の有理多項式入力を用い、全パラメータの81補完式、二つの非有限直線、定数4×16行列による指数成長商を直接証明する。τ=1では反対階数15、全12符号付き交換対称化系の核零、四c=0・四K=1・全A4=35・全A5=56・d3階数36、四三組の全行列環生成を有理数上で検算した。実際の関係番号はR1,R2が有限、R3,R0が非有限である。有限二辺の長さ20は九チャートの零次元性と完全交叉の交叉数から従い、全点被約性は未確認。検算は `scripts/check_rank_z_one_boundary_family.py`、五次d2は `computations/general_cut_tor.py::quintic_d2_matrix` をbinary検算と共用する。有限次数の成功にもかかわらず、全族の成長下界4^mが非AS性を証明し、τ=1では非Koszul性も従う。新規性は未確定。

同じ指定点を通る固定Fの全アフィン直線方向は、二つの三次元線型空間と二つの直線の和集合であり、全てR3に直線ファイバーを残す。`research/notes/finite_edge_completion_search.tex:par:rank-z-one-boundary-lines` に完全な集合論的分岐証明、`scripts/check_rank_z_one_boundary_lines.py` に有理Gröbner所属・全81式・直線包含の証明書を置く。接錐、二次イデアルの被約性、非線形形式弧、局所成分は決定していない。

同ノートの `par:equal-plane-necessary-operator` は一般の等核平面におけるP2の列条件とT22e1=0を三行四列作用素へ必要十分に縮約する。零倍率の四分岐とQ1vがkvに入る第二チャートも保持する。`par:split-commuting-completion` は横断する中央可換対の単純スペクトル枝で、物理基底の全層を15/16変数・36二次式へ縮約する。非零小行列による局所核、部分跡、元の81残差の座標変換を直接証明した。検算は `scripts/check_equal_plane_necessary_operator.py` と `scripts/check_split_commuting_reduction.py`。後者は原座標から独立に作った45式と部分跡の係数写像の階数、および明示核の全射性も調べる。変数数は固定した基礎データ上の値で、元のrankT/rankZ条件、四辺有限性、AS性は別に残る。形式化と新規性確定は未実施。

## 中央代数の全スペクトル消去と平方零型の排除

`research/notes/commuting_nonsimple_completion.tex` は固定F・横断中央可換対について、十四変数のGと全中心化環の跡作用素から45交差式・部分跡の解を必要十分に復元する。一般次元式は `14-rank M+2(cA+cB-2)`。個々のA,Bが巡回なら三次元Frobenius代数の双対基底を使い、単純・重複・非半単純を問わず、物理ke₂が共通固有直線のとき16、それ以外15と証明した。個々に非巡回な場合も一般作用素が保持するが、15/16は延長しない。`scripts/check_commuting_nonsimple_completion.py` は元座標の54×56作用素を独立に構成し、Jordan型・非分裂有理三次・半単純・非巡回を含む十例と普遍式を有理数で検算する。全スペクトルの証明は本文であり、十例からの推測ではない。

`sections/rank_z_one_square_zero_exclusion.tex:prop:rank-z-one-square-zero-flag` は `A²=AB=BA=B²=0`、`det[v,Av,Bv]≠0` と二つの列条件の下で、45交差式だけからGの上三角性を証明する。a,c添字だけを変更し、b,d物理座標を保持した二次小行列の可逆性で各下三角成分を消す。部分跡、残余36式、欠損行列の非零性は使わない。必要既約性は `marked_point_commutators.tex:thm:marked-point-commutators`、第二の列条件は `finite_edge_completion_search.tex:par:rank-z-one-duality` に依存する。これにより横断rankT=rankZ=1の中央代数 `k[x,y]/(x,y)²` を除外する。`scripts/check_rank_z_one_square_zero_exclusion.py` は普遍多項式恒等式と、物理座標から独立に作った四つの有理線型系を検算する。従属列境界・一般rankT2・別のFは射程外。

`research/notes/noncommuting_completion.tex` は既存の共通不変直線定理から、横断非可換中央対を物理直線を保持する二チャートで覆う。45交差式・部分跡の54×56アフィン作用素は、個々に巡回なA,Bの下で階数42以下。階数42なら残る八跡条件の線型部分が全射なのでアフィン解も存在し、解空間は14次元となる。二つの列条件を加えた階数44の非空開集合では12次元。36残余式の四跡恒等式から32二次式へ縮める。指定した一つの有理中央対では、二段階の定数係数線型結合と代入から残差が−21/2となり、全81式に解がない。`scripts/check_noncommuting_completion.py` は二チャート・階数42/44と非零小行列式110592、すべての有理多項式証明書を再生成して恒等式検算する。中央対全域の不存在、残余系の解、有限辺やAS性は未決定。

上の三結果は今回rootと別担当が論証・検算を点検した。形式化・査読・文献上の新規性確定はしていない。

## 三次錐の一頂点中心型の排除

`sections/sectional_seventeen_cubic_cone_one_vertex_exclusion.tex` は、被約四辺有限・標準正則・整反対八次・余因子横断次数17・有理三次錐核・入力母線次数1・頂点切断上ちょうど一中心という枝を全て除外する。五次被覆の推移性から三点因子の共点行列式が全成分で非零であること、正規化導手を含む長さ3の零部分スキームを証明する。外部の定三母線に対応する因子は次数3の完全端点繊維であり、核座標が固定平面に入る。有限射の基底変換と余核比較から、その入力直線上の行列像が固定され、十成分が全二次式を張ることと矛盾する。従って外部印は16−3=13以下、二つの欠損直線上を加えて全印は高々19となる。

直接依存は `sectional_seventeen_cubic_cone_one_vertex_centre.tex` の有限比較と端点の外点射影、`sectional_seventeen_cubic_cone_one_vertex_quintic_pencil.tex` のGrassmann射と鉛筆の降下、`sectional_seventeen_no_elliptic_kernel_cone.tex:lem:sectional-seventeen-pencil-triple-degree`、`sectional_seventeen_cubic_cone_linear_vertex_two_values.tex` の中心数と有限核束延長、`finite_nodal_cuspidal_marks.tex:cor:finite-no-four-on-line`。有限直像と四核切断の同定は同じ核束延長に基づく。外部の長さ3因子が全正規化繊維に一致すること、逆初等変換の有限不定点を避けた固定平面式の因子性を明記した。導手・三点繊維の非被約性や台の重複も含む一般証明をrootと独立担当が監査した。標本計算・形式化・新規性確認はしていない。この節の局所的な結論は一頂点中心型の排除であり、残る中心数2・3は下記の別証明で排除する。

`sections/sectional_seventeen_cubic_cone_two_vertex_line.tex` は、旧核頂点上で最後に吹く単純中心を選ぶことで、後続中心を持たず入力次数1の例外曲線を得る。この入力直線と、二頂点中心の場合の頂点切断の整二次像を合わせると、前掲の頂点被約入力総次数≤2に反する。従って二中心では頂点切断は二重直線、三中心では直線への同型という二分だけが残る。無限近中心を含む一般証明で、計算検証や新しいAS枝の構成ではない。

`sections/sectional_seventeen_cubic_cone_three_vertex_exclusion.tex` は三頂点中心型を全て除外する。三中心を重複込みの三次因子hで表し、入力束O(1)⊕O(7)、核四切断(U,Vhγ)を構成する。端点同型と母線射の微分からD外のグラフ欠損を除き、純余核のサイクルを4Dと決める。核共通零の入力像を有限基底変換でDへ限定し、`sectional_seventeen_fixed_column_reduced_line.tex:thm:sectional-seventeen-fixed-column-reduced-line` を母線一般点のDVRへ引き戻すと、法二入力座標のhによる可除性が重複度込みで得られる。鉛筆次数は3または4。次数3の恒等共点では、共点曲線の次数≤2と有限繊維長3によりPlücker次数≤1+3·2=7となり、入力束の次数8と矛盾する。この段階で整階数一二次曲線の別途排除は使わない。固有な共点零長は高々10、直線上の3印を含めても13印である。直接依存は前掲の有限比較と固定列定理、`rank_one_cubic_arrangement_exclusion.tex` の階数一曲線の次数上界、および三点部分因子の零長公式。rootと独立担当が一般証明と直接依存を監査した。無限近中心・非被約繊維を含み、形式化と新規性確認は未実施。二頂点中心・二重直線へのこの帰着は次の導手証明で閉じる。

`sections/sectional_seventeen_cubic_cone_two_vertex_conductor.tex` は二頂点中心型を全排除する。有限双対の零因子を、一般入力平面の有限Gorensteinグラフの正規化導手と各枝上で同定する。O(2)⊕O(6)上の二次式の第二水平切断を排除してD0=2C0+π*Z4を得る。頂点二枝だけでは通常節点の指数1となるので、少なくとも一本の頂点母線がDを覆い、三枝Gorensteinのδ≥3からQのサイクルは4Dまたは3D+A。固定列定理のDVRへの引戻しでh_Dの重複度を保ち、鉛筆次数≤5を得る。残余Aは特異方向導手に由来し、node/cuspの長さ2因子で母線射が定値となる。三点因子の長さ3補正と印数の上限で結ぶ。直接依存は前記の有限双対、`sectional_seven_kernel_lower_bound.tex` のGorensteinグラフ、固定列定理、`sectional_seventeen_cubic_cone_one_vertex_exclusion.tex` の非被約導手部分因子、階数一曲線次数上界と平面・直線の印数上界である。rootと独立担当は導手同定・局所枝・重複度・恒等共点・長さ3補正を論理監査した。計算標本や形式化に依存する証明ではない。共通根となる無限近中心の局所例を本文に保持し、全hが割り切るという過大な結論は使わない。錐の母線次数1全体が排除され、数値上界は六行となる。各行の実現、全分類、新規性は未確定。既存の`verify_sectional_seventeen_nonnormal_cubic_no_two_double.py` は数値表の更新だけを検算し、幾何学的排除の証明ではない。

`sections/sectional_seventeen_cubic_cone_genus_two_hyperelliptic_balance.tex` は、錐のr=2,g=2で特異方向の持上げ母線に基点がない部分枝に限る。直接依存`sectional_seventeen_rational_cubic_cone_conductor_contact.tex`第3項の局所計算からΓ_Yが滑らかで、実導手は方向三次の長さ2導手の全引戻しとなる。唯一二重中心の固有性は近接不等式、e0|Cが一超楕円繊維になることは母線の入力縮約から直接示す。有限双対で四単純中心因子B4∈|2K_C|、種数2の二重標準系からB4=π_C*Zを因子として得る。Zは中心母数の個数により固定され、符号付き差因子Rの全非零成分はH次数0。別母数の二中心は旧母線上に乗る。rootと独立担当が本文、元のcontact定理の節点・尖点の局所計算、および最後の近接系を監査した。必要条件であり、実在・排除・全枝の決定・形式化を主張しない。

`sections/sectional_seventeen_cubic_cone_genus_two_vertical_clusters.tex` は、上記無基点特異母線枝の全繊維条件を全局所近接型へ展開する。SNC支持の自由点・二成分交点の二操作と、H次数0成分への後続中心の禁止だけで、二中心・四中心それぞれ二型を得る。二重中心母数では旧母線のH0成分を保持し、根の二重例外を単純例外和に数えない。全係数表によりR有効性が従う。根付き重み付き双対木・近接関係を比較する独立整数列挙を`computations/verify_cubic_cone_genus_two_clusters.py`で再現し、全3/9履歴から2/4履歴、各二型と非負R係数を確認する。さらに二重中心の交点型を固定列の法微分とΓ_Y≅Cから排除し、旧二重中心を通常節点に限定する。直接依存は上記の超楕円均衡、`sectional_seventeen_fixed_column_reduced_line.tex` の一般点でのI_Λ生成、およびcontact定理のΓ_Y正規性。rootと独立担当が完全証明・係数表・新系を監査した。局所計算は自由入力系、対称二次表示、四窓の存在を認定しない。

`research/notes/cubic_cone_genus_two_input_chart.tex` は、唯一固有二重中心を先に除くF3→F2の直接的な作業チャートである。H1=2E+5f、核延長L=E+3f、核基点と入力基点の区別、核のr3項の除去、十二係数の入力表示を導出する。四単純中心の逐次固有変換条件と、固定入力空間に対するN(x)κ=0はそれぞれ有限線型操作である。座標導出は全r2g2、局所atlasと導手一致の適用は無基点特異母線枝に限定する。実際の自由入力空間・対称行列・AS窓の解はまだ求めていない。

`sections/sectional_seventeen_cubic_cone_genus_two_vertex_centre.tex` は、同じ無基点特異母線部分枝で、方向三次Bへの降下を次数一束DとM=O_B(1)(−b0)で記述し、切断数9と必須頂点中心vを証明する。一般降下曲線JとグラフΓの算術種数4を比較して同型を得る。二重被覆の直像O_B⊕(DM)^−1によりPic0の引戻しは単射であり、有限双対からA=O_B(3b0+Z_B−2v)を得る。変曲点の場合だけ四中心同母数、非変曲点では2+2の相方が一意となる。共通入力点のrank≤2と指定配置のrank1も証明した。rootと独立担当は降下・随伴・単純中心・有限平坦性・全繊維因子の戻し・Picard単射性を点検した。`computations/verify_cubic_cone_genus_two_descent.py` は一般節点母数と尖点の有限・無限遠チャートの係数恒等式のみを検算する。存在、六行全体の排除、二十印・全次数AS性、形式化・新規性は未確定。

`sections/sectional_seventeen_cubic_cone_genus_two_six_sections.tex` は全許容局所型の指定重複度一の弱変換条件を解き、九次元の降下空間に三つの独立条件を課して六次元とする。`sections/sectional_seventeen_cubic_cone_genus_two_segre_factorization.tex` は自由な六切断のSegre因子分解を中心分配・M=O(Z_B)・値/ジェット整合で必要十分に判定する。Picard均衡から2v∼2b0を得るので尖点型は除かれる。`sections/sectional_seventeen_cubic_cone_genus_two_segre_projection.tex` はSegre条件を満たす節点非変曲二対型の一般母数aと変曲四分岐型の全配置を覆い、(2,3)曲面上の3行対称表示の余核Θを構成する。Hilbert値4(n+1)^2で任意の有効四入力のcoker N=f_*Θを示し、Segreを避ける射影中心ではrank≤1軌跡を二次曲面と1直線へ、境界では高々2平面と1直線へ収める。有限窓の直線≤3・平面≤7と三次評価から19/17印となり、全Segre型を排除する。自由入力・整八次・detN≠0を仮定し、full10係数は不要。rootと独立担当が座標被覆、層同一性、中心境界を監査した。`computations/verify_cubic_cone_genus_two_segre.py` は一般aとflexの恒等式のみを検算する。`computations/verify_cubic_cone_genus_two_coefficients.py` は固定8例の216×100作用素の独立展開、rank99の上下証明、QQ核、十成分独立、QQ既約八次、四次16minorを検算し、全基点の解消は3例だけ確認する。Segre分解を持たない型の追加判定は次段に記す。特異方向入力基点枝、他の数値行、全AS分類・新規性は未確定。

非Segre残余について、`research/notes/cubic_cone_genus_two_input_chart.tex` は節点r=1,λ=2の自由な六切断系を明示する。四指定単純中心の解消と有理逆から整八次双有理像を得るが、35×21の二次乗法作用素の階数は正確に19で、二次関係は2本だけである。19minorと2関係・二次鉛筆の特異直線を上記係数検証器でrootも再現した。三つの二次式完全交叉を全非Segre像へ仮定できないことへの反例であり、二十印窓やAS例ではない。

`sections/sectional_seventeen_cubic_cone_genus_two_nodal_ci.tex` は一般の節点二重母数 r と固有中心の相対値 ρ を保持し、非自明二捩れ λr=1 の全固有二対型を覆う。ρ=0,−r³ はSegre型、その他は自由・双有理な整 (2,2,2) 完全交叉八次像となる。`sections/sectional_seventeen_cubic_cone_genus_two_ci_projection.tex` は元の下降模型と像の例外一線外の同型、核束直像 Θ の全次数 Hilbert 値 4(n+1)²、任意有効四入力の coker N=f_*Θ を証明する。任意の整 (2,2,2) 面の八次像への射影で、長さ三以上のファイバー値は非零二次式または平面に含まれる。例外直線を加えて19印または10印以下となり、この非Segre型も全四入力で排除する。実際には例外直線を含む平面式を掛けた非零三次式が全印で消えるので、三次評価の単射性だけで矛盾し、直線・平面上界は数量的な補足である。十成分独立も不要。`sections/sectional_seventeen_cubic_cone_genus_two_nodal_pencil.tex` は μ=λr、rμ(1+r³)(μ²−1)≠0 の全固有二対型を覆い、二次関係が正確に二本で鉛筆が ⟨ab+c₀d,c₀e+df⟩ に同値、交叉三次元多様体が正規であることを示す。三次切断と超平面切断から X∼2H+Π′−Π を得て、両孤立点の高さ一素イデアルの非単項性により X の非Cartier性を証明する。root と独立担当は全母数の被覆・因子の重複度・局所因子類、および CI 側の Γ 外チャート・導手の全次数コホモロジー・三重ファイバーの結合律障害を点検した。`computations/verify_cubic_cone_genus_two_nodal_models.py` はこれらの一般母数恒等式を厳密検算する。幾何的証明、厳密計算、形式化未実施、新規性未確認は区別する。非二捩れ固有型の全射影は排除済みである。非二捩れ近接は下記の新模型と全射影論証で排除済みであり、尖点非変曲型も下記の直接模型で全排除され、節点・尖点の変曲四中心型も下記で全排除し、有基点残余を共同基点・共同一次ジェット基点へ絞った。

`sections/sectional_seventeen_cubic_cone_genus_two_nodal_kernel.tex` は全非二捩れ固有二対型で下降模型と像が二点の外で同型、核束直像Θの非可逆台が正確にこの二点であることを証明する。節点の貼合せ、例外直線の完成局所環、全nの導手完全列を用い、h⁰Θ(n)=4(n+1)²と任意有効四入力の余核同定を得る。`sections/sectional_seventeen_two_quadric_low_rank_projection.tex` は一般の二次式交叉三次元多様体に含まれる整曲面の次数>4の像について、中心制限階数0・1の三重ファイバー値を非零二次式へ収める。二点の例外像を含む平面式を掛けて非二捩れ固有型をこれらの射影で排除する。`sections/sectional_seventeen_cubic_cone_genus_two_near_ci.tex` は二捩れで頂点母数側が固有二対、相方側が交点近接となる全配置を覆い、非整合値ρ≠0を完全交叉・A₁点でのΘ可逆性により排除する。ρ=0の像は特異三次scrollに入り、`sections/sectional_seventeen_cubic_cone_genus_two_near_scroll_projection.tex` はその解消上の3H−R因子、頂点でのA₁・Θ可逆性、非有限な頂点ファイバーと中心交点を含む射影論証によって全四入力を排除する。`sections/sectional_seventeen_cubic_cone_genus_two_vertex_near_ci.tex` は頂点側近接と両側近接を節点四次曲線上の三二次式完全交叉として扱い、第一例外の全変換を使った全次数Hilbert計算とΓ外のΘ可逆性により排除する。従って非変曲・非自明二捩れの全許容2+2配置を覆う。二次式交叉が整なら、中心制限階数2でも共通根がその特異点である場合を非零二次式障害で排除できることも同じ射影節で証明する。`sections/sectional_seventeen_two_quadric_smooth_root_projection.tex` は滑らかな中心共通根で、中心に消える三次関係を支持三次式へ送る線型消去を、退化平面上のスキーム長も含めて証明する。残余層O(H+Π−Π′)の四切断A,C,D,AE/Dは三平面外で局所同型を与え、支持三次式空間の次元が三以上となるのでΘの二例外像も消せる。Π内では微分階数一と極超平面を使い同じ排除を得る。この段階の残余R_C/R_Dは `sections/sectional_seventeen_two_quadric_residual_planes.tex` で全排除する。一般次数三の射影に、八次像上の二微分零関係から得る六次代入恒等式が有理切断を与える矛盾によって、支持三次式空間が三次元以上となる。`sections/sectional_seventeen_two_quadric_disjoint_projection.tex` は残余層の八一次関係から全disjoint中心での自由四直像を証明し、長さ四のFrobenius代数、支持小行列式の次元と実窓の零行列禁止により残る全中心を排除する。零行列禁止の具体的な入力は `sections/finite_opposite_product_gap.tex` の `thm:finite-opposite-product-gap` 第2証明冒頭の十成分の基底性であり、`thm:finite-square-chart` と有限Frobeniusへの適用説明に依存する。各検算は対応するverifyスクリプトで一般母数と消去恒等式を確認する。Ulrich層の一般論を新規性として主張せず、ここでの特定層・射影排除の新規性も未確認である。

`sections/sectional_seventeen_cubic_cone_genus_two_nontorsion_partner_near.tex` は一般r,muの相方近接六切断、正規交叉Y=V(AB−C²,CE+DF)、因子類X∼2H+Π′−Π、Thetaの二非可逆点と近接A₁点での可逆性、全nHilbertと余核同定を証明する。`sections/sectional_seventeen_two_quadric_square_pencil_projection.tex` はこの平方鉛筆に対して残余層の新八関係を直接構成し、全smooth locusでの残余写像の微分階数3/1を確認する。既存の一般六次代入補題とFrobeniusファイバーの議論により全射影を排除する。`sections/sectional_seventeen_cubic_cone_genus_two_nontorsion_vertex_near.tex` と `sections/sectional_seventeen_cubic_cone_genus_two_nontorsion_both_near.tex` は節点四次曲線上の三二次式完全交叉、Thetaの二交線外での可逆性、全次数Hilbertと全四入力排除を証明する。非可逆台を二点に限定する固有型の議論を近接型へ流用しない。j=w境界を保持し、相方近接だけでw=rを既存の通常二重中心条件により除く。検算は各同名のverifyスクリプトに置く。新たな一般外部定理を仮定せず、上記の既知のUlrich特徴付け・proper双有理射の一般原理と本文の直接計算を用いる。具体的な新規性は未確定。

`sections/sectional_seventeen_cubic_cone_genus_two_cuspidal_proper_vertex.tex` は尖点非変曲の頂点側固有二配置を全被覆し、二次鉛筆AB+CD,CE+DFまたはAB−C²,CE+DF、因子類2H+Π′−Π、核束の正確な二非可逆点を証明する。`sections/sectional_seventeen_cubic_cone_genus_two_cuspidal_vertex_near.tex` は頂点側近接二配置を尖点四次曲線上の整(2,2,2)八次面として覆い、Thetaの非可逆台を二交線内へ収める。両方ともσ=s/tで全無限遠境界を保持し、尖点の2f_c導手から全次数Hilbert関数を直接計算する。`sections/sectional_seventeen_two_quadric_kernel_projection_criterion.tex` は既存消去補題を高々二核束例外点の位置を指定しない基準へまとめ、微分階数二の場合も証明する。cor:f2-nonflex-all-clusters-excluded により、入力無基点特異方向の節点・尖点非変曲2+2型は全排除となる。著者・root・独立担当が全母数の被覆、完全交叉または因子類、尖点下降、全次数Hilbertと射影排除を監査し、52/82恒等式と10境界階数を厳密検算した。形式化・外部査読・具体的新規性確認は未実施。

`sections/sectional_seventeen_cubic_cone_genus_two_nodal_flex.tex` と `sections/sectional_seventeen_cubic_cone_genus_two_cuspidal_flex.tex` は無基点特異方向の全変曲四中心配置を被覆する。節点二捩れの残余ジェットδを保持し、δ=0のSegreとδ≠0の完全交叉を分ける。非二捩れ節点と尖点の四分岐は第三鉛筆BD−AC,aAB+CE+DFに入り、因子類2H+Π′−Π、8一次関係による残余Ulrich4生成、核束の一点例外と全次数Hilbertを証明する。1例外の全射影補題は微分階数0も扱う。交点後二自由型は(2,2,2)完全交叉である。91/152一般母数恒等式を再検算し、root・独立担当が全文監査した。

`sections/sectional_seventeen_cubic_cone_genus_two_singular_base_reduction.tex` は無基点特異方向枝全体の排除と節点両側基点の必要性をまとめる。同じ旧値の共同基点がなければ、制限共通零次数1、グラフΓY=J0、二重中心全例外の入力cycle2Lを得る。`sections/sectional_seventeen_cubic_cone_genus_two_cuspidal_base_reduction.tex` はA=B=0共同一次ジェット基点がない場合を、全母線のO(2)値・微分列と頂点を含めて同様に簡約する。2Lは重複込みサイクルで、例外の既約性や旧二重中心の通常節点性を仮定しない。

`sections/sectional_seventeen_cubic_cone_genus_two_no_unmatched_base.tex` は上の二残余をさらに排除する。入力有限開上の対称双対compositeから固定された有理因子Z∼2P−K−2Hを構成し、同じcompositeの一般平面制限を正規化traceへ同定してactual Z|C=Deltaを得る。一般原理の直接依存は `sectional_seventeen_birational_cubic_systems.tex:prop:sectional-seventeen-cubic-contracted-plane-curve` と `sectional_seventeen_cubic_cone_two_vertex_conductor.tex:lem:sectional-seventeen-two-vertex-nilpotent-conductor` の最初のproof、および `thm:sectional-seven-kernel-lower-bound` の有限Gorensteinグラフである。入力母線次数1の分裂型は移植せず、CM/Ext制限互換性・随伴・OΓ線型自己双対を再説明した。水平縮約はEだけであり、D−Zの垂直支持と各特異母数の負の交数が矛盾する。従って節点joint proper base／尖点joint jet baseが必要。本文生成とroot・独立担当の監査は完了、数値実験・形式化・新規性確定とは区別する。

`sections/sectional_seventeen_cubic_cone_genus_two_joint_nodal_base.tex`は固定列の一般被約直線から一般入力平面上の形式的逆を取り、共同二重中心を欠損2とGorenstein導手の比較で排除する。両側単純対の局所欠損min(r+,r−)と実導手、動く節点の排除、T=1/2の四行とT1の近接型を証明した。T2では二重中心の例外入力像は滑らかなconic。fixed-column-reduced-line原証明がfull10・二十印平方・三次評価単射・一直線三印・既約detだけを用いることを確認し、有限Frobeniusへの仮定を照合した。二十印と全rank1軌跡を同一視しない。

`sections/sectional_seventeen_cubic_cone_genus_two_joint_cuspidal_base.tex`は共同単純jetの通常cusp強制と三分配、共同二重中心の2L・tacnode/(2,5)cusp・実導手2e0・各母数上の偶数中心数を証明する。両新節はrootと独立担当が全文点検した。入力チャートv10の局所理想・末端jet条件・一般平面を保ったtacnode模型は45厳密恒等式と独立論証で確認したが、その像は五次で実窓ではない。形式化・外部査読・新規性確定は未実施。

[共同基点の六重入力直線障害](../sections/sectional_seventeen_cubic_cone_genus_two_joint_sixfold_line.tex)は、節点T2二配置と尖点j2配置を全て排除する。旧F3の全15切断から値・微分・弱変換を用いて外側二入力を因数化し、q0の無限遠位置も斉次式で保持する。頂点切断の自由O1が必要な二列の独立性を保証する。6L＋残余conicの一般平面切断からI_Lの六乗への包含を得て、L外三重印を二次残余の次数で排除する。二十印が全rank1軌跡に等しいとは仮定しない。新規の一般証明をroot・独立担当が点検した。数値標本・形式証明・新規性確定とは区別する。

[共同基点の五切断模型](../sections/sectional_seventeen_cubic_cone_genus_two_joint_five_sections.tex)は、ΓY≅J0から実基点idealの二生成性と総長8を証明する。節点T1(1,1)と尖点j1d1では、全8切断の結合7jetが全射・核1となり、共同jetとq0の2planeを固定した空間は全母数で5次元である。二重中心の(2,2)/(2,3)初期CI条件は非同次項を保持する。実窓を含む五切断像の二例外線はskew、外点射影中心の位置で交差／非交差を分ける。全5変数二次行列の216×150核から、各成分のpolar contractionで四入力への降下を判定する。一般証明をrootと独立担当が点検し、尖点の座標・弱変換13恒等式を厳密確認した。標本を全族の実在・排除へ延長せず、形式化と新規性確定は未実施。

[積曲面模型](../sections/sectional_seventeen_cubic_cone_genus_two_joint_product_model.tex)は二型のO(3,2)表示、逆核length3・入力length4、共通超平面cycleを全指定境界込みで証明する。[極化テンソル障害](../sections/sectional_seventeen_cubic_cone_genus_two_joint_polar_obstruction.tex)では固定node/cuspの全中心排除と各10母数proper-distinct-root chartの非空稠密open排除を証明した。一般target320恒等式ずつ、QQ kernel/minor証明書、S⊂K⊂Eによる上位核束、cofactor tensorの非零2minorを使い、Kのrank一定は仮定しない。外部の既知入力はStacks [Tag 01WC](https://stacks.math.columbia.edu/tag/01WC)（locally projective⇒proper）と[Tag 01W1](https://stacks.math.columbia.edu/tag/01W1)（properの普遍閉性）で、2026-12-02に一次本文を確認した。新規性の優先関係は未確認。特殊閉集合と境界の全排除は未証明。

[五切断の余核作用](../sections/sectional_seventeen_cubic_cone_genus_two_joint_endomorphisms.tex)は nodeT1(1,1) と cuspj1d1 の全指定境界で H0 End(F)(1)=H5、全一次関係4本、実中心での可逆性、反対乗数次元5と両中間三積20を証明する。直接依存は cofactor-length の等号、有限jetの実基点ideal、共同グラフのnode/cusp局所環、finite-square-chart・opposite-product-gap・three-slot-evaluations。End(F) の深さと有限点を越える延長の既知原理について Stacks [Tag 0EBC](https://stacks.math.columbia.edu/tag/0EBC) と [Tag 0E9I](https://stacks.math.columbia.edu/tag/0E9I) の一次本文を2026-12-02に確認した。rootと独立担当が全証明を監査。極化節の一般support lemmaと16指定特殊共同データは二次minorの有理行空間で全中心を扱う。計算担当の16点再実行に加えて独立担当が3点の192核恒等式・48Hessian・全tensor支持を再現し、rootも統合版の全16点証明書を再生成し、保存証明書との完全一致を確認した。特殊部分族全体の排除、形式化、具体的結果の新規性は未確認。

[共通因子三切断の障害](../sections/sectional_seventeen_cubic_cone_genus_two_joint_common_factor.tex)は、五変数多項式環上のKoszul関係と実中心での一次関係行列の可逆性を組み合わせる。固有二根chartの接合固有方向と残根の整合層を全母数で排除する。必要な外部一般論はなく、三つの共通因子切断・接合行列の共役・二重中心平面の変換を同名verifyで厳密確認した。rootと独立担当が論理を点検した。有限標本による族の認定ではなく、全分類・形式化・新規性確認でもない。

[スカラー直線の支持安定性](../sections/sectional_seventeen_cubic_cone_genus_two_joint_polar_scalar.tex)は、二次minorの双対核の等号から全階数一テンソルの支持を制御する。指定幾何データの各scalar直線で非空稠密minor開集合を除く。この補題に残る有限例外は下記の一様排除で全て処理する。小さな多項式核枠から全恒等式・函数体階数・λ=2の支持を再構成する。全scalar層・境界・新規性は未確認。

[射影中心に依存しない双対性](../sections/sectional_seventeen_cubic_cone_genus_two_joint_projection_duality.tex)では、五入力と旧核から実際に生成されるS加群を固定し、Ext²_S(M,S(-3))と一中心のExt¹_R(M,R(-2))を同定する。一つの確認済み整八次表示の定数対称化方程式が全実中心を判定する。一般の自己双対性と対称自由解消の対応はBeauville, Determinantal hypersurfaces, Theorem B, 印刷pp44–45（著者PDF https://math.univ-cotedazur.fr/u/beauvill/pubs/det.pdf, PDF pp5–6）を2026-12-02に一次確認した既知入力であり、本稿固有の加群・中心変更・16未知数判定への適用と区別する。固定cusp Jordan λ=1/4の排除はこの判定の新しい本稿内適用。本文の直接証明、通常二次関係・既約行列式・Jacobian・対称化階数を厳密に検算し、形式化と先行関係の全確認は未了。

[固定Jordan直線の一様排除](../sections/sectional_seventeen_cubic_cone_genus_two_joint_jordan.tex)は、両型の固定幾何データについて全許容母数を覆う。多項式核の全恒等式、選択最大minorのgcd、次数上界付き有理補間を使う。核が増すnode−1/4・cusp−2も全特殊核を再計算し、node2λ²=1は上記内在的双対性で除く。後者の既約性はQQ(√2)の良い素数1009で次数8を保つ直線切断と二つのFrobenius剰余で証明する。有限体の標本階数を一般母数の上界に使わない。他の幾何母数を動かすJordan層、境界、全分類は未解決。

[固定スカラー直線の一様排除](../sections/sectional_seventeen_cubic_cone_genus_two_joint_scalar_uniform.tex)は両型の全許容λを覆う。商の階数一線の一意性を84×21/28の二次minor写像で確認し、34×3の線型持上げの単射性で入力線外の支持を除く。node残余R0の置換後に全係数恒等式と階数を再確認する。核が十九次元に増す特殊値は全核で扱い、node2λ²=1は二次体上の内在的双対性で排除する。既存の47KB関係データに126KBの低次数枠等を追加し、Jordanの厳密minor補間を共用する。全280行のminor計算による代替検算の再生成法も研究ノートに残すが、大きな中間結果は入力にしない。固定した四直線の全排除と、幾何母数を動かす層・全AS分類の未解決を区別する。

[実窓仮定による任意中心の双対性](../sections/sectional_seventeen_cubic_cone_genus_two_moving_jet_geometry.tex)は、既存の生成S加群の同定・自己双対性とCM性から、任意の可逆一次中心で純二次表示を導く。検査中心のdetNがFの冪でも、随伴行列のS均衡対合の値域が捩れなし階数一であることから必要対称化を得る。これは必要条件であり、重複射影について逆向きの十分性を主張しない。一般の自己双対性の背景は上記Beauville一次資料と区別する。rootと独立担当が証明を監査した。[動くaの四系列](../sections/sectional_seventeen_cubic_cone_genus_two_moving_jet_duality.tex)の全係数恒等式と元の指定小行列式はQQ(lambda,a)上で再生成した。三つの特殊スカラーλ線は全a≠0で排除し、例外a値では全核を組み直す。固定基底を保つ明示座標群の二不変量I,Jは直接計算であり、全残余座標群やindexed同型の分類とは区別する。新規性・形式化は未確認。

[動くaのスカラー全被覆](../sections/sectional_seventeen_cubic_cone_genus_two_moving_jet_scalar_boundary.tex)と[Jordan全被覆](../sections/sectional_seventeen_cubic_cone_genus_two_moving_jet_jordan.tex)は、指定r=1,tau=2,根0/1の四二変数族を全て排除する。混合曲線の有理母数と逆写像、例外有限点、数体上の縦線、終結式と追加中心を明示する。計算は必要自己双対性の直接応用であり、一般の全接合・全幾何母数の分類ではない。rootと独立担当が全被覆を監査し、厳密再現の状態はvalidationを正本とする。第二不変量Jを動かす全五切断の二表示も原始五条件から導出し、J=-1/2を別表示で保持した。新たな外部定理は追加せず、新規性・形式化は未確認。

2026-12-02にStacks Project [Lemma 30.21.2, Tag 02OH](https://stacks.math.columbia.edu/tag/02OH)、[Lemma 29.55.8, Tag 0AB1](https://stacks.math.columbia.edu/tag/0AB1)、[Lemma 33.17.3, Tag 0BFP](https://stacks.math.columbia.edu/tag/0BFP)の本文を確認した。proper射の有限ファイバー近傍での有限性、正規標的への有限双有理射の同型、proper双有理射の同型域に用いる。節点・非正規像で正規性を仮定せず、該当チャートまたは完成局所環で同型を直接証明する。A₁点の正規性と束の直像も局所式に基づく。既知の一般原理の新規性は主張せず、今回の応用の新規性は未確認である。

## 有限辺の補完縮約と第二反復の校正

`sections/finite_edge_completion_moment.tex` の部分跡による48×16縮約は跡形式の非退化性とスカラー中心化環を使う直接証明である。有限非延長有理例の九チャートの零次元性と48次小行列式93312を `scripts/check_finite_edge_completion_moment.py` で検証する。一辺の長さ19+1と四窓への必要性には `sections/nineteen_point_edge.tex` の二定理を使う。残余点の被約性や新AS枝は主張しない。

`research/notes/finite_edge_completion_search.tex` は一般中心化環を含む補完空間の完全列と次元式を直接証明する。一辺の有限性だけではスカラー中心化環を強制しない有理例を、`scripts/check_finite_edge_centralizer_boundary.py` が厳密階数と九チャートで検証する。標準Frobenius四窓の単純印点には既存 `thm:marked-point-commutators` を適用するため、この境界は新しい分類枝ではない。固定した既約Fに対する56本の双一次式を、既存 `prop:marked-three-commutators-reconstruction` の証明末尾にある十六巡回方向と、6×6・2×2の小行列で具体化した。単純スペクトルを仮定せず、中心化環がスカラーなだけの可約例には方向被覆を適用しない。有限辺に必要な6×9階数下界、P先置きの転置同型、固定Fの小行列式17496、二重点を保持したファイバーと十二変数縮約、非有限な真交叉例も同ノートに直接証明を置く。`scripts/check_finite_edge_completion_search.py` は元の作用素を再利用し、56条件の核とE_Fの一致・復元を半単純およびJordan型で検算する。未知の有限四窓やAS枝はまだ構成しておらず、これらの応用の新規性も未確認。

`research/notes/finite_edge_completion_search.tex` は固定F残余群、54式と30条件の同値、Gと一般rankT2のQ3復元を直接証明する。単純印付き四辺有限の必要既約性と共通行障害によりrankT1/rankZ2全域を除外し、rankZ0の旧排除と合わせてrankZ1へ限定する。残余は二つの核平面を交換し、等核平面W=kerZ=〈e1,e3〉全域も除外した。一般の他方向へ正規化できるとは仮定しない。検算は `scripts/check_fixed_edge_gauge.py`、`check_fixed_edge_reconstruction.py`、`check_general_rank_t_two.py`、`check_rank_z_two_exclusion.py`、`check_rank_z_one_duality.py`、`check_rank_z_one_equal_plane_exclusion.py`。最初の54式だけではP1の不変平面を強制できない有理反例も保持する。

同ノートの指定rankT2境界点は、実際の十二変数有理族の微分階数12と全81式のJacobian階数60から、滑らかな12次元局所成分と判定する。この成分のG制約は非Frobeniusを強制し、形式的な非線型弧も排除する。接空間次元だけから成分次元を推測していない。`scripts/check_rank_t_two_smooth_boundary.py` が有理族・全Jacobian・基点を検算する。正則局所環の定義と整域性には、2026-12-02に本文確認した Stacks Project, Definition 10.60.10, Tag 00KU, https://stacks.math.columbia.edu/tag/00KU 、Lemma 10.106.2, Tag 00NP, https://stacks.math.columbia.edu/tag/00NP を用いる。新規性と形式証明は未確認。

`sections/head_linear_resolutions.tex:prop:first-serre-linear-injectives` は四頂点の有向basic代数と Ext^{<3}(DB,B)=0 のみから、単射加群の最小射影分解の第p項がP_pの直和であることを直接証明する。Koszul性を仮定せず、標準二窓のhead縮約へ適用するときに `two_window_ext.tex:prop:two-window-ext-complex` の仮定を使う。head条件が第一Serre純粋性の十分条件ではないBoolean例は `scripts/check_head_linear_resolutions.py` がQ上の階数(4,56,137)とExt次元(0,0,7,63)で検証する。これらの一般命題の新規性は未確認である。

二進型の有理標本については `research/notes/binary_serre_detection.tex` に具体入力・証明書の論理・独立な成長上界を置く。元の非縮約表示から第一反復の全16成分と32個の微分積をQ上で再確認し、別途、保存証明書と独立に有理数核を生成して非境界性を検算した。現行の一括再現は `python3 scripts/check_binary_first_failure.py` であり、head条件、第一反復、内部次数7未満の第二反復三成分、保存済みの原始整数核証明書を元の有理入力から検証する。終点1の項次元(40,300,700,560)・厳密階数(40,260,439)より Ext²=1、Ext³=121、最初の不純反復は2。主原稿 `prop:binary-first-serre-failure` は `thm:cut-serre` の向きと添字を明示して dim Tor^E_{6,7}(S₂,DS₁)=1、および内部次数7未満の全非対角Torの消滅を導く。第二反復の全成分表と後続反復は未計算であり、この最小性の証明には不要である。

## 楕円商による全有限固定証明書への障害

`sections/elliptic_quotient_filtration_obstruction.tex` に多項式成長と強連結成分による抽象障害、有限Tor幅の楕円商への導来制限、楕円曲線上の非周期性、四次元Sklyanin例への適用を証明した。既知AS性を利用する方法の反例であり、新しいAS枝の認定ではない。四辺有限残余の被覆や一般の有限認識の不存在を結論しない。`research/notes/elliptic_skew_certificate_obstruction.tex` は独立の半線形行列成長補題と条件付き商障害を保持する。両障害の文献上の新規性は未確定。同じ主節に、三固定加群と楕円曲線上の点加群族による実filtration証明書を構成する。これは既知AS性と中央正則列を利用した実現であり、任意の候補に対する無仮定の認識ではない。実列の証明は本文、16個・224個の因子とCartan次元の検算は `scripts/check_derived_filtration.py` に置く。

2026-12-01に次の本文を確認した。

- Smith–Stafford, *Regularity of the four dimensional Sklyanin algebra*, Compositio Math. 83 (1992), 259–289, https://numdam.org/item/CM_1992__83_3_259_0.pdf 。§2.10–2.13の複素トーラス上の移動、§3.2の積規約、Corollary 3.9の中央二次商、Theorem 5.4(iii)の正則列、Theorem 5.5のKoszul・AS・noetherian domain性を用いる。
- Bocklandt–Schedler–Wemyss, *Superpotentials and higher order derivations*, J. Pure Appl. Algebra 214 (2010), 1501–1522, doi:10.1016/j.jpaa.2009.07.013, https://arxiv.org/pdf/0802.0162 。Proposition 7.1の捩れのないsuperpotentialと四次元Calabi–Yau性を用いる。
- Orlov, https://arxiv.org/pdf/math/0503632 のLemmas 2.3, 2.4とCorollary 2.7。sourceの導来局所化とtilting同値を用い、target側の導来局所化を追加仮定しない。
- Artin–Van den Bergh, *Twisted homogeneous coordinate rings*, J. Algebra 133 (1990), 249–271, doi:10.1016/0021-8693(90)90269-T。書誌は著者publication listで確認したが、原論文本文は取得できていない。同値の定式化はChirvasitu–Kanda–Smith, *Maps from Feigin and Odesskii's elliptic algebras to twisted homogeneous coordinate rings*, Forum Math. Sigma 9 (2021), doi:10.1017/fms.2020.60, https://arxiv.org/pdf/1908.06525v3 の§2.3, Proposition 2.2, Theorem 2.4（AVのTheorems 1.3, 1.4を明記）の研究論文本文で照合した。右加群のΓと次数移動 σ_*(−⊗L) は本稿で直接算出し、左右規約を混同しない。

## 正規一次旗と Nakayama 軌道

2026-12-01 に Zhou–Shen–Lu, *Skew Calabi–Yau property of normal extensions*, arXiv:1709.09292v1 (2017), https://arxiv.org/pdf/1709.09292 の本文を確認した。
Definition 2.1 は右捩れの規約、Proposition 2.3(2),(3) は Nakayama 自己同型の中心性と正規正則元の固有元性、Theorem 3.1 と Proposition 3.6 は正規拡大と商の Nakayama 公式を与える。
商の自己同型は ambient なものに正規化自己同型を合成するため、第一段の保存を旗全体の保存へ延長しない。
適用仮定、一般の商の捩れ同型、有限巡回旗・五加群例、δ の極端性と周期加群必要条件、無限軌道の量子例は `research/notes/normal_flag_filtration.tex` に置く。
全反復の整数・有理数行列恒等式は `scripts/check_beilinson_filtration.py` で再現できる。実 filtration と極端性は本文の証明による。これらの応用の新規性は未確認である。


## 相対完全二次曲線と量子枝の実証明書

2026-12-01に公開一次資料の下記箇所を確認した。

- M. Reid, *The Du Val singularities Aₙ,Dₙ,E₆,E₇,E₈*,
  [著者公開ノート](https://mreid.warwick.ac.uk/surf/more/DuVal.pdf), Theorem 2.1(2), p.6。
  `sections/sectional_seventeen_common_plane_degree.tex` で、正規Gorenstein面のcrepant解消からDu Val性を使う。
  相対二次曲線、非還元繊維の埋込み、有限点での核余核比較と印数上界は本文で証明した。
- Liu–Wang–Wu, *Twisted Calabi–Yau property of Ore extensions*, J. Noncommut. Geom. **8** (2014), 587–609,
  [doi:10.4171/JNCG/165](https://doi.org/10.4171/JNCG/165), §4.1, Proposition 4.1。
  Reyes–Rogalski–Zhang, *Skew Calabi–Yau algebras and homological identities*, Adv. Math. **264** (2014), 308–354,
  [arXiv:1302.0437v2](https://arxiv.org/abs/1302.0437v2), Lemma 3.5。
  関係式の添字、Nakayama自己同型、双対化束の右捩れの向きを確認した。
- Orlov, *Derived categories of coherent sheaves and triangulated categories of singularities*,
  [arXiv:math/0503632v3](https://arxiv.org/abs/math/0503632v3), Corollary 2.7。
  Yekutieli–Zhang, *Serre duality for noncommutative projective schemes*, Proc. Amer. Math. Soc. **125** (1997), 697–707,
  [doi:10.1090/S0002-9939-97-03782-9](https://doi.org/10.1090/S0002-9939-97-03782-9), Lemma 4.1, Theorem 4.2, Corollary 4.3。
  既知のnoetherian AS正則量子多項式環のtilting同値とSerre関手へ適用する。
  正確な書誌・公開本文・適用規約と四加群構成の全証明は `research/notes/quantum_filtration.tex` にある。

曲線上の二行判定と奇theta特性の固定束の族は本文・ノートに直接導出を置き、後者の行列式を
`python3 scripts/check_genus_two_pencil_examples.py` で厳密に検算した。
既知一般論や量子正則族の新規性は主張せず、新しい応用・障害例の新規性も未確認である。

## 種数二の導手・切断表示と有限加群証明書

本文 `sections/sectional_seventeen_genus_two_common_criterion.tex` と
研究ノート `research/notes/genus_two_finite_conditions.tex`、`research/notes/beilinson_filtration.tex` の入力。
2026-12-01に該当箇所を確認した。

- D. Ferrand, *Conducteur, descente et pincement*, Bull. Soc. Math. France **131** (2003), no.4, 553–585,
  [doi:10.24033/bsmf.2455](https://doi.org/10.24033/bsmf.2455)、
  [本文](https://www.numdam.org/item/10.24033/bsmf.2455.pdf)。
  Theorem 2.2(iv), pp.559–560 の有限射影加群の貼合せを線束へ、Theorem 5.4, p.570 を有限導手上のpinchingへ適用する。
- L. Battistella, *Gorenstein curve singularities of genus three*, Ann. Univ. Ferrara **70** (2024), 655–680,
  [doi:10.1007/s11565-024-00495-8](https://doi.org/10.1007/s11565-024-00495-8)。
  §2.3.1のRosenlicht留数条件・完全対合、§2.3.2式(2)のSerre導手長判定を本文確認。
  L. Battistella and S. Bozlee, *Hyperelliptic Gorenstein curves and logarithmic differentials*,
  [doi:10.1017/fms.2024.76](https://doi.org/10.1017/fms.2024.76)、Corollaries 3.7–3.8、式(3.8)でも
  導手長2δ・留数条件・双対化束の引戻し公式を確認した。
  五つの有限代数型とunit付き階数条件は本ノートで直接導出する。一般論の新規性は主張しない。
- A. Beauville, *Determinantal hypersurfaces*, Michigan Math. J. **48** (2000), 39–64,
  [著者公開本文](https://math.univ-cotedazur.fr/u/beauvill/pubs/det.pdf)。
  Proposition 1.2, p.40、Theorem A, p.41、Theorem B, pp.44–45。
  整平面八次上のtorsion-free ACM層と値O(6)の対称完全対合へ、d=8,t=−2でTheorem Bを適用する。
  十二行乗法の同型から四つの二次関係を得る部分は本文に証明した。
  平面上の表示と三空間への持上げ・二十印・AS正則窓の実在は別である。
- A. A. Beilinson, *Coherent sheaves on Pⁿ and problems of linear algebra*,
  Funct. Anal. Appl. **12** (1978), 214–216,
  [doi:10.1007/BF01681436](https://doi.org/10.1007/BF01681436)、
  [原著と本文リンク](https://www.mathnet.ru/rus/faa2009)。
  ロシア語原著pp.68–69のLemma 2と§4の同値定理・対角のKoszul解消を確認。
  Stacks Project [Lemma 30.8.1, Tag 01XS](https://stacks.math.columbia.edu/tag/01XS)で必要な射影空間の消滅、
  [Lemma 57.4.1, Tag 0FY7](https://stacks.math.columbia.edu/tag/0FY7)でSerre関手を確認した。
  OからO(3)までのtilting束と右加群規約で、逆Serre[3]はO(4)の捩りに対応する。

短証明の論理点検と公開一次資料の該当箇所確認を行った。既存分類の全依存・全計算の再監査、
形式証明、人間の確認、新規性の確定は行っていない。

## 有限認証の可構成性と相対切断束の補題

研究ノート `sec:as-constructible-cutoff`、`sec:period-one-atlas-transfer`、
`sec:genus-two-relative-plane-bundle` に対応する一次資料（2026-12-01確認）。

- Stacks Project, [Lemma 5.23.2, Tag 0901](https://stacks.math.columbia.edu/tag/0901)：spectral spaceのconstructible topologyのコンパクト性。
  [Theorem 29.23.3, Tag 054K](https://stacks.math.columbia.edu/tag/054K)：有限表示射の像の可構成性。
  二窓空間上のbar複体の開性と合わせた同値補題は研究ノートに証明した。
  固定体の閉点集合だけにコンパクト性を適用しない。
- J. McCullough and A. Seceleanu, *Quadratic Gorenstein algebras with many surprising properties*,
  [arXiv:2004.10237v2](https://arxiv.org/pdf/2004.10237), Theorem 5.1（PDF p.10）。
  任意の整数α≥2について、二次Artin Gorenstein代数の剰余体の解消がちょうどα段まで線形で、その後非線形になる。
  本文のidealizationからHilbertベクトルは(1,14,14,1)。四頂点14641型内の反例としては用いない。
- Bhatoy–Ingalls–LaRoche–Nookala, [arXiv:2511.08390v1](https://arxiv.org/html/2511.08390v1),
  Remark 2.11, Questions 2.12–2.13：Frobenius性とKoszul性の区別、(1+t)^4での有限条件の問い。
  この版での問題設定を確認したもので、後の未公表研究の完成状態を文献から推測しない。
- O. Fujino, *Kawamata–Viehweg vanishing theorem*,
  [著者公開ノート](https://www.math.kyoto-u.ac.jp/~fujino/kawamata--viehweg2.pdf),
  2009-07-22, Version 1.04, Theorem 0.1。
  滑らかな標数零の模型でnefかつbigな整数因子への消滅を使い、Lerayにより相対R¹の消滅を得る。
  適用因子は弱五次面上の2P+(n+1)Mで、中心の吹上げ後には評価の基本変形を使う。
  特異繊維の被約性は追加しない。

これらの補題の導出を今回点検した。nc-p3の全証明、関連計算の全件再実行、形式化、新規性の確定を意味しない。

## 標準型外の変形障害例に使うヘリックス定理

Izuru Mori and Adam Nyman, *A categorical characterization of quantum projective Z-spaces*,
著者公開原稿 [regV8.pdf](https://faculty.nymana.wwu.edu/regV8.pdf)。
定義4.2（一般AS正則性）、5.22（幾何的ヘリックス）、定理6.4（ampleな充満幾何的ヘリックスからASF++正則代数）、
定理6.5（Noether性）、§4のASF++からASへの含意を本文で確認。
この原稿の書誌について未確認の掲載誌・巻頁は補わない。

研究ノート「1周期性と変形連結性」では、P1×P2の外積Beilinson列と反標準捩りから
大域次元4・Gorenstein parameter 6の例を得る。
隣接Hom次元6,3,3,0,3,3の不一致は、添字を固定した成分ごとの有限局所自由な変形で保持される。
これは既知定理の適用による標準14641型の外の例であり、nc-p3の主問題の解決でも新規性の主張でもない。

## 有限中心化拡大に沿うNoether性の降下

Formanek–Jategaonkar, *Subrings of Noetherian rings* の有限中心化拡大に対する降下を使う。包含 $R\subset S$ で、$R$ を中心化する有限個の元が $S$ を右 $R$ 加群として生成するとき、右Noetherな $S$ から右Noetherな $R$ が従う。反対環で左も同様である。原稿ではtrace環から素商へ、また離散付値環上のtrace環から経路格子へ適用する。双方とも生成係数は拡大環の中心にある。[相対格子での適用](../sections/main_regular_specialization.tex)

## 現行プロジェクトと確認範囲

主原稿は `papers/nc-p3.tex`、証明の対応表は `research/STATE.json`、検証対象のcommit・コード・実行結果は `research/validation.json` に集約する。
この文書は有効な一次文献、利用箇所、外部依存と未確認点を記す。旧版の取得経緯や先端履歴は蓄積しない。

以下の既存文献の「確認済み」は以前の本文確認記録を含み、今回すべてを再監査したという意味ではない。
現行の像・ファイバー計算の直接入力は、下記のtwist・量子多項式の判定と、
滑らかなSklyanin代数の正則性・graded同型・自己同型群である。
中央拡大の既知結果と今回の全gradedファイバー計算の射程も分けて確認した。
各資料について本文確認と要旨・書誌確認を区別する。

## as4依存索引の利用規則

この文書の以下の短いリストを、nc-p3の通常の研究で使う**唯一のas4入口**とする。
as4のAGENTS.md、全研究ノート、全リポジトリ、過去の履歴を起動時に読む必要はない。
対象命題との重複、適用範囲の確認、具体的な新進展への対応が必要なときだけ
対応するファイル・定理・検証コードを限定取得する。
固定blobは**確認済みの版を指定**するもので、as4の現在の先端が同一であることを保証しない。
最新のas4確認は具体的な依存に影響するときのみ行い、今の分類作業を中断して全件同期しない。
索引の各依存は「結果・仮定・参照先・確認状態・nc-p3での用途」を短く記録する。
既存の証明・コードを無断で全複製せず、必要なら適用箇所だけ再検証する。
as4のCodex指示はnc-p3の実行指示ではない。

### graded由来の像・ファイバー・成分のための分類入力

資料確認日：2026-12-08。参照版は as4 commit
`57f6b7e615d4b97135d688f11752f98841d9eb6f` に固定する。
以下は **必要な入力を採用するための所在と確認課題** であり、as4全体の独立監査や
nc-p3の像・ファイバー・成分分類の完成を宣言するものではない。

| 用途 | 固定版で参照するpath・label | nc-p3で確認する条件・残る義務 |
| --- | --- | --- |
| 対象と入力の入口 | `research/CLASSIFICATION.md` | 連結・局所有限・次数一生成、標数零、AS次元4、Hilbert級数と標準14641型の対応、graded同型の規約を照合する。 |
| 外部分類からの被覆移植 | `research/proofs/GLOBAL_CLASSIFICATION_ATLAS.tex`、`thm:global-classification-atlas` | 対象と許容係数域を確認して、nc-p3ノート `sec:period-one-atlas-transfer` の被覆仮定へ接続する。代数閉拡大体を含む量化、全次数正則性、twist規約を確認する。 |
| 選択した係数族の直接証明先 | `research/CLASSIFICATION_ATLAS.csv` と当該行が指すTeX | 必要な一族から関係平面・例外値・全許容域を確認する。表の参照数を係数族・同型類・target成分の個数としない。 |

固定出典：
[分類入口](https://github.com/uedakazushi/as4/blob/57f6b7e615d4b97135d688f11752f98841d9eb6f/research/CLASSIFICATION.md)、
[被覆原稿](https://github.com/uedakazushi/as4/blob/57f6b7e615d4b97135d688f11752f98841d9eb6f/research/proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)、
[係数族の参照表](https://github.com/uedakazushi/as4/blob/57f6b7e615d4b97135d688f11752f98841d9eb6f/research/CLASSIFICATION_ATLAS.csv)。
被覆原稿のblobは `77297186b69a9374ecba00dc3d3c93ae7355afd2`。
今回の確認は入口と定理の記載・適用範囲の読取りであり、全係数族の抽出・全証明の再点検・計算再実行ではない。

定理本文の対象・全許容係数でのAS性・一回の通常右自己同型twistによる被覆を再確認した。
標準Koszul対象はその対象範囲に入り、各標数零代数閉拡大体にも同じ定理を適用できる。
ただし全終端証明・全係数域の独立監査は未実施であり、source成分数はこの入力から採用しない。
nc-p3の純平方で得た16根の4/12分割と二つの17次元graded成分は、
公開済みのnc-p3内部定理と新しい有限計算から独立に証明しており、private係数表を使わない。

機械可読atlasのstatusだけから、全係数域の抽出完了や被覆を認定しない。
必要な行のTeXを正本として、利用した係数域と未確認部分を各結果の依存情報に記す。
通常の自己同型twistがindexed像で消える直接計算は既存ノートにあるが、
異なる終端間のindexed同一視、一般のtwisting system、全一移動構造の分類は別の義務である。
sourceの関係閉包の成分数をtargetの成分数へ移さない。

as4はアクセス権を要する外部入力であり、非公開の係数表・証明本文を本repoへ転載しない。
アクセス不能なら当該入力を未確認とし、内部の `as4-fiber-model`、既知例の全根、
`as4-component-incidence` を進める。未取得を依存充足とせず、共有範囲を変更して解決しない。

### 十二成分の外を調べる選択入力

2026-12-09に固定commit `57f6b7e615d4b97135d688f11752f98841d9eb6f` のatlas先頭行から `research/proofs/SCALAR_QUARTER_ALL_BASES_COMPLETE.tex`、`SCALAR_QUARTER_NONEMPTY_AND_THREE_BASE_SPECTRA.tex` の帰着範囲を限定取得した。次の直接対象は `research/proofs/SCALAR_QUARTER_THREE_COMMUTATORS_COMPLETE.tex`、`thm:scalar-quarter-three-commutators-complete`。スカラー中山の原始四乗根と指定交換子次元の全graded表示に関する定理文・証明冒頭を確認した段階で、全証明・全次数AS入力の独立監査ではない。選択表示を量子部分または二平方Ore族の原始四乗根値と照合し、そのindexed像が既知成分に入ることを確認した。外部分類の全被覆の独立監査とは区別し、私有係数表は本repoへ転載しない。新しい十二成分下界の証明はこの入力に依存しない。検索が示す新しいas4先端は採用せず、取得は上記固定版を用いた。

次の限定入力は同固定版の `research/proofs/SCALAR_QUARTER_TWO_COMMUTATORS_COMPLETE.tex`、`thm:scalar-quarter-two-commutators-complete`。定理文と分岐概要を読んでSegre層を選んだ。直接係数先 `research/proofs/SCALAR_QUARTER_SEGRE_COMPLETE.tex`、`thm:scalar-quarter-segre-complete`（blob `1d21ec809cd01741a5e76b0d204d5cb5972482c5`）を全文取得し、全量子パラメータの三角積と追加代表の六関係に対する右twistを厳密比較した。両符号は同じindexed像へ移り、公開行列Ore三成分族のWalsh外部分をちょうど与える。外部層の被覆自体は固定定理を採用し、独立監査とはしない。非公開の係数表・証明は転載しない。再現操作と依存境界は `research/notes/graded_image_fibers.tex:prop:selected-segre-indexed-image` に記す。

次の限定入力は同固定版の `research/proofs/SCALAR_QUARTER_CONIC_OUTSIDE_COMPLETE.tex`、`thm:scalar-quarter-conic-outside-complete`（blob `23cc1c4e1d24e106678b807b21a92d1781ff5b1c`）。定理と全証明を取得し、両符号の全通常母数と追加Jordan類の六関係を右twistで公開行列Ore族・円錐曲線収縮族へ厳密比較した。全像がOre62成分に入る。外部層の全被覆は固定定理への依存で、独立監査ではない。再現操作は `prop:selected-conic-outside-image`。非公開係数表を保存していない。

二交換子層の残る直接入力は同固定版の `research/proofs/SCALAR_QUARTER_TANGENT_LINE_COMPLETE.tex`、`thm:scalar-quarter-tangent-line-complete`（blob `fd9f0e01d23fd793ddcb744a9cb60782b420142b`）と `research/proofs/SCALAR_QUARTER_INTERSECTING_LINES_COMPLETE.tex`、`thm:scalar-quarter-intersecting-lines-complete`（blob `d72691c6d5daf071dd85e7fa34d84c4bcf43495b`）。各冒頭83行の定理・係数域・証明冒頭を確認し、追加四代表を両符号で右twist・全六関係により公開族へ厳密比較した。接線Pは行列Ore、残り三代表は内的Ore量子収縮へ移る。四代表はいずれも二変数Hamiltonian中心PBW族へ移る。統合定理 `thm:scalar-quarter-two-commutators-complete`（blob `40d7a36c81b2a65211f925a01dae3b6c2321ad44`）の四行を合わせ、全源像が量子60とOre62の和に入る。外部被覆の独立監査とはしない。再現操作は `prop:selected-two-commutator-component-cover`、非公開係数表は転載しない。

次の一交換子統合定理 `research/proofs/SCALAR_QUARTER_ONE_COMMUTATOR_COMPLETE.tex`、`thm:scalar-quarter-one-commutator-complete`（blob `d3e38de27f00beac7d1d6d3a902b8137c1597070`）を全文、正次元基点の `SCALAR_QUARTER_POSITIVE_DIMENSIONAL_BASE_COMPLETE.tex`、`thm:scalar-quarter-positive-dimensional-base-complete`（blob `ba15a1f01c3bc873dd5067e1969f63d21409870a`）を冒頭85行取得した。一辺支持の `research/proofs/SCALAR_QUARTER_EDGE_COMPLETE.tex`、`thm:scalar-quarter-edge-complete`（blob `2740a55a4d62bbd00edefdff6d03b978256bb7a8`）を全文取得し、指定した行列族と追加類の直接定理へ進んだ。正次元統合定理は残る部分も確認し、全七行の像を既知成分へ含めた。有限基点の統合定理 `research/proofs/SCALAR_QUARTER_FOUR_INDEPENDENT_POINTS_COMPLETE.tex`、`thm:scalar-quarter-four-independent-points-complete`（blob `d3ca92747e22ec94de90d1565594403de15747b2`）を全文確認した。全七行の像を量子60・反転74・負64の三成分で被覆した。有限三点・二点層を次に扱う。

### 採用した滑らかなSklyaninの分裂族

同じ固定commitの中心cubic層から、公開表示を持つ `D=S(a,b,c)[w]` を選ぶ。
許容域は `abc≠0`、`(a³+b³+c³)³≠27a³b³c³` であり、特殊なj値や非零2等分点を除外しない。
固定入力の直接所在は次の三箇所で、2026-12-07に定理の記載・適用範囲を確認した。

- [CY_COMPLETE.tex](https://github.com/uedakazushi/as4/blob/57f6b7e615d4b97135d688f11752f98841d9eb6f/research/proofs/CY_COMPLETE.tex), `thm:cy-complete` の中心層。blob `c490fe1d09dae1ced2b7a4be19a85745cabb98c1`。
- [TERMINAL_FAMILY_PRESENTATIONS.tex](https://github.com/uedakazushi/as4/blob/57f6b7e615d4b97135d688f11752f98841d9eb6f/research/proofs/TERMINAL_FAMILY_PRESENTATIONS.tex), `prop:cy-central-terminal-unified`。blob `90cb456b5a79ccdcdeb105978b7959f09ff8bb90`。
- [CY_THREE_COMMUTATORS_REDUCTION.tex](https://github.com/uedakazushi/as4/blob/57f6b7e615d4b97135d688f11752f98841d9eb6f/research/proofs/CY_THREE_COMMUTATORS_REDUCTION.tex), `thm:cy-three-alpha`。blob `17e6df7f4eab519ca805b3b3399f1ed122d7935d`。

これは採用する一族の所在確認であり、非公開係数表・証明本文の転載、as4全被覆や全母数計算の監査ではない。
この族の全次数正則性は公開一次資料の三次元Sklyaninの定理と、一変数多項式環との分解能のテンソル積から独立に証明する。
従って `thm:global-classification-atlas` の被覆や一般の中心拡大の有限階数条件を、この一族のAS正則性の仮定としない。
この分裂族から一般の中心PBW持上げへ進む際は、nc-p3既存の `thm:regular-normal-linear` と
`cor:sklyanin-central-classification` を直接入力とし、外部as4の新たな係数表・被覆を借りない。
量子像との区別、全indexed同型、全gradedファイバーはnc-p3側の直接証明に委ね、
外部のgraded分類だけから結論しない。全像の被覆、異なる残余族との重複、対象側の全既約成分は別の未解決問題である。

## as4から再利用する結果

`uedakazushi/as4/research/z_periodicity/papers/as4_z_periodicity_ja.tex` の本文blob SHA：
`cc475fae425a23a02fd8559e403ad2ec375302f3`（2026-11-15再確認）。

参照： https://github.com/uedakazushi/as4/blob/main/research/z_periodicity/papers/as4_z_periodicity_ja.tex

- 原稿前半の局所Frobenius・4周期性の議論：有限Koszul解消・左右AS双対性からのFrobenius性と4周期性。現行論文でもtrace構成を説明する。
- 2周期族の関係式・PBW表示・二次双対・対合行列を与える箇所：2周期PBW族、全λの基底、二次双対、完全対合。上記固定blobの本文に所在。
- 2周期例の非1周期性を扱う箇所：五根配置を使う非1周期性。λ=1で最小周期2。計算で恒等候補が失敗することだけとは異なる。
- 最小周期4の例と平坦族も同原稿を参照するが、今回その全証明・全計算を再実行したわけではない。

基礎原稿は私的・未査読、新規性未確定。現在の本研究の新規成果として再宣言しない。
この索引は上記の固定入力の確認状態を記すものであり、as4全体の現行の完成状態を宣言しない。
外部graded分類の有限被覆が利用できる場合の一般的な移植原理は研究ノート
`sec:period-one-atlas-transfer`に置く。個別の未公開係数・証明の採用では共有範囲を別途守る。

必要に応じて参照する既存資産のblob：
`research/z_periodicity/code/verify_periodicity.py`: `e4b1a5bb8306260aee67a5bc7d556d388d5e7b77`。
`research/z_periodicity/README.md`: `f353f3868c1b2aa86de577480104b7ccb5901fbf`。
これらは以前確認された参照識別子であり、今回の全コード実行を意味しない。巨大なリポジトリ全体を複製しない。

## gradedファイバーの有限化の入力

`sections/four_window.tex` の `thm:finite-projective-graded-fiber` は、既存 `thm:canonical-four` の頂点スカラーによる標準化と `lem:one-shift-scalar-gauge` に依存する。Frobenius自然性から全整数の同型の射影四周期性を得て、全gradedファイバーを有限四窓の全軌道へ移す。`cor:torus-graded-fiber` はトーラスの格子と四乗ノルムによる直接の帰結であり、外部as4分類・Noether性・domain性を新たな仮定にしない。

Sierraの一次PDF [arXiv:math/0608791v3](https://arxiv.org/pdf/math/0608791) の Proposition 3.3（PDF第6頁）、Proposition 4.2（第8–10頁）、Corollary 4.4（第10頁）を2026-12-07に確認した。一移動からのcompression、principal mapと一般twisting systemの対応、付随Z代数同型とtwistの同値は既知であり、新規結果としない。今回の全軌道の有限射影四窓への還元そのものの先行性は未確定。

Cooney–Grabowski, *Automorphism groupoids in noncommutative projective geometry*, [arXiv:1807.06383v4](https://arxiv.org/html/1807.06383v4), Definition 1 と Theorem 28 を2026-12-07に確認した。対象はNoetherian domainかつMoriの意味でgeometricな非可換射影空間で、point-schemeの自己同型coset、制限核の無限列、射影基底変更からtwistを記述する。これらの仮定を一般標準14641対象へ追加せず、同定されていない群oidを同一視しない。

同論文 Example 30 末尾の、一母数量子P²の全twistが多重パラメータ量子族内に留まるという記述は、本稿の入力に用いない。原典の当該箇所を確認し、別に三生成元の規約 x_b x_a=q x_a x_b (a<b) で、σ=(012)、g_i=P_σ diag(1,1,q^(-2i)) が全整数上の二次関係を保つことを直接照合した（例えばq=2）。その根の再構成では内在的な三座標頂点を点対応が巡回し、量子族の各頂点固定とは異なる。この尽くしの記述との不整合を留意点として保持し、Definition 1 / Theorem 28 の確認範囲や、本稿の四変数の独立証明と区別する。

M. Matsuno, *Twisted algebras of geometric algebras*, [arXiv:2205.00723v1](https://arxiv.org/pdf/2205.00723v1) (2022-05-02) の Definition 2.5（PDF第3頁）、Definition 3.1・Lemma 3.3・Theorem 3.5（第6–7頁）を2026-12-07に一次本文で確認した。体は標数零の代数閉体。geometricとは点対応が自己同型のグラフであり、そのグラフに消える全二次式から関係空間を回収できるという二条件である。Theorem 3.5は全twistを M(E,σ)、通常のgraded自己同型によるtwistを Z(E,σ) で記述する。前者は全整数反復について射影延長を要求し、後者は点対応との可換性を要求する。両者を同一視しない。三次元AS正則代数への具体的応用は本稿の四次元量子窓の全分類の直接入力にしない。出版版の頁・定理番号との照合は行わず、確認したarXiv版へ引用を固定する。

等調和五直線型の点の全ファイバーは `sections/isolated_split_component.tex:thm:isolated-split-graded-fiber`。直接入力は `split_bell_locus.tex:thm:split-bell-locus` の全射影安定群と分解保持一移動、および `frobenius_tensor.tex:thm:frobenius-tensor-reconstruction` の同変対応である。全安定群の有限成分排除の論証を読み、六次体上96元の比較とmod109の補助階数を再実行した。全母数のAS性は元のindexed代数との同型から従い、有限次数の実験で代用しない。具体的ファイバーの新規性の網羅確認は未実施。

## 量子多項式同士の既知判定と全ファイバー

J. Vitória, *Equivalences for noncommutative projective spaces*, [arXiv:1001.4400v3](https://arxiv.org/pdf/1001.4400v3) (2011-03-14) の Introduction（PDF第1頁）、Theorem 2.5（第4–5頁）、Remark 2.6（第5頁）を2026-12-07に一次本文で確認した。仮定は標数零の代数閉体と非零の量子交換係数であり、一般パラメータ・根の一の除外はない。Theorem 2.5は、二つの量子多項式代数のgraded加群圏の同値、変数置換と対角係数比によるパラメータ変換、巡回 q-number の一致などの同値を述べる。Remark 2.6は三角積だけで十分であることを示し、固定した一頂点を含む三角積へも縮約する。出版情報を推測せず、引用キー `VitoriaQuantum` はこのarXiv版へ固定する。定理・証明の関連箇所を確認したが、同論文全体の独立監査は行っていない。

`sections/quantum_indexed.tex:thm:quantum-indexed-all` と `cor:quantum-torus-normal-form` は、Sierraの付随Z代数との対応を介したこの既知結果の四変数具体化である。点対応の支持を0・1・2・4面に分ける本文の直接証明を保持し、族内判定自体の新規性は主張しない。固定した `check A(q)` の全gradedファイバーは量子族外の根も含むため別問題であり、全射影indexed自己同型群と移動自己同型の捩れた共役を用いて計算する。通常twistだけによる尽くし、群oid・stackの同値、全AS対象の被覆を族内定理から結論しない。今回の具体的な全ファイバー計算の新規性は未確定である。

## 滑らかなSklyanin商の中心PBW拡大と全ファイバー

以下は2026-12-07に一次本文の指定箇所を確認した。体は標数零の代数閉体とする。

- N. Iyudu and S. Shkarin, *Three dimensional Sklyanin algebras and Gröbner bases*, J. Algebra 470 (2017), 379–419, DOI https://doi.org/10.1016/j.jalgebra.2016.08.023 。[arXiv:1601.00564v2](https://arxiv.org/pdf/1601.00564v2), Theorem 1.1（PDF第4頁）は全係数でのKoszul性と、少なくとも二係数が非零かつ三つの三乗が全て等しくない場合の多項式Hilbert級数を与える。Corollary 6.1（第21頁）は同じ領域のCalabi–Yau性を述べる。上の滑らかな開集合はこの正則域の部分であり、滑らかさを一般のAS正則性の必要条件とはしない。
- A. Itaba and M. Matsuno, *Defining relations of 3-dimensional quadratic AS-regular algebras*, [arXiv:1806.04940v2](https://arxiv.org/pdf/1806.04940v2)。Theorem 2.8（PDF第5頁）はgeometric代数のgraded同型を射影点対応の共役で判定する。Theorem 4.12・Lemma 4.14（第17頁）は、flexを原点とする `Aut(P²,E)=E[3]⋊Aut(E,0)` と `e∉E[3]` を与える。Theorem 4.16（第18頁）の純平行移動の場合は `q=γ(p)`、`γ∈Aut(E,0)` であり、3等分点の追加はない。追加の3等分点を許すgraded Morita比較（Theorem 4.20）とは区別する。関係式はLemma 4.8、Hesse自己同型の行列はTheorem 4.6を確認した。全Type ECの表示がAS正則という主張ではなく、Remark 4.10の注意を保つ。
- M. Matsuno, *A Complete Classification of 3-dimensional Quadratic AS-regular Algebras of Type EC*, Canad. Math. Bull. 64(1) (2021), 123–141, DOI https://doi.org/10.4153/S0008439520000302 。[出版社PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AAD58B46D3AA865D430F24A2852DF91F/S0008439520000302a.pdf/a-complete-classification-of-3-dimensional-quadratic-as-regular-algebras-of-type-ec.pdf), Lemma 2.14（128頁）、Table 1（134頁）、Lemmas 4.5–4.6（138頁）、Proposition 4.7（139–140頁）を確認した。`Γ_e={γ∈Aut(E,0):γ(e)=e}` は1、C2、C4だけで、C2は非零2等分点、C4はj=1728の特別な2等分点に現れる。j=0でもe∉E[3]のためC3/C6は現れない。射影graded自己同型群 `E[3]⋊Γ_e` と全GL3逆像を区別する。行列の持上げから得るHeisenberg中心拡大・有限群の共役計算は本文で直接行う。
- L. Le Bruyn, S. P. Smith and M. Van den Bergh, *Central extensions of three dimensional Artin–Schelter regular algebras*, Math. Z. 222 (1996), 171–212, DOI https://doi.org/10.1007/PL00004532 。[著者公開の出版版PDF](https://sites.math.washington.edu/~smith/Research/Central-extns.pdf), Definition 3.1.1（180頁）の同値は商への写像を指定する。Theorem 3.1.3（181頁）が正則中央拡大の条件、Theorem 3.2.6（185–186頁）がgeneric Type Aの中央PBW拡大の5次元分類であり、generic仮定を全滑らかな域へ広げない。Proposition 4.3.3（197–198頁）とLemma 4.3.8（201頁）は `S[w]` の被約点支持を記述する。Proposition 4.2.5（193–194頁）とRemark 4.3.6（200頁）は非被約点グラフからの関係回収と、被約支持だけでは回収できないことを区別する。

既存 `sections/regular_normal_linear.tex:cor:sklyanin-central-classification` と `sections/plane_cubic_point_graphs.tex` は、滑らかな商を固定した全中央PBW持上げと点グラフを扱う。`thm:sklyanin-split-indexed` と `thm:sklyanin-split-graded-fibers` は分裂点 `check(S[w])` の全indexed同型と全graded表示を具体化する。被約支持 `E⊔{v}` からblock diagonalの必要性を得た後、十分性と全整数上の行列の定数性は実際の関係式から証明する。頂点の成分は長さ8の非被約完全交叉であり、点スキームを被約な曲線と一点の和と呼ばない。全gradedファイバーの9・6・6本の一次元トーラスへの分解、特殊値の共役、graded自己同型群までを、三次元の既知判定および中央PBW拡大の分類と分ける。

全非分裂PBW係数への拡張の正本は、同節の `prop:sklyanin-central-equivariant-slice` と `thm:sklyanin-central-pbw-full-fiber`。直接入力は上記PBW判定・全次数正則性と `thm:elliptic-central-line` の正則正規一次直線列の一意性である。有限theta群による平均で持上げ変更の像の不変補空間を選び、`α'=α−D(e), β'=β+e∘α−Q(e)` の二次補正を保って標準化する。これにより `Aut_gr(S)` の作用は重み−1・−2の線型作用となり、標準化係数の安定群 `K` と各矢のスカラーから全indexed自己同型が得られる。通常共役類が全gradedファイバー、`G_m×C_K(f)` が各根の全graded自己同型群である。この議論は中心文字が中心的でない根も含む。

`prop:central-pbw-finite-root-enumeration` は、非零の標準化係数について射影群の各元に高々二つのスカラー持上げを試す全母数判定で、検査前の候補は高々72個である。`thm:central-pbw-twelve-bound` はHeisenberg交換子から射影平行移動部分の次元を高々1に制限し、`α≠0` で `|K|≤6`、`α=0,β≠0` で `|K|≤12` を証明する。`ex:central-pbw-twelve-sharp` の `S(1,1,2)`、`α=0`、`β(r_i)=1` は `K=C2×S3` で位数12を達成するが、共役類すなわち全graded表示は六つである。群位数の鋭い上界とファイバーの類数を同一視しない。

今回、同変補空間、βの二次補正、全整数の行列の定数化、根の共役と自己同型、有限上界と位数12の例の論証を独立に点検した。有限候補による必要十分な判定は全母数に適用できるが、全安定群型の出現する係数層の一覧は未完成である。補空間は固定した商ごとに選び、任意基底上の族に一つの補空間が存在することや群oid・stackの同値を主張しない。本文にある証明・独立論理点検・専用の厳密計算・組版の状態を分ける。具体的な全ファイバー結果と有限上界の新規性は未確定である。

## 三次曲面鉛筆型・楕円八次被覆型の全形式環

正本は `sections/central_pbw_components.tex`。sharp点の二隣接階数条件のSchur二次障害は `J=(ya,yc,b.c)`。二次計算だけで全形式環と同一視せず、既知楕円八次被覆型の次元下界14と実際のPBW7族から全初期イデアルを確定する。両対称化の唯一の可逆symmetrizerを単元minorで回収し、形式的Morse補題で反転枝を9自由変数と階数6二次錐へ同定する。交叉の実PBW六変数部分を使って二枝のイデアルの共通部分を全イデアルと同定し、交叉のグラフを二次式を保つ三角形変換で直して全形式環を `k[[u,a,y,b,c]]/J` とする。有限安定群作用の同時標準化・粗商の同型を含めない。

直接入力は `reversible_component.tex:thm:reversible-component; cor:reversible-quadratic-cone; cor:reversible-generic-period`、`clifford_complete_deformation.tex:cor:clifford-original-as-neighborhood`、`frobenius_tensor.tex` の有限Frobenius・対称CI・対称化判定、`clifford_rank_slice.tex:lem:ci-tensor-centroid-scalar; lem:dual-artin-flatness`、`local_moduli.tex:lem:relative-four`、`bisymmetric_finite_path_test.tex:thm:bisymmetric-two-length-test`。sharp点の全局所環を旧C0点の局所環から推測していない。五次交叉零は単元minorによる分裂単射を使い、核への中山補題だけで処理しない。2026-12-07に新証明とこれら直接入力を点検したが、古い深い依存全体の再監査ではない。

大域への降下に用いる既知の可換環論は The Stacks Project Authors, *The Stacks Project*, [Proposition15.53.3,Tag07QW](https://stacks.math.columbia.edu/tag/07QW)（体上有限型のexcellent性）、[Lemma15.53.5,Tag07QV](https://stacks.math.columbia.edu/tag/07QV)（quasi-excellentからNagata）、[Lemma15.44.1,Tag07NV](https://stacks.math.columbia.edu/tag/07NV)（完備化と次元）、[Lemma15.44.4,Tag07NY](https://stacks.math.columbia.edu/tag/07NY)（正則性）、[Lemma15.44.6,Tag07NZ](https://stacks.math.columbia.edu/tag/07NZ)（Nagata局所環の被約完備化）。全て2026-12-07に一次本文を確認し、主原稿の `StacksCompletionExcellent` に正確な参照を置いた。

中央PBW飽和閉包の射影次元67・成分性は、二つの形式素枝を大域へ降下して証明する。AS開近傍はPBW側のエタール開像と、反転側の両対称化および長さ3・21の判定から別に得る。楕円八次被覆型は射影74、一般同型類14次元であり、PBW成分の一般同型類7次元と区別する。専用二コードは二次係数と両対称の恒等式を厳密検算するが、高次の貼合せ・成分性・AS性の証明を代替しない。新規性・形式証明・第三者査読は未確認。

全smooth中央PBW係数域の楕円八次被覆型逆像は `thm:central-pbw-global-reversible-intersection` で被約因子 `p=q` と決定した。全正opposite symmetrizer（非可逆行列を含む）の消去は `s≠0` で `H=dI, d(p−q)=0`、指定16次minorは `−s^15(p−q)`。閉なrank条件で必要性を得て、p=q族の既約性・sharpでの形式的包含・完備化の忠実平坦性から十分性とidealの逆包含を得る。Hesse曲線の原点 `[1:−1:0]` における点対応像 `[p:q:s]` と反転 `[X:Y:Z]→[Y:X:Z]` から、条件を商の非零二捩れとして内在化した。専用 `verify_central_pbw_global_bisymmetry.py` は全係数恒等式・minor・点対応の符号規約を検算する。退化商・s=0にはこの交叉定理を適用しない。

## 外部一次文献

1. Bondal–Polishchuk, *Homological properties of associative algebras: the method of helices*, Russian Acad. Sci. Izv. Math. 42 (1994), no.2, 219–260. DOI https://doi.org/10.1070/IM1994v042n02ABEH001536 。Koszul/Frobeniusとhelix・quantum determinantの基盤。既存の参照位置はProposition 4.1, §5。今回この論文全体の独立監査はしていない。
2. Mori–Nyman, *A categorical characterization of quantum projective Z-spaces*, Applied Categorical Structures 33 (2025), https://doi.org/10.1007/s10485-025-09806-2 ; https://arxiv.org/abs/2307.15253 。周期性・qgr・AS正則Z代数の枠組み。周期1とgradedの対応は既存版のLemma 2.20、版の番号差に注意。
3. Zhang, *Twisted graded algebras and equivalences of graded categories*, Proc. London Math. Soc. (3)72 (1996), no.2, 281–311. DOI https://doi.org/10.1112/plms/s3-72.2.281 。twisting systemの基盤。
4. Sierra, *G-algebras, twistings, and equivalences of graded categories*, Algebras and Representation Theory 14 (2011), no.2, 377–390. DOI https://doi.org/10.1007/s10468-009-9193-y ; https://arxiv.org/abs/math/0608791 。Zhang twistと付随Z代数同型の対応。大学の著者公開記録で書誌も確認。
5. Van den Bergh, *Non-commutative quadrics*, https://arxiv.org/abs/0807.3753v3 (2010); 出版版 IMRN 2011, no.17, 3983–4026（著者publication listで確認）。arXiv PDF pp.3,21、Proposition 3.3、Theorem 5.5.10、§5.6式(5.10)、Proposition 5.6.1、Proposition 6.6を比較に用いた。滑らかな楕円曲線の3パラメータ、正確な1周期条件、2周期性、graded4D ambientを混同しない。等差条件だけの記述は一般jに限定する。
6. Bhatoy–Ingalls–LaRoche–Nookala, *Some components of the moduli space of Koszul Artin-Schelter regular algebras of dimension four*, https://arxiv.org/abs/2511.08390v1 (2025-11-11)。§3.1の量子多項式、Table 2 (p.18) のCliffordのgraded HH²=9と量子多項式の6を確認。Table 2およびProposition 5.1 (p.20) はPDF画像でも確認した。Proposition 5.1を無条件の接空間判定として採用しない。尖点曲線の反例と滑らかな源を使う代替補題は現行論文・ノートに記す。

7. D. Eisenbud–F.-O. Schreyer, *Resultants and Chow forms via Exterior Syzygies*, with an appendix by J. Weyman, arXiv:math/0111040v1 (2001-11-05), https://arxiv.org/pdf/math/0111040v1 。2026-12-02にProposition 2.1(a),(c)と証明（印刷pp.9–10）を本文・ページ画像で確認した。射影空間上の正次元連接層について、Ulrich性と、支持のある一つの／全ての有限線型射影による直像が自明束となることは同値である。支持の滑らかさや支持上の局所自由性は仮定しないので、`sections/sectional_seventeen_two_quadric_disjoint_projection.tex` の特異三次元多様体上の階数一反射的層にも適用できる。一般的特徴付けは既知であり、本稿では特定層の四切断・八一次関係と二十印排除を直接証明する。これら具体的結果の新規性は未確認。引用を確認済みarXiv v1に固定し、出版版の書誌・命題番号・頁対応は未照合である。

## 現行結果の位置づけ

量子6→3は既知の量子族・twist理論を結ぶ具体的比較で、新規性を主張しない。4周期変形複体、Clifford点の全15変数の二次障害、相対標準化の局所適用は現行原稿に証明・計算を置いた。先行研究との最終的な優先権比較は未完。外部PDFや検索ログをbundleへ大量収録しない。


## 代数的七変数族の依存と位置づけ

- G. M. Bergman, *The diamond lemma for ring theory*, Advances in Mathematics 29 (1978), 178–218, Theorem 1.2。著者の訂正・更新ページ https://math.berkeley.edu/~gbergman/papers/updates/diamond.html 。停止するモニック書換えと全重なり解消から自由基底を得る一般論。参照確認は七変数族作成時に実施。
- S. B. Priddy, *Koszul resolutions*, Transactions of the AMS 152 (1970), 39–60, Theorem 5.3 (p.51)。一次資料 https://math.mit.edu/~hrm/palestine/priddy-koszul-resolutions.pdf 。七変数族の作成時に該当ページを画像でも確認。PBWからKoszulへの含意を使い、始点・終点を固定したbarフィルトレーションでZ版に適用する。
- 七変数族の全AS正則性は補助重みと双対の随伴次数Frobenius性で証明し、有限次数のHilbert一致だけからは結論しない。一般の非1周期性は二つの点射影の配置から直接証明する。
- 像の次元7は一つの関係空間へのPGL4×PGL4の階数30と全階数37による。全域モジュライstackの存在を仮定しない。具体的族の新規性は未確認。

## 九変数の楕円Clifford–Ore族

主論文 `thm:algebraic-nine`、証明ソース `sections/elliptic_ore_family.tex`、厳密検査 `computations/verify_elliptic_family.py`、証明書 `research/elliptic_family_certificate.json`。

- 三生成Clifford代数・Ore拡大・二次完全交叉のKoszul性は既存の一般手法。新しい一般定理として主張しない。本稿では特殊な三二次式の正則列条件、Clifford基底、導分の具体式、フィルター付きAS証明を記述する。
- Tate, *Homology of Noetherian rings and local rings*, Illinois J. Math. 1 (1957), 14–27, DOI https://doi.org/10.1215/ijm/1255378502 は二次完全交叉の線型Tate解消の背景。書誌は確認したが今回一次本文全体は取得していない。未確認の定理番号を補わず、本稿の特殊な場合の複体と完全性の説明を本文に置く。
- Christopher Phan, *The Yoneda algebra of a graded Ore extension*, https://arxiv.org/abs/1002.2318 は関連文献候補。著者公開書誌は確認したが本文の仮定・適用範囲の監査は未了で、本稿のAS証明の未確認依存にはしない。
- 楕円曲線上の次数12の因子、反不変6＋不変3の切断空間、有限射影自己同型の回避による非1周期性は本文で証明する。単一の数値点や七変数族の特殊化だけから一般点へ外挿しない。
- Bhatoyほかのgraded Cliffordモジュライとの比較は、通常gradedの変形と添字依存の交代変形を区別する。文献照合だけで九変数族が新しい既約成分だと結論しない。
- 九変数族の既存のOre型・Clifford型・非可換P3の族との完全な同定、新規性・優先権の最終確認は未了。新規性の不存在・存在を検索結果の有無だけで主張しない。

## Hesse三次曲線の不変量と指定Ore構成の導分分類

- V. Knibbeler, S. Lombardo, A. P. Veselov, *Automorphic Lie algebras and modular forms*, International Mathematics Research Notices 2023, no. 6, 5209–5262, DOI https://doi.org/10.1093/imrn/rnab376 。出版社HTML §7.3 式(42)にHesseの古典的$j$公式を確認。原稿 `prop:elliptic-j-obstruction` の具体式へ代入する。
- `computations/verify_ore_derivations.py`: 三生成Clifford部分の30×18制約行列、通常導分階数12・捩れ導分階数9を全パラメータで証明補助する小行列式を生成し、一般のindexed同型に関する楕円$j$必要条件の有理関数を検算する。
- 導分の完全性は固定Clifford部分と指定された符号Ore形式に限定。全四窓分類、楕円$j$一致による十分同型判定、全モジュライの成分最大性は未証明。

## 楕円2-isogenyと別のOreチャートの参照

- A. S. I. Anema, J. Top and A. Tuijp, *Hesse Pencils and 3-Torsion Structures*, SIGMA 14 (2018), article 102, DOI https://doi.org/10.3842/SIGMA.2018.102 。Hesse pencilと楕円3-torsionの基本構造に関する一次文献。商曲線と四対一の具体公式は本文の直接計算で証明し、この文献の結果として推測しない。
- `computations/verify_isogeny_invariant.py` は楕円点対応の外積、2-isogenous cubicの多項式恒等式、二つの$j$公式、次数4の$U(x)$と分岐を厳密に検証する。2-isogenyのindexed不変性は論文内の偏極次数3と2-torsionの議論による。
- `computations/verify_nonore_family.py` は選んだClifford--Ore構成を離れる五変数族の全8個の三次重なり、正の重みによる停止性、Clifford基点の軌道階数30から32、有効対角トーラス階数3を検証する。全ファイバーのAS正則性は原稿のKoszul--Frobenius構造証明に依存する。
- P. Belmans, *4d-AS-regular --- the classification of 4-dimensional Artin--Schelter regular algebras*, https://4d-as.ncag.info (2026), DOI https://doi.org/10.5281/zenodo.21296619。graded側の関連族と既知文献を探すための公開データベースであって、indexed Z-algebraの既約成分分類や本結果の新規性を保証するものではない。

## 五変数境界族の一般最小周期2の証明

- 主論文 `thm:nonore-generic-two`（`sections/nonore_period_two.tex`）で左点スキームの支持を一本の直線と五孤立点に明示し、射影非同型を証明する。`computations/verify_nonore_point_geometry.py` は全15小行列式、五次式による消去、標本 `z^5+z^2+1` の mod 2 既約性・mod 5 の因子型 `(2,3)`、残る座標の行列式を厳密に検査する。
- Galois群 `S5` と Möbius安定化群の自明性は本文に素数次数の原始性と一点固定部分群の巡回性による証明を記載。計算コードのPASSだけから周期の不存在を結論しない。
- 一般の五変数境界族と一般九変数楕円族では左点スキームの支持の次元が異なるので非同型。五変数族の七変数族への軌道閉包包含は後述の定理で証明済み。ただし全AS正則locusにおける成分性・最大性は未決定。

## 七変数族への境界退化とClifford点の特異性

- 主論文 `thm:nonore-in-seven-closure` および `thm:seven-closure-singular`（`sections/ore_boundary.tex`）。固定した三生成部分代数の選択を変えたOre表示と、平坦一変数退化を使う。全AS正則モジュライの成分最大性は未解決。
- `computations/verify_ore_boundary.py` と `research/ore_boundary_certificate.json`：代替Ore表示の八つの三次重なり、全六関係の同型への変換、元の七変数族の正規形、Clifford点での軌道飽和閉包の厳密階数 `30,37,38,38,39` を記録。

## 九変数族の軌道閉包の特異性

- 証明：主論文 `thm:nine-closure-singular`, `prop:nine-closure-obstruction`（`sections/nine_closure.tex`）。七・九変数族の有限関係表示と、`thm:nonore-in-seven-closure` における二つの代数的退化に依存。
- 厳密再現：`computations/verify_nine_closure_tangent.py`、証明書 `research/nine_closure_certificate.json`。有理数上の階数30,37,39,40,40,41、偶方向7・交代方向4と二次障害 `lambda*c` を検査。
- 楕円Ore族の既約成分としての最大性や全AS正則moduliの特異性、新規性の最終確認をこの結果からは主張しない。

## Clifford/Ore構成と新規性比較に必要な追加文献

- M. Vancliff, K. Van Rompay, L. Willaert, *Some quantum P^3s with finitely many points*, Communications in Algebra 26 (1998), 1193–1208。著者PDF https://bpb-us-e1.wpmucdn.com/websites.uta.edu/dist/0/5123/files/2022/10/finpts.pdf 。Introduction・§3、Definition 3.1、Lemma 3.2とその直後、Lemma 3.3、Proposition 3.5（著者PDF pp.8–11）を本文で確認。標数零で q^4=1, λ≠0 の通常graded iterated Ore拡大と点・直線加群を扱う。従ってCliffordからOre変形を作る方法自体は既知。本稿の添字依存する交代変形、一般非1周期性、族内外同型との完全な比較は未了。
- D. R. Stephenson, M. Vancliff, *Constructing Clifford quantum P^3s with finitely many points*, Journal of Algebra 312 (2007), 86–110。DOI https://doi.org/10.1016/j.jalgebra.2007.02.015 。出版社要旨・書誌で三次元Clifford部分と平面三次曲線を利用する四次元graded構成を確認。出版社本文は取得できず、定理番号・詳細仮定・証明は今回未確認。現行九変数族の全特殊化との比較も未了。indexed非1周期族がそのままgraded構成に含まれるとは推論しない。
- V. Bhatoy, C. Ingalls, *Discrete Invariants of Koszul Artin-Schelter Regular Algebras of Dimension four*, arXiv:2602.13178v1 (2026-02-13), https://arxiv.org/html/2602.13178v1 。Introduction、§3、§6の一次本文を確認。既知のgraded族のsuperpotentialをSchur–Weyl分解し幾何的な離散不変量を比較する。対角的な生成空間の同型を扱うため、独立な頂点基底変更を許すindexed同型へ無条件には移せない。同論文の成分数の記述を本稿の全分類の根拠にしない。

全分類で必要になった際の未解決比較は、これらの具体的なgraded族と現行族の1周期的特殊化を照合し、
非1周期的な一般ファイバー・境界・必要不変量のどこが既知結果を超えるかを明確にすることである。

## 対称テンソルの独立同値と合同

G. R. Belitskii and V. V. Sergeichuk, *Congruence of multilinear forms*,
Linear Algebra Appl. 418 (2006), 751–762, DOI https://doi.org/10.1016/j.laa.2006.03.003 ;
著者原稿 https://arxiv.org/pdf/0710.0834 。
本文 pp.2–4 の Definition 1、Theorem 2(a)、Lemma 4(a) と行列根のTaylor展開を確認。
原文の主張は複素数体上での symmetric equivalence から congruence への含意。
nc-p3 の `lem:symmetric-tensor-congruence` は完全対称・一因子完全階数の四階テンソルについて、
中心の可換性と多項式四乗根を用い、標数零の代数閉体上で必要な場合を直接証明する。
一般原理は新規成果として数えず、`cor:symmetric-chart-isomorphism` で
対称Cliffordチャートの裸のindexed同型と通常の四二次式の線型同値を結ぶために用いる。
その他のテンソル分類文献との新規性比較は未完。

## 第三階数2の除外に用いる行列束の標準形

F. De Terán, F. M. Dopico and J. M. Landsberg,
*An explicit description of the irreducible components of the set of matrix pencils with bounded normal rank*,
著者原稿（2017-01-27版） https://gauss.uc3m.es/fdopico/papers/laa2016-2.pdf 。
本文 pp.5–6、Theorem 1 と直後の L_0/L_0^T の零列・零行の説明を確認。
資料の定式化は複素数体上。nc-p3では、代数閉体上の通常の代数的Kronecker標準形の
右・左特異ブロックとJordanブロックだけを用い、位相・軌道閉包の結果を移植しない。
`prop:no-opposite-rank-two` の特異束の階数下界、正則束の核次元10の場合分け、
二つの残るテンソルの三次交差次元12はnc-p3本文で証明し、固定小表と交差空間をコードで検算する。
この出典の成分定理や未確認の出版版ページは引用していない。

## 対称完全交叉のassociated formと軌道閉包の限界

M. Fedorchuk and A. Isaev, *Stability of associated forms*,
https://arxiv.org/pdf/1703.00438v5 、本文Theorem 1.1（p.2）と導入の定義を確認。
標数零で、入力の正則列部分空間がpolystableである場合のassociated formのpolystabilityを扱う。
正則列という条件だけでこの追加仮定を省略しない。全文証明の再監査はしていない。
同著者 *Associated form morphism*, https://arxiv.org/pdf/1807.02082v2 、
§2のMacaulay逆系の射と対角SL(n)の同変性を確認。
いずれもnc-p3の四因子独立GL4^4作用の閉包を直接決定するものとしては使わない。
`prop:symmetric-regular-specialization` の明示的SL4一パラメータ変換は、
異なるindexed対称AS対象への正則特殊化を与え、個別軌道の閉性を否定する。
この特殊点は対称チャート内にある。有限Frobenius候補内での非閉性は、別のBoolean境界の証明で判明している。

### 有限切断とtrivial extensionの比較
Joseph Grant, *Higher zigzag algebras*, Documenta Mathematica 24 (2019), 749–814, doi:10.4171/DM/693. 出版社PDF https://ems.press/content/serial-article-files/26472 の Definitions 2.3, 2.5 とその直前の符号自己同型を確認した。定義は有限大域次元のKoszul入力を要求する。本稿の四層切断ではその仮定を自前で証明し、長さ符号が内部自己同型なので通常のtrivial extensionへ移す。構成自体や自動的なKoszul性の新規性は主張しない。

Herschend--Iyama--Oppermann, *n-representation infinite algebras*, §2 と Grant--Iyama, *Higher preprojective algebras, Koszul algebras, and superpotentials*, Definition 4.4 の逆Serre反復による定義を確認した。後者 Theorems B, C は d-hereditary / d-representation infinite などの仮定の下で前射影代数やその二次双対を扱う。本稿は四層の頂点位置で単純をシフトし、候補の経路長次数と各反復のずれを直接同定する。導来条件の有限判定や新規性は未確認。 https://arxiv.org/pdf/1205.1272 ・ https://arxiv.org/pdf/1902.07878

比較として *Higher Koszul duality and connections with n-hereditary algebras*, Corollary 5.7 は trivial extension 次数（元代数が次数0、双対が次数1）で次数零部分に関する高次Koszul性を扱う。本稿の単純に関する通常のKoszul性には、経路長と頂点位置差を追う必要がある。 https://doi.org/10.1007/s00209-026-04017-4

### 相異なる八点完全交叉の自己付随性
D. Plaumann, B. Sturmfels, C. Vinzant, *Quartic curves and their bitangents*, Journal of Symbolic Computation 46 (2011), 712–733, doi:10.1016/j.jsc.2011.01.007. 著者公開の出版社PDF https://math.berkeley.edu/~bernd/JSCquartics.pdf の表題・書誌と Theorem 3.10 を確認した。同定理は一般位置の八点を仮定し、Cayley octadとGale自己付随性の同値を述べる。本稿では完全交叉から直交表示へ向かう方向を、評価フィルトレーションと非零重みから自前で証明する。任意の直交行列が正則八点配置を与えること、点配置同値がindexed代数の完全同型判定であることは主張しない。

## 三面一致の九係数表示に使う三生成基底

Iyudu–Shkarin, *Three dimensional Sklyanin algebras and Gröbner bases* の三生成Sklyanin代数のKoszul性とHilbert級数判定を使用する。三係数が非零で三乗が全て等しくない場合だけを適用し、左右の完全対合と例外の指数成長は[適用箇所](../sections/quantum_triple_face.tex)で直接証明した。上記のarXiv:1601.00564v2のTheorem 1.1とCorollary 6.1を2026-12-07に再確認した。この確認を当該節の全証明の独立監査とはしない。

## 正則正規一次直線列と中心斉次化

Braverman–Gaitsgory, *Poincaré–Birkhoff–Witt theorem for quadratic algebras of Koszul type*, [arXiv:hep-th/9411113v1](https://arxiv.org/abs/hep-th/9411113v1) (1994), Theorem 0.5（PDF p.2）, Lemma 3.3（pp.5–6）, Theorem 4.1（p.7）を2026-12-07に一次PDFで確認した。Koszul商に対する非斉次関係の条件を[正規一次直線列の分類](../sections/regular_normal_linear.tex)と独立平方係数の族へ適用する。本文の符号で h=(alpha tensor1−1tensor alpha)w=0、b=(beta tensor1−1tensor beta)w=0 なので全PBW条件が満たされる。この一般定理は既知入力である。

## 有限中心窓の一般超平面の特異点

J. T. Stafford and M. Van den Bergh, *Noncommutative resolutions and rational singularities* の、標数零のアフィン素なhomologically homogeneous代数の中心は有理特異点を持つという定理を使う。有限中心性、極大Cohen–Macaulay性、単純加群の射影次元が2となる理由は[適用箇所](../sections/central_cut_index_and_transverse_type.tex)に記した。Gorenstein有理曲面特異点のDu Val分類と、標数零の有限部分群による商表示を同箇所で使う。書誌照会はこの環境のプロキシで拒否され、今回原文の再取得はできていない。

## 例外中心の周期と指数

A. J. de Jong, *The period-index problem for the Brauer group of an algebraic surface*, Duke Mathematical Journal 123 (2004), 71–94. 代数閉体上の超越次数二の関数体で標数に素な周期と指数が一致する定理を使う。適用する体は標数零の次数四デルペッツォ曲面の関数体であり、三次元中心体にこの等式を仮定しない。今回原文を再取得していない。[適用箇所](../sections/exclude_del_pezzo_center_images.tex)

## 長さ三の同伴束の普遍性

Ellingsrud, Göttsche, Lehn の定理4.1を原文で確認した。滑らかな射影曲面と線束の四つのChern数から同伴束の交点数が決まることを、楕円直線束の三点繊維の計数に使う。[原文](https://arxiv.org/abs/math/9904095)・[適用箇所](../sections/sectional_quartic_rational_reduction.tex)

## 三角商の中心PBW境界と独立平方係数

Iyudu–Shkarin, [arXiv:1601.00564v2](https://arxiv.org/pdf/1601.00564v2), Theorem 1.4(1.4.1)（PDF p.5）を2026-12-07に一次PDFで確認した。一般化Sklyanin表示に対し a=b=c≠0 かつ (a³,αβγ)≠(−1,−1) がPHSとなり、同定理末尾にKoszul性もある。本稿の r_i=p x_j x_k+q x_k x_j+s_i x_i² には a=b=c=−q/p, (α,β,γ)=−(s_i)/p と対応する。したがって pq≠0 かつ p³=q³=s0 s1 s2 でない条件が正確に対応する。AS性は本文の三次traceの両側Frobenius対合から導き、s_i=0の場合は独立なOre overlapの検算も記す。この三次元Hilbert・Koszul入力自体は新結果ではない。

[中心PBW成分](../sections/central_pbw_components.tex) の `prop:central-pbw-boundary-ci-family` は p=q=1,α=0,s³≠1 の全βを対称双対CIで認証する。`prop:central-pbw-boundary-fourier` は全βのFourier同型、`thm:central-pbw-zero-s-graded-fibers` は四支持型の全ファイバー、`cor:central-pbw-boundary-quantum-locus` は正確な量子交叉を与える。非零βの全同型の単項性は双対rank1線三本から直接示し、smooth商の正規直線一意性を退化境界へ流用しない。

`lem:central-pbw-independent-squares-as` と `cor:central-pbw-boundary-seven-as-family` は独立s_iの実七母数AS族を与える。`thm:triangle-pbw-full-formal-model` と `cor:triangle-pbw-components-as-open` は支持数3点の全形式環・二成分・AS開近傍を決定する。sharp点の証明機構を用いる際、微分rank7、CI9実族、有限安定群、共役回転、両対称接超平面とexcellent/Nagata完備化を再確認した。支持数0/1/2は正次元安定群を持つ。支持数2の全形式環と残留作用は以下で決定し、支持数0/1を残す。新しい三スクリプトは係数恒等式・四点接計算・支持数3の二次障害の再現資産であり、高次貼合せは本文の証明に依存する。今回の四次元境界分類・局所計算の新規性は未確定。

支持数2の同変形式横断は `thm:central-pbw-support-two-equivariant-formal-model` にある。既知の `sections/clifford_rank_slice.tex:thm:symmetric-presentation-product`（全CI飽和の滑らかな69次元積表示）の正確な証明を2026-12-07に再読した。有限接証明書は商上の回転作用を表すので、軌道補正を平均で除いた同変liftへ移して使う。形式指数写像による軌道分離は閉軌道仮定を使わず、主イデアルの半不変生成式と同変Morse・graph直線化・座標liftにより全形式H作用を得る。この形式横断を粗商や形式商stackと同一視しない。

被約特異集合の降下には Stacks Project [Lemma15.51.14, Tag0AH2](https://stacks.math.columbia.edu/tag/0AH2)（G-ringの完備化射はregular）、[Lemma10.112.8, Tag031E](https://stacks.math.columbia.edu/tag/031E)（flat local mapで正則な底と閉fiberから正則性が上昇）、[Lemma10.164.4, Tag07NG](https://stacks.math.columbia.edu/tag/07NG)（正則性の忠実平坦降下）を使う。2026-12-07に三一次本文を主担当が確認した。これら既知入力と局所環の計算から、表示スキームの被約特異集合を対称CI飽和69次元と成分交叉66次元の和、両者の滑らかな交叉を63次元と決める。新規性は未確定。

支持数1の `prop:central-pbw-support-one-second-center` は二つの正則正規一次元を用いる。基点の通常右twistと、一般母数上の固定indexed四因子変更を区別し、全AS性は同じ独立平方係数の補題へ帰着する。`prop:central-pbw-support-one-quadratic-decomposition` の17二次式は被約五成分16/9/9/5/4を持つが、全初期理想との等号は主張しない。二つの実9族、反転枝16、Artin–Reesによる残余加群の次元上界5を用いて、三次曲面鉛筆型の全二形式枝と交叉2を `thm:central-pbw-support-one-pbw-self-intersection` で決定する。全二次スクリプトと第二中心の符号を主担当が有理数上で全再実行した。

純次元性の既知入力は The Stacks Project [Proposition15.111.5 (Ratliff), Tag0AW6](https://stacks.math.columbia.edu/tag/0AW6) と [Definition15.111.1, Tag0AW2](https://stacks.math.columbia.edu/tag/0AW2)。2026-12-07に一次本文を主担当が確認した。excellent局所整域はuniversally catenaryであり、Ratliffによりその完備化は純次元である。Nagataによる被約完備化と合わせ、三次曲面鉛筆型の完備化に低次元の別枝が紛れないことに用いる。これら一般可換環論の結果自体を本研究の新規成果とはしない。小候補のうちOre四族と四次障害は以下で扱う。周囲全体の全環と全AS近傍は未決であり、今回の具体的な局所分類の新規性も未確定。

三次曲面鉛筆型の非正規性と深さの系では、Stacks Project [Lemma15.53.6, Tag0C23](https://stacks.math.columbia.edu/tag/0C23)（excellent正規局所環の正規完備化）と [Lemma10.72.6, Tag00LX](https://stacks.math.columbia.edu/tag/00LX)（depth lemma）を用いる。両一次本文を主担当が2026-12-07に確認した。二枝のfiber productの完全列から横断深さ3、58軌道変数を戻して局所深さ61を得る。被約特異集合の正則完備化による降下は支持数2と同じ既知入力に基づく。


## 支持数1の二次錐型・正規化と四次障害

Ore四族の全AS入力は Liu–Wang–Wu, *Twisted Calabi–Yau property of Ore extensions*, [出版社PDF](https://ems.press/content/serial-article-files/30578), Theorem3.3（印刷p.602）と Lemma1.3（p.590）。2026-12-07に一次本文で、自己同型によるOre拡大のtwisted CY次元上昇とaugmentationから左右AS正則性への帰結を確認した。二回のOre拡大の仮定、PBW基底とKoszul性は `prop:central-pbw-support-one-ore-four-family` で具体的に点検する。

完備局所整域の接錐の純次元性は C. Huneke and I. Swanson, *Integral Closure of Ideals, Rings, and Modules*, LMS Lecture Note Series336, CUP2006, Proposition5.4.8（pp.103–104）。[著者公開版](https://www.math.purdue.edu/~iswanso/book/SwansonHunekeCUP06.pdf)の本文・証明画像を2026-12-07に確認し、本文にも拡大Rees環による短い証明を置く。Stacks [Tag02IJ](https://stacks.math.columbia.edu/tag/02IJ)の次元公式、[Tag00PD](https://stacks.math.columbia.edu/tag/00PD)のDVR判定、[Tag00MB](https://stacks.math.columbia.edu/tag/00MB)のNoether環の完備化の平坦性も一次本文を確認した。これら既知入力から実Ore枝の極小性・一意性、良いfiltrationの接錐支持、四次障害による全残余接錐の切断を証明する。

三次曲面鉛筆型の正規化・成分内AS開では、Stacks [Lemma29.55.5, Tag035Q](https://stacks.math.columbia.edu/tag/035Q)の普遍性、[Lemma29.55.11, Tag035S](https://stacks.math.columbia.edu/tag/035S)の有限性と上記0C23を用いる。2026-12-07に本文を確認し、有限正規化の完備化との比較は共通分母を用いて本文で説明する。二つの滑らかな正規化点を実AS族のetale像で覆い、有限射の閉性で基点近傍へ降下する。周囲全体のAS開を主張するものではない。

四次の再現は `verify_central_pbw_support_one_obstructions.py --output PATH` の現行証明書を `verify_central_pbw_support_one_quartic_obstruction.py --certificate PATH` に渡す。新検算は全19方向の二次像17列と五変数の三次・四次を再計算し、主担当と独立実行の出力が一致した。全二次計算は直前の再実行結果を保持する。三次消滅から四次値の補正独立性へ移る論証、Rees環での法変数の二次消去・非零因子による除算は本文で別に点検した。残余h=0四平面の実現と支持次元上界3は次項で扱う。この四次計算だけでは低次元枝を除けない。被約枝の尽性は下記の重み論で決定し、全冪零構造を残す。


## 支持数1のh=0成分とStafford比較

Andrew Phillip Davies, *Cocycle twists of algebras*, Ph.D. thesis, University of Manchester, 2014, [大学公開一次PDF](https://pure.manchester.ac.uk/ws/portalfiles/portal/54553770/FULL_TEXT.PDF)。2026-12-07に表題頁と、式(4.0.1),(4.0.2)（印刷p.89）、式(5.0.1)（p.115）、式(6.1.3)（pp.140–141）、Theorem6.1.10とその証明（pp.142–143）を主担当が確認した。S∞の定義は四つのSklyanin関係と二つの中心二次式であり、通常の四次元Sklyaninの六混合関係と混同しない。`prop:central-pbw-support-one-stafford` はこの定義へ明示的な可逆基底変更で直接比較し、全係数と双方のrank6を独立に検算する。原典AS定理はこの同型証明に不要である。

J. T. Stafford, *Regularity of algebras related to the Sklyanin algebra*, Trans. Amer. Math. Soc. 341(2) (1994), 895–916, [DOI:10.1090/S0002-9947-1994-1148046-4](https://doi.org/10.1090/S0002-9947-1994-1148046-4)。書誌はCrossrefで照合したが、出版社PDFは403で原典本文を取得できていない。Daviesが引用するTheorem0.4の仮定・結論を一次確認済みとして採用しない。研究ノート `rem:central-pbw-support-one-hzero-as-dependency` は、[四捩れ移動と境界の内部証明](../sections/stafford_elliptic_marks.tex)による一様AS開を参照する。

有限Frobenius族の全Artin基底変更・形式基底での相対Koszul/AS性と幾何学的一般点ASは、既存 `lem:dual-artin-flatness` の内部次数別bar消去を再点検して得る。一様Zariski AS開性をこの論法だけで結論しない。n=0の対称双対完全交叉とsAB=0の反復Ore表示は本文で直接証明し、後者のAS入力は上記Liu–Wang–Wuの確認済み定理である。

新成分Nの基点での全完成の正則性には、実際の反転枝核のTor/Nakayamaによる主イデアル化、補助商での十四法変数の消去、四次障害を元のReesイデアルへ戻す恒等式、uの非零因子性を使う。非局所完備化を全域で忠実とせず、完成中心の各局所環で降下する。残余支持は V(q5,v,h) と V(q5,A,B) の二つの三平面へ入るが、特殊な冪零構造と全ambient環は未確定である。これら具体的同定・局所分類の新規性は未確認。

支持数1の接触と冪零構造では、全T5上の検証済み同変三次jetと四次障害を最小表示へ移し、実Ore枝I4=q4を保つ。一般Ore側の十三法変数消去と重み因子化はcube-zero上界を与える。CI側では実核(Y,G_Q)、Koszul syzygy、回転固定性から二つの既知枝の全交叉を得る。これにより未知枝の横断次元は2以下となる。

実Ore族の相対Jacobianと混合項は `verify_central_pbw_support_one_ore_nilpotent.py` で全て再生成できる。二つの24次行列式、共鳴上の23次小行列式、47次混合pivot、全200混合式、基点で可逆な最終分母、五微分を主担当・独立担当が同じ出力で検算した。実二冪零母数族と上界から一般T30の全Rees完成を(Delta A,Delta B,A²,B²)で記述し、冪零部分A,B,ABは自由階数3となる。元の非被約性は誘導filtrationの冪零イデアルをReesへ移し、被約excellent商の完成が被約なことを使って証明する。Stacks Tags07QW/07QV/07NZを一次本文で確認した。非被約な接錐または閉部分族だけからの推論ではない。全Rのnilradicalが三乗零とは主張しない。一様化とh=0境界の適用域は以下の通り確定し、v=0と全ambient環を残す。

係数環上の一様化では新しい外部定理や行列計算を使わない。恒等mod uの代入の自己同型補題、既存の十三法変数消去の単元v、実nil族の自由AB係数を用いてhv開の全環を決定した。h=0境界ではGammaの奇偶性でhを因子として保持し、三つの実商の特殊fiber交叉から全環(DA,DB,hA²,hB²)を復元する。N側とnil側の係数整合でsを反転しないためs=0を含む。主担当・独立二担当が準素分解、非平坦性、strict商filtrationと完成中心各点への降下まで点検した。被約残余M5/Nil(R)の接錐支持は唯一の二平面T_vへ入り、元Nil(R),M5の3次元支持とは区別する。四枝交叉の全被約模型は下記で決定する。全冪零厚化とambient AS開は未確定である。

## 支持数1の全被約枝・四枝配置と相対法加群

2026-12-07に `lem:central-pbw-positive-cone-weights`、`thm:central-pbw-support-one-all-reduced-branches` と大域成分の系を主担当・独立担当が点検した。直接入力は `cor:central-pbw-support-one-unknown-branches-two` のT30支持、残留トーラスの重み表、`lem:central-pbw-support-one-equivariant-ore-linear` の実Oreイデアルである。有限極小素集合に対する可除トーラスの作用と、非負重みの係数環上有限な接錐を使う自足した証明で、新たな外部定理を入力にしない。全5形式枝・4大域成分を尽くし、M5=Nil(R)を得る。完成の忠実平坦性は上記の確認済みStacks入力である。

`lem:central-pbw-support-one-known-branch-incidences` は実PBW八母数族の両対称性と、Ore実表示の3/2母数交叉を使う。埋込次元との一致からscheme交叉を確定し、初期イデアルの和の等号・Tor/NakayamaでRees交叉へ移す。`lem:central-pbw-four-branch-straightening` は二つの混合graphを順に差し引き、先に直した枝を保つ。既知のexcellent被約完成と全5枝の尽性から `prop:central-pbw-support-one-vzero-reduced-arrangement` の全被約環を得る。全nil厚化やH作用の標準形は主張しない。

`computations/verify_central_pbw_support_one_ore_weights.py` は既存のtrace・Schur核を再利用し、六重みの40/24/8次法行列、単元pivot、小Schur行列、行列式、明示直和操作を有理式で再生成する。s,hの逆元を使わず、主担当の独立出力も一致した。既存の±2/mixed検算コードは変更していない。一次法加群の分解を全高次方程式へ自動的に延長せず、全冪零厚化を次の証明義務として分ける。新規性は未確定である。

## 位数十六の第十四成分と全二AS軌道

固定as4 commitは `57f6b7e615d4b97135d688f11752f98841d9eb6f`。`research/proofs/SEMISIMPLE_DIRECT323_SIMPLE_ORDER16.tex`、`thm:direct323-simple-order16`、blob `66e2371a68e6e114a537588a336fd5c1a8e5a095` の1–90行を読み、OS1 rho=1の全次数Clifford–Ore証明を入力とした。原始十六乗根zetaに対して通常自己同型diag(zeta^5,1,1,1)で右twistする。係数列に作用する行列は I tensor g^{-1} の転置。i=zeta^4とすると六関係はQ(i)上となる。外部JSONに `relations` として六行各16係数を置き、`python computations/verify_external_open_orbit_component.py --input PATH` で全計算を再生成できる。私有六関係・最高テンソル表はrepoに保存しない。

最高交叉1、アフィン接61・軌道60、count-a=3の横断核1、全Q(i)(t)直線のSchur零・定数六次ピボット、連続関係像一致、同一捩れ巡回、非零点軌道61、全28語の正のGram均衡を厳密計算した。全次数ASと平坦性は既存良還元と母数の推移性による。新しい成分の最大性は実変形と接上界の一致、全二軌道は閉基点・滑らかな作用射・GIT商一点性・全AS半安定性による。Kempf–Ness最小ノルム判定と還元群の商の閉軌道一意性は既存の標準入力を再利用し、新定理や今回の原典再監査とはしない。非半安定境界の全交叉・全gradedファイバー・完全分類・独立監査・新規性確定は未完。

次手の縮約に固定 `GLOBAL_CLASSIFICATION_ATLAS.tex` blob `77297186b69a9374ecba00dc3d3c93ae7355afd2` の1–160行と `research/CLASSIFICATION_ATLAS.csv` blob `e7936f57142f77f52b7d4fdd8619c95d42ecc6bb` の全39行を確認した。一回の通常自己同型twistで38終端に還元され、位数1,2,4,8,16の件数は1,4,14,11,8。全許容係数のAS性を含み、domain/noetherianを追加仮定しない。sourceの終端数・成分数をindexed成分数へ移さない。

選択的に読んだ他入力は、同じ `research/proofs/` 以下の `SCALAR_MINUS_TERMINAL_COVER.tex`（blob `ff0553a0437dd5f8f6c67f63b2c0ff9a1fa334ba`、全文約40行）、`SEMISIMPLE_EIGHTH_ROOT_BINARY_PLANE_COMPLETE.tex`（blob `a1352804d57afa5f8513a1b9f4855f489ba91396`、1–90行）、`SEMISIMPLE_DIRECT325_REPEATED_ORDER16.tex`（blob `c1bedccfa4544422ac7213223633888bb59c10ba`、1–90行）。これら全終端のindexed像はまだ採用・証明し終えていない。新成分の直接AS入力は上記OS1 rho=1のみであり、全位数16系統を被覆したとはしない。

## 共役成分の区別と位数十六の四終端全像

同じ固定direct323の全文（指定取得1–150行）とdirect325の全文（1–160行）を読み、OS1の全rho/巡回表示とRO3の全rho・低支持追加点の不存在を確認した。前項と同じblobである。`verify_external_open_orbit_component.py` は両共役の全証明書に加え、H=diag(1,1,-i,-1)（共役側はiを反転）の通常自己同型・中心化、中心二次補正零、三次元商の全36交叉条件、巡回特性多項式(X²−1)(X±i)を厳密確認する。公開の中心直線消去補題により、これがindexed非同型と第十五成分を証明する。単なるgraded非同型からindexed非同型を推論していない。

OS1をa->zeta^5*aの右twistで規格化する。RO3はさらにb,cを交換しClifford文字順を揃える。i=zeta^4として、基点q_i（OS1）またはq_{-i}（RO3）にH_rho=diag(rho²,rho²,rho^{-1},1)の右twistを施し、新生成元をT_rho=diag(1,1,rho,rho)倍すれば目標となる。外部JSONは `relations`=基点六行、`automorphism`=H_rho、`target_relations`=規格化した源六行に(T_rho tensor T_rho)^tを掛けた行とする。三つのminor_columnsは各行列の辞書式ピボット列。`verify_relation_symmetrizer.py --twist PATH`で両符号×四根×二型の全16件を確認済み。初期zetaの規格化と巡回はzeta^8=-1、(zeta^5)^4=zeta^4の恒等式による。sourceの係数表・証明本文をrepoへ転記していない。

位数16の残るRO2/RO4には中心化による縮約を検討中。有限剰余97、zeta=8の探査ではRO2のP=2,5でアフィン接上界68/軌道下界60、P=1で77/60、RO4両符号で66/60を得た。これは所属・局所次元の証明ではなく、以後の全母数中心化を選ぶ診断に限る。次手と必要な変換は課題カードに明記した。全38終端像、周期1非交叉成分、完全分類、独立監査は未完。

## 位数十六Aの全域包含とCの一類縮約

固定direct325の同じRO2/RO4を入力とし、`verify_relation_symmetrizer.py --twist PATH` に厳密円分体モードを追加した。外部JSONは `cyclotomic_order:16`, `root_symbol:z`, Aのみ `symbols:[P], unit_parameters:[P]`、六行 `relations`, 四次行列 `automorphism`, 基底変更を戻した六行 `target_relations` を持つ。Q(zeta16)(P)で全式を扱い、全係数分母・自己同型行列式・両向き比較の六次小行列を指定Laurent環の単元と確認する。関数体だけの比較ではない。既存Q(i)モードとその全16根比較も回帰確認した。

AではH=diag(zeta^5,-zeta,1,-zeta^{-1})、新生成元(a,b,zeta^{-1}c,d)を使う。目標は公開の全巡回三次potentialモデルへr=iP、kappa=(1+r)/2、f=(r-1)abd-i*d^3/3、N=0、beta=(1,0,0)を代入する。全P非零で中央67、P=iではkappa=0により反転74にも含む。三次元商のAS性は本文の可逆Ore拡大から全r非零で証明した。

CではH=diag(zeta^3,epsilon*zeta^{-3},zeta^{-3},1)、新生成元(zeta*a,omega*b,c,d)、omega=1またはzeta^4を使う。目標は公開Ore構成K1で、両符号・全円分共役で同一になる。K_lambdaの全次数平坦AS性は量子平面・中心変数・斜導分の恒等式から独立に証明した。K1の成分は後掲のC型Ore境界定理で決定した。この段階の有限剰余97のK0/K1はアフィン接上界67/66、軌道下界59/60、対向階数10で、診断以上の結論に使わない。

次手の範囲確認に固定 `research/proofs/SEMISIMPLE_DIRECT338_POSITIVE_HYPERPLANE_COMPLETE.tex` blob `17674d607642219cd4d855ee8177c776f52bc7d2`（指定1–150行）と `SEMISIMPLE_DIRECT333_FILTERED_BINARY_HYPERPLANES.tex` blob `af718b9011bc0dd0167c563eed81ae6fe8260131`（指定1–125行）の全文を読んだ。K1をこの源の特定表示へ照合したとはしていない。現行本文の新包含はこれら二源を数学的入力とせず、上記Ore構成と既存中央potential定理を用いる。独立監査・全低支持被覆・大域完全分類は未完。

## C型Ore類の成分とBell境界

`sections/c_ore_bell_boundary.tex` の公開族F_tauと、固定direct335 CN1負行の一点を比較した。既存固定commit・blob09036ddd227fe706b605dd1970efbe53925ac982の全係数AS証明を再利用する。epsilon=-1,h_CN=-i,m=i,a=2,D=4i*x^2-2*(xy+yx)（q=x^2+y^2を法とする）の点で、新文字(p,q,v,b)=(x+i*y,x-i*y,z+i*(x+i*y),t)を取る。公開検証器 `verify_c_ore_bell_boundary.py --cn-input PATH` は外部JSONの六行 `relations` と公開F1をこの基底で比較する。係数表・導出元テンソルは保存しない。全CN負像のC65所属は既存四母数像定理と固定mの可逆規格化から従う。

固定 `papers/as4-moduli.tex` blob20ab871c28532d2cc0c2bba63bdf557d78eed6f0の `prop:moduli-five-boundaries`（10554行からの命題・証明D1–D4）を選択的に再確認した。源の全277成分を対象側の成分数へ移さず、既知のindexed C65への所属だけを使う。

新公開検証器は外部入力なしでもF_tauの全六Laurent恒等式、一定六行chartの行列式1、F0の右twistとK0の一致、Bell全256係数、K0全Schur一次条件と二次余核、Bell/Ore両曲線の法微分を厳密再構成する。Q(i,sqrt2)で法次元8、重み(-1,0),(-1,2),(0,-1),(0,0),(0,2),(1,1),(2,-1),(2,0)、障害7本z3*zj、法微分-i*e3/-e1を得る。K1は有理係数からmod97の接上界65を得る。全形式環の決定は、実在するC65の7次元法枝の高さ1因子が全二次初項を割るという本文の構造証明による。三次までの試行延長を実際の平坦族とはしていない。既知の全次数AS入力とOre特殊点によりF_tau全域を次数ごとに自由と証明する。

これで高支持C全像はC65の唯一の滑らかな点となった。低支持A/C、全終端像、周期1と交わらない成分、大域完全分類・独立監査は未完。

## 一文字規格化と位数八の二重平面全像

固定direct325の全文を再確認し、低支持の反射標識・三次トップ符号・全実支持条件を入力とする。新しく固定 `SEMISIMPLE_DIRECT324_SINGLE_LETTER_ORE.tex`（blob052b5685953867b53b51512ddf7838776789a96b、指定1–160行で全文）を読み、SL1と全次数還元の証明を確認した。変数tだけをc倍する右twistから、M'=c^-1*M, delta'=c^3*deltaを本文で直接導いた。位数16低支持のCY・二符号型への包含は、これら低位像の全成分所属の完了を意味しない。

固定 `SEMISIMPLE_EIGHTH_ROOT_BINARY_PLANE_COMPLETE.tex`（bloba1352804d57afa5f8513a1b9f4855f489ba91396、1–150行で全文）と `SEMISIMPLE_DIRECT329_BALANCED_BINARY_PLANES.tex`（blob80900582ef7c4c5a3bf5f9e399346e544e68cb51、1–115行で全文）を確認した。前者EB1 A/Cの全根はH=diag(-u,rho^2,rho,1)、新文字(a,rho*d,c,b)で既知閉類の位相-delta/uへ移る。既存円分体検証器にcyclotomic_order=8,root_symbol=uを渡し、delta=u^3,u^7とrho=u^(2j)の全八比較を厳密に再生成した。全行列チャートは非零定数で、全円分共役も成立する。

後者BA1は両epsilon・曲線全h非零・孤立点をそのまま外部入力にする。公開 `verify_external_bell_monomial.py --input PATH` のJSONは六行relations、曲線のみsymbols/unit_parameters=[h]、bell_parameter=I/h**4（孤立I）、四置換を持つ。曲線の置換はid,id,(01),(01)、孤立はid,(01),(01),id。全480交叉条件、全非零係数のLaurent単元、24語の指標Smith形を再構成する。非零対角は1が十個と2一個で、全13余核条件は恒等式となる。非零平方根の選択を単模逆変換で戻すことで、全点の正の対角基底変換を与える。private係数表・元テンソルは転載しない。全AS性は固定direct329の群次数付き積・Koszul解消・双対Frobeniusの全母数証明を入力とし、既存Bell同型則から全忘却ファイバーを導く。位数8の六つの(2,1,1)終端はこれで既知三成分へ入る。

次手の固定入力として `TRIPLE31_EIGHTH_EXTENSION.tex`（blob604e0e28734ba6fee173a1af40e447ed28809f4b、1–125行で全文）、`TRIPLE31_EIGHTH_ORBITS.tex`（blob23c50a8f5451756fe60d489a9c02a33b2f472375、1–145行で全文）を読んだ。非零追加項のQ,D,J,S,H,X_aの全表を、下項の全像低位還元の入力とする。Q,Dの成分所属は確定し、残る低位像の全所属は未完である。g=0は一文字規格化でCY像に入る。`SEMISIMPLE_DIRECT345_SECANT_SURFACE.tex`（blobc2f8833fcb08a9620264f02e1b24abef14d8cb7d）の1–100行も範囲確認したが、割線一領域を符号型(2,2)の全被覆とはみなさず、今回の新定理には採用しない。

## 三重八乗根全像の低位還元と量子・Dの全所属

固定 `TRIPLE31_EIGHTH_REDUCTION.tex`（blob022f88190cf5193bc6cdd4e0da07524f941fe0e2、1–145行指定で全文）を読み、右収縮・全六関係・sigma=a*theta^-1の追加項を含む自己同型性を確認した。前項のEXTENSION全次数AS証明、ORBITS全被覆と全自己同型条件を合わせて採用する。新しい七つのcocharacterとX_aの有限元は本研究で構成し、四次指標1と四乗を本文で確認した。`verify_triple_image_reductions.py` は整数指標と全原始32乗根を検算する。これにより三重境界の全域をCYまたは二対二符号型の像へ還元するが、低位像の成分所属を完了扱いしない。

量子二行とD行の中心化は既存 `verify_relation_symmetrizer.py --twist PATH` の外部JSONで再現する。根はa（実行入力ではz）、cyclotomic_order=8、非零母数は順に[p,r]、[p]、[b]。三行とも三次トップのxyz係数を1に規格化する。sourceのrelationsは固定還元の右収縮r_k=a^-1*g_k*t^2とt*u=a*theta^-1(u)*tから構成する。automorphismとtarget_relationsは新系 `cor:triple-eighth-quantum-d-components` の表示を用いる。全三チャート列[1,2,3,6,7,11]はLaurent単元で、全パラメーター・全円分共役で自己同型と両方向一致が成立する。三次トップの非零スカラーは追加項の対応も同時に規格化し、独立に固定しない。非公開係数表・証明・元テンソルは保存しない。

公開の中心一平方補正A(P,R,C)は、eta^4=R/Pの通常twistで完成Ore全係数族へ移す。公開検算器はQ(P,eta,C)上の全関係一致とP,etaだけを可逆化するチャートを確認し、C=0や量子比の例外値を落とさない。量子二方向とDの中心商は固定三次元AS商の通常twistなので、既存の全三次ポテンシャル定理の全次数AS仮定を満たす。特殊比-1で反転74への包含も得るが、他成分との全交叉や全忘却ファイバーは未決定である。

既存 `thm:zero-witness-full-graded-fiber` の全四中山スペクトルを照合し、孤立X_a,zはC65零補正類と非同型と分かった。旧次手の候補を撤回し、同じC8という抽象群からの推測を再利用しない。これはC65全体への非所属証明ではない。固定REPEATED22の集約とODDの全表の確認範囲・像の結果は次項を正本とする。

## 四単純八乗根の全像、Bell合流とWalsh量子流入

固定 `SEMISIMPLE_EIGHTH_ROOT_ODD_COMPLETE.tex`（blobbc380844651b3f8b4e71563c0a1ea182d50dd4c0、1–200行指定で全文）を確認した。全十二表示・全許容係数・支持共役・三孤立表示の射影graded自己同型mu4を採用する。九PBW表示と残るPBW孤立表示は全三次重なりの消滅とFrobenius対合、二孤立表示は完全Koszulフィルトレーションにより源の全次数AS性を得ている。全候補イデアル排除の独立再実行はしていない。新しい九支持の対角twistは係数を使わず全支持指標で証明し、全パラメーターと例外値を保つ。

公開 `verify_external_eighth_images.py --input PATH` は三モードを持つ。support_twistは外部support巡回語と本文のtwist_exponents、expected_nakayama_exponentsを入力し、v原始16乗根、u=v^2で全指標を確認する。splitは固定(k,m)=(0,255),(2,751)の六関係と、偶位置[0,2,1,3]・奇位置[2,0,3,1]のpermutationsを入力する。Q(i,sqrt2)上で全480交叉を回収し、全四(1,4,1)色階数、全八純形式の可逆性、両交代切断、特性式T^4-12T^2+4を確認する。既存の可逆分解・Bell全分類と源の周期1が、両者をBell追加b=1の同じ類へ同定する。接次元の一致だけで同型を推測していない。

quantum_limitは固定m=4027をcyclotomic_order=16,root_symbol=vで入力する。固定源のu=v^2、平方根y=v^7により全根・全共役を尽くす。六関係は元の巡回表から全四次テンソルを構成し2|2行空間として回収する（右巡回係数は末尾の中山固有値の負を掛ける）。源の係数・元テンソルは公開しない。weights=[3,2,-3,-2]で最低重量零の全24係数を残すと、厳密に量子六関係となり三角積(i,-i,i,-i)を得る。source全ASと量子極限全ASによる次数ごとの平坦性、および既存quantum-ore-incidenceの全流入定理がWalsh所属を与える。prime=97,root_residue=8で両切断階数6と全200微分階数180を確認し、実在する75次元成分と合わせて唯一の滑らかな所属を証明した。有限体上界と局所次元下界を分離している。

固定 `REPEATED22_COMPLETE.tex`（blob7a105ff84497e8598d314cd5671d85c9bdb86624、1–220行指定で全文）も集約定理と依存構造を確認した。次の像入力はrank-two部分のL_RESONANT22、平方超平面のSQUARE_HYPERPLANES33、量子比a^2の射影直線族である。GitHub検索は現行default branchからファイル名を発見するためだけに使い、数式・全条件の採用には必ず固定commitの全文または指定範囲を改めて読む。以下に直接入力の追加確認と採用範囲を記す。

## 二重八乗根の全トーラス還元と四曲線の残余

固定commitは上記57f6b7e615d4b97135d688f11752f98841d9eb6fのまま。源の非公開六関係・トップは転載せず、新しい変換と一般指標補題だけを正本へ記す。確認した直接入力は以下の通り。行範囲はツールへ指定した範囲で、短いファイルは全文を含む。

| 固定research/proofs以下 | blob | 今回の確認範囲と採用 |
|---|---|---|
| L_RESONANT22.tex | f5970d6ffe46e3567580918adb7a712b9047e4a7 | 1–160、rank-two全族・母数被覆の定理と証明 |
| FE_REPEATED_ISOMORPHISM.tex | 81efe247f20e1a94e43128f54339bb0f89ab0405 | 1–150、F全六関係・全非零母数・群 |
| CLIFFORD_ORE_REPEATED.tex | b52897e804775f833a96e79aa2bcc4bf4abcc491 | 1–190、Gの両符号・全非零母数・AS・群増大 |
| X_TWO_TERMS22.tex | 507e4c5393bdb94954477547874ee914141b2614 | 1–145、J全四q分岐・AS・全群 |
| K_CLIFFORD22.tex | dee483776491aac945b2f8b03f8b338e219b5ba4 | 1–120、K両符号・AS・全群 |
| L_LINE_I22.tex | 130bf663bc599bf3a03e1882b38061573e374edb | 1–120、M両符号・Ore AS証明・全群 |
| SQUARE_HYPERPLANES33.tex | b76f3b4ec90958e91aa1378f70e5421c85f67867 | 1–160、Eの全平方超平面被覆・表示・群 |
| DETMINUS1.tex | 3a9194ac4a21663ad78e124fb32e92fbe997c804 | 1–210、Q/Vの二平面表示と全非零母数で可逆な基底変更 |
| Q_ISOMORPHISM.tex | 450ed7ae9c1fddeaf59c570028442f0e928ce9df | 1–140、全h非零、特に重複境界を含む群と中山 |
| V_ISOMORPHISM.tex | 73ff1e652acbbbb27e4d86507eee8641ab8fb757 | 1–100、全s非零、特に重複境界を含む群と中山 |
| H_FILTRATION22.tex | d5e2ac624431dc73333e78e371df0a0bc1867c82 | 1–160、H全AS・表示・全群 |
| QUANTUM_I33_REDUCTION.tex | 5084c249a7e063a9335c218e9501cbd67d59707d | 1–180、射影直線の有限表・無限遠・同型条件 |
| QUANTUM_I33_COMPLETE.tex | fc94c4a4983b5db44376760e613e318ff71fe1dc | 1–220、全AS域集約、-1と無限遠のKoszulフィルトレーション証明 |
| MODULI_THREE_CYCLE_AND_TWENTY.tex | 55b88824ff019c447473e619aeb44eaab6648ef3 | 1–180、二重平面の全有限射影群・lambda=1でHへの正の同型・無限遠への多項式接続だけを採用。通常graded成分数・唯一性をindexed側へ移さない |
| QUANTUM_I33_SKLYANIN.tex | 37321c05118a847109c20efe61ff71f9cac5c5d4 | 1–150、通常域の正規二次形式と商双対Sklyaninへの接続を次手として確認。これを四曲線のindexed成分所属とはしない |

新しい一般補題は同変Koszul分解と全次数の重み成長から最高指標=detを一変数トーラス上で導く。公開 `verify_external_torus_reduction.py --input PATH` の入力は外部six relations、weights、parameters（非零）、nakayama_exponents、torus_parameter_exponent、expected_exponents。既定体Q(zeta16)、文字v。a=v^2としFのd、Gのtを変数として全Laurent域を確認する。F,G,J,Kのweightsは(0,0,1,0)、s=v^2。Mは(0,2,1,0)、s=v^6。Eは(0,1,0,1)、s=v。Jではq=a^j,j=1,3,5,7、G,K,M,Eは両符号。Q/Vでは固定DETMINUS1の基底を使いh=v、i=±v^4、weights=(1,1,0,0)、s=v^-1。全17ケースで全行同次性、係数分母とrank6小行列式のLaurent単元性、出力指数を確認した。これは特殊母数の欠落を防ぐ証明書であり、源の全AS性は固定の全次数証明を入力とする。Q/V全h非零への還元は全母数の二平面自己同型と中山公式から直接証明した。

次手の源トップは固定QUANTUM_I33_REDUCTIONのA1,A2,B1,B2からSA1,ZA2,XB1,YB2を種に回収する。右巡回で末尾中山固有値の負を掛け、全480交叉と切断階数6を検査してから使う。Hの六関係による探索的mod97(i=22,sqrt2=14)計算はaffine接77、軌道61、対向階数8。同じmod97でlambda=0,-1,1,2,3,4,7,infinityの八点も全て同じ三数値となった。二隣接切断階数6は確認したが、これはまだ成分所属・局所次元・形式環の認証ではない。四曲線全域の所属は以下の肯定的比較で決定した。通常twistの障害を成分所属の障害にしない。元係数・元テンソルは一時領域だけに置き、再開時はこの固定出典と変換規約から再生成する。

## 二重八乗根残余の全反転74像と全高位終端の還元

新しい `thm:repeated-eighth-curves-reversible` は固定QUANTUM_I33の全有限表と無限遠表だけを外部入力とする。非公開係数を保存せず、公開 `verify_external_opposite_symmetry.py --input PATH` に256 tensor、parameters、opposite_diagonal、nakayama_exponentsを供給する。係数体はQ(a)(lambda), a^4=-1。有限表ではopposite_diagonal=(-a^2,a^2,-1,1)、無限遠では(a^2,-a^2,-1,1)。源の中山指数は(1,1,5,5)。全係数が母数の多項式で定数非零係数を持つこと、両位置2,3の変換が常に可逆なこと、元の全捻れ巡回式と変換後の二対向交換の全256恒等式を厳密確認した。一般切断階数(6,6,8)も確認したが、全特殊点のAS性は前項の固定全次数入力による。lambda=1のH、0,-1,infinityを捨てていない。

採用した内部構造依存は `marked_gram_smoothing.tex:thm:all-bisymmetric-as-closure` の仮定・証明全体と `elliptic_reversible_pencil.tex:thm:elliptic-pencil-reconstruction` の既約性・既知楕円八次被覆型との一致であり、今回再読した。前者の長い印付きGram平滑化の全先行補題を独立に再監査したものではない。全AS両対称窓を楕円鉛筆閉包へ含めるので、接次元77や有限点対応に頼らずB所属を得る。四曲線の全同型・他成分との全交叉は別義務として残る。

探索時のmod97二次障害はlambda=2の16次元横断で共通一次因子を持つ二二次式となったが、これを全形式環やWalshとの交叉の証明には採用していない。隣接関係の対称化核は零、対向像の対称化核は一線という区別が明示的変換の発見に寄与した。探索値の全再計算は新しい所属定理の再現には不要である。

固定CLASSIFICATION_ATLAS.csv（blob e7936f57142f77f52b7d4fdd8619c95d42ecc6bb）の全39行を再確認した。位数1,2,4,8,16の件数は1,4,14,11,8。高位19終端は全域で既知成分または位数4以下へ還元済み。四単純位数4の全像は次項で確定した。源終端数・源成分数をtargetの成分数に移さず、全終端像被覆と周期1非交叉成分排除を分離する。

## 四単純位数4の全像・全忘却ファイバーと二鎖例外の所属

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fの `research/proofs/SEMISIMPLE_FOURTH_ROOT_SIMPLE.tex` を全文取得、blob f1df15403f4e01e8a4d5ef41d975935b15e50446。`thm:semisimple-fourth-root-simple` の全四Gm曲線・28点、全母数ASの二平面PBW証明、通常同型の非重複を点検した。132/52/598支持の外部消去計算は独立に再実行せず、固定全分類入力として採用する。sourceの全自己同型群をindexed群とはみなさない。

非公開表を保存せず、表で指定された巡回語・全非零係数から最高テンソルを外部で構成する。右一巡回ごとに末尾文字の中山固有値の負を掛ける。曲線I126/II359の両符号について、最初の二対二切断の行空間をRREFして6x16関係を `verify_external_bell_monomial.py` に供給する。symbols=[t], unit_parameters=[t]、Bell母数はIでt^-4、IIで-t^4、四置換は新定理本文通り。正規化チャートはIが(1,2,3,5,6,11)、IIが(0,1,3,6,7,11)。全480交叉・全Laurent単元・Smith階数11/因子(1十個,2)が両符号でPASSし、除外母数はない。

有限表示ではv^8+1=0、i=v^4と置く。I127/I254はt=v^n,n=0,4,8,12、I219/II315はn=4,12、II367/II375はn=2,6,10,14、II487はn=3,7,11,15と両符号。これで全28点を尽くす。外部JSONのsource/targetに256係数、cyclotomic_order=16,root_symbol=v,permutationsに四置換を指定し `verify_external_tensor_monomial.py --input PATH` で検算する。比較先はI219/II315が公開Bell M1、四つの4点行が公開二鎖例外P(i)+E0011+E0110,L=T(1,i)A、II487は同じ源のt=v^3,e=1代表。源係数と外部targetは公開repoへ保存・出力しない。

四つの4点行の置換は順に、I127が(0213,0213,1203,1203)、I254が(1302,1302,0312,0312)、II367が(2031,2031,2130,2130)、II375が(3120,3120,3021,3021)。I219は(2130,3021,2031,3120)、II315は(0312,1203,1302,0213)。II487は全位置恒等置換。各括弧の4桁は旧文字0,1,2,3の新番号である。28件全てQ(zeta16)で全256係数と飽和整数指標核がPASSした。28/26支持の指標階数12、24支持の階数11、最後のSmith因子だけが2である。

II487の代表にはsplit_limit.colors=[0,1,0,1]と次数2の射影テンソルを与え、次数集合{2,4}と全係数射影を確認した。この24支持の極限は上のII359用四置換で公開Bell M_iへ一致し、独立の29番目の比較として検算した。prime=97,root_residue=8では全Schur階数190、軌道微分階数60。完全なC65/Bell局所二枝定理 `thm:c-ore-sixty-five-component` と、M上の軌道次元上限59を先に使って所属を証明し、その後に接上界65で滑らかさと唯一成分を得る。境界への退化だけからC65所属を推測していない。

新しい公開 `verify_bell_exception_smoothing.py` はEのP(u)変形を全Q(i)(u)で確認する。両行列式は-(u-1)^2,-(u+1)^2、単純性判別式は2^16u^2(u-1)^4(u+1)^4。Bell座標と行列式を合わせ、generic ordinaryならEがWalshに入るという既証排除と矛盾するため、generic extraとなる。b=-(1+u)^2/(1-u)^2は非定数。mod97,i=22のSchur階数195と既知extra60所属からEの滑らかさを得る。既存の可逆split全次数AS、全二固有値Jordan、全単純曲面、Bell全同型、C65境界の全形式環を今回必要な範囲で再読した。新規性・独立監査・全原稿監査は未確定。

次の固定入力 `SEMISIMPLE_FOURTH_ROOT_BINARY_PLANE_COMPLETE.tex` は全文取得、blob a4039d09f85cd237ef69e8eebd94cc2ab9f012de。十スペクトルのうちFB1の八スペクトルは全epsilon/rhoで48表示、残る二つはsemisimple211全八行とFB2全二母数、非自明単冪twistを持つ。FB1はLBSV96の正規一次拡大、FB2は三文字PBWへの斜多項式拡大をAS証明に使う。次回は正規拡大の仮定とsemisimple211の必要な依存を選択点検し、全AS・被覆を採用してから全像を研究する。四単純の全同型・全restricted fiberは完了済みなので再探索しない。

## 位数4の二重固有平面八終端の全像

前項の固定 `SEMISIMPLE_FOURTH_ROOT_BINARY_PLANE_COMPLETE.tex` を全文読取り、十スペクトルの全被覆、FB1全48表示、FB2全二母数、純U^4なしの全行、全非半単純持上げの範囲を採用した。追加の固定 `research/proofs/SEMISIMPLE211.tex` 1–160行、blob d41edcba665f5c1bcb705fb2c64343440a9baaf5 から、`thm:semisimple211` と全八行の行列表示、全域の可逆な反復Ore構成、全同型の必要な範囲を確認した。ファイル探索だけ現default branchを使い、数学入力は全て固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fから取得した。

FB1の全48比較は既存 `verify_relation_symmetrizer.py --twist PATH` を使う。外部relationsは固定FB1、automorphismはdiag(alpha,1,rho^-1,rho^-2)、target_relationsは同じFB1のalpha=1,beta=beta/alpha,rho=1に、B=diag(delta,1,1,rho)のB tensor Bを右から掛ける。delta=iはepsilon=1かつalpha=-1だけ、他は1。cyclotomic_order=16,root_symbol=v,i=v^4、symbols/unit_parametersは空。j=0,2,3,4、両i、全rho、全許容epsilonで48件PASS。epsilon0の三チャート列は(1,2,3,5,7,11)、epsilon1は(0,1,2,3,7,11)で、全小行列式が非零定数である。

FB1のepsilon族の全次数AS入力は、今回既存opposite成分のW+t*v直線へ直接同定した。公開 `verify_external_open_orbit_component.py` に任意の外部comparison_relationsを加えられるよう拡張した。固定q_iの六関係のb²+d²行へt*a²を加えた外部入力を両iで使う。既知直線の全Schur式・連続関係像・巡回式の再生成に加え、comparison_relationsが全tで正確にW+t*vの行空間となることを確認し、parameter_scale=1、定数チャート(1,2,3,5,7,11)、det=-1を得た。したがって今回の肯定的所属には外部FB1のLBSV96への新しい適用を追加仮定せず、保持する全二軌道AS直線を使える。48源表示からの変換と既知四類の非同型性により、各閉類16、各開類8のrestricted fiberを得る。

FB2は外部relationsを固定全(x,y)表、automorphism=diag(1,i,v,v^-1)として同じ円分体checkerへ供給する。target_relationsは公開Ore表示のa=-1/(xv),b=-i/(yv),C0=C1=0,C2=-v/(xy)、文字順U,T,X,Yを源a,b,c,dの順とする。symbols=unit_parameters=[x,y]。全49番目の比較はQ(zeta16)(x,y)でPASS、三チャート列は(0,1,2,3,6,7)、全入力分母と全小行列式がLaurent単元である。円分体恒等式が両共役を覆う。既存の全三係数二次錐型定理からAS・Q所属を得るため、有限次数をAS検査の代用にしない。

純U^4なしの層は個別係数表を再取得しなくても、全語の多重次数(2,1,1)を使って処理できる。H=diag(1,1,h,i/h),h^4=iでは全48語の最高指標がi、nu H^4/i=Iであり、全母数・全行列Jordan型に有効である。非半単純中山の持上げは固定源の通常単冪自己同型twistなので同じindexed像を持つ。全八終端の還元が完了し、計28/38終端を処理した。残るorder4五、order2四、CY一の10終端と、周期1非交叉成分の排除を区別する。次の固定SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_COMPLETE.texは全文取得済み、blob ac73ec5c62b18a7ead98484544fab523d3956704。純成分なし、純関係階数2の一方純・両旗、混合階数2の零隅・接線・割線の全被覆を読んだ。参照先の個別全域証明と全indexed像は未採用であり、次にそれらを選択取得する。

計数は固定CLASSIFICATION_ATLAS.csv（blob e7936f57142f77f52b7d4fdd8619c95d42ecc6bb）全39行へ戻って確認した。二重固有平面の源ファイルは十参照スペクトルを扱うが、終端表に入るのはFB1の八つだけで、j=1とその共役は補助スペクトルである。したがって還元済みは19+1+8=28終端。未処理の位数4は二平面一つ、quarter signed hyperplaneの正反対二つ、scalar quarterの正反対二つ、計五つである。位数2四つとCY一つを加えて残り10。

## 位数4二平面の全諸曲線と二つの残余表示

固定commitは引き続き57f6b7e615d4b97135d688f11752f98841d9eb6f。二平面全被覆の本文に加え、次の六証明を全文読んだ。通常同型の表と全母数ASのPBW/Koszulフィルトレーション、純・混合階数の全被覆、特殊値と全単冪持上げを入力として採用する。外部の全支持消去・全イデアル分解は独立に再実行していない。

| research/proofs/内の固定ファイル | blob |
|---|---|
| SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_SINGLE_PURE_COMPLETE.tex | ca423c82a1d47cdfcbbf32e536bbc85d9f60b0c5 |
| SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_OPPOSITE_FLAG.tex | 5458dc2b121621f2194e4aa4409f2b9bf23f2bcf |
| SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_DIAGONAL_FLAG.tex | b97b9663aad760b602706bf4eab3d19e83e97611 |
| SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_ZERO_CORNER.tex | 71a0502bf220f1320e297fff21758e88c5e58633 |
| SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_MIXED_PENCIL.tex | 4420e0b199cb5373e0ff3fc87252dca2ccd09cc2 |
| SEMISIMPLE_FOURTH_ROOT_TWO_PLANES_SECANT_CURVE.tex | 470be31eedef2ed2299f889035df8b741dbf393b |

元テンソルの生成規約だけは固定code/semisimple_fourth_root_two_planes.py（blob d979b1da9b6a4830064ee0069296c47c9e3e93fc）とcode/semisimple_fourth_root_two_planes_mixed_rank.py（blob a2f153906eba292e75b03785ab3cc0e87f3d7a09）を読んだ。私有係数表を公開repoへ保存しない。必要時は各源の純六係数・K・GまたはCを外部で入力し、末尾中山固有値の負を掛ける右巡回で全256係数を生成する。UV順はac,ad,bc,bd、VU順はca,da,cb,db、純順はaa,ab,ba,bbおよびcc,cd,dc,dd。両純階数二のGは源のHから、片側純Gは源のLとQから、混合階数二は源のK,Cから復元する。今回この方法で全四次数の巡回整合を直接確認した。

公開verify_external_opposite_symmetry.pyを有理母数、定数pre_basis、klein_cocycleへ拡張した。係数はQ(zeta16)、root_symbol=v,i=v^4,s=v^2。分母は指定unit_polynomialsの積の冪を割ることを多項式gcdで確認し、元トップに非零定数係数を要求する。非共鳴割線はunits[z]、対角曲線はunits[t]、共鳴曲線はunits[b*b-2]、反対角旗は空で全アフィン直線を含む。全256式、定数基底の可逆性、両隣接階数、反対階数の上界8を確認する。Kleinの場合は総文字1と四色2211または1122も確認する。特殊値の四色階数は全AS・和6と一般階数上界から証明し、一般計算だけで全点を認証しない。

反転像のDは全表示でdiag(1,-1,i,-i)。対角旗第二列挙のx/y二表示、最後の全t曲線、t=2sでx=y=0とx=0,y=1、片側純量子孤立表示、零隅点、全非共鳴割線を検算した。円分共役が残る根・逆側を覆う。負像は反対角旗の全z、接線z=±iでD=diag(1,-1,1,-1)、共鳴z=±1の全bでは本文Eの逆をpre_basis、D=diag(1,-1,-1,1)、klein_cocycle=trueとする。後者の境界A=D=0,B=1も比較した。A=0,B=D=1の境界は二つの明示的な源母数曲線と閉性で処理し、個別比較の未実行を実行済みとしない。共鳴の新しいE,Dと変形は本研究の正の所属証明であり、源の通常同型分類と区別する。

公開verify_external_eighth_images.pyのsupport_twistに任意の元中山指数・最高指標・円分位数を指定できるようにした。元指数[4,4,12,12]。純なしの全96語は[0,0,2,2]、片側純P=Z=0の全Q,Dは[0,4,0,0]、単一f/tは[0,4,2,14]、単一x/yは[0,4,14,2]、対角旗第一曲線は前者、割線交換型は[0,2,2,0]で確認する。最高指標は全て4。これらは支持だけの恒等式であり、関係階数・AS性は源に依存する。片側純対称/交代のf=y=1は、2|2行空間から六関係を回収してquantum_limitへ供給し、weights=[0,0,1,-2]で全480交叉・四切断・24語の量子関係空間・全四三角積・重量差0,1,3を確認した。対称形一根と交代形両根を実行し、円分共役を含む。

円分係数の読取りは形式根の多項式をHorner評価するよう変更し、非零分母の逆を正確に取る。有理関数の生の表現比較では同値な分数が不一致となる場合があるため、巡回・対称の式は差の厳密零で判定する。これは検算の偽陰性の訂正であり、数学的包含の変更ではない。変更後、旧二重八乗根の有限全族・無限遠と旧四単純位数8のsupport_twistを回帰しPASSした。

残るXは片側純対称形第四行とそのi共役だけであり、hの二根は源で同じ通常類である。元入力は既に全文取得済みで周辺六証明を再読する必要はない。対向核の比較と最新の次手は以下を参照する。

## 二平面残余の核鉛筆不変量と四分の一超平面の全像

Xの両対向核をQ(i,sqrt2)上で求めると、行列式の幾何学的零因子の重複度は(2,1,1)となる。保持するWalsh階数14表示の全曲線では(2,2)なのでindexed非同型である。新しい公開verify_external_opposite_pencils.pyへ外部tensor256,cyclotomic_order=16,root_symbol=vを渡す。sqrt2=v^2-v^6,i=v^4とし、expected_multiplicities=[[1,1,2],[1,1,2]]を指定する。公開比較先はverify_walsh_rank_fourteen_orbits.pyのframed_tensor(False)、四原子[1,1,sqrt2,0]から再構成し[[2,2],[2,2]]を確認した。両隣接6・対向14・核2も確認する。多項式環上の平方自由分解を用い、既約因子の次数と無限遠の根を正しく数える。これは30節点四次三様体型全体からの排除ではない。

Xのmod97,i=22,sqrt2=14では既存quartic_center checkerで五次までの経路次元4,10,20,35,56と中心行列896x140の階数135を確認した。center_tangent checkerは全15横断一次方向で次数1–5の平坦性と中心持上げ障害階数0を返した。標数零・高次の持上げや成分所属へ昇格しない。Xはa,bによる商が反交換二文字平面で点直線を持つため、有限20点専用の入力仮定を満たさない。最初のa=1チャートが零次元でも全点スキームの有限性は従わない。

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fから、research/proofs/SEMISIMPLE_QUARTER_SIGNED_HYPERPLANE.tex（blob e9b59ad328e90c23d041ada574dcbda01d486402）とSEMISIMPLE_QUARTER_SIGNED_HYPERPLANE_BASES.tex（blob 9dd752134b1cf47a35c363260bcddcffc1af704c）を全文取得した。内在二平面による構造定理、補直線次数高々三、全フィルター・三次二型の被覆、PBWおよびKoszul filtrationの全閉値AS証明、非自明単冪自己同型がないことを採用する。外部全消去コードは独立に再実行していない。新しい通常twistと両対称化は本研究で構成し、源の通常同型分類とは区別する。

全支持を公開verify_external_eighth_images.pyのsupport_twistで確認する。元指数[4,4,4,12]、最高指標4。フィルター対角のF31側は[8,12,0,0]、F13側は[12,8,0,0]、孤立形は[2,2,0,0]。三次第一型h²=-1（全v）またはv=0は[4,0,0,0]、h²=1（v=0,1）は[4,8,0,4]。三次第二型のスカラー両根はa=xとし[4,12,0,14]でCYとなる。実行は最大支持32,32,24,32,32,32,32語の七件で、係数零・全例外母数は支持の部分集合なので同じ指標式が成り立つ。源の係数表・証明本文・元テンソルは公開repoに保存しない。

三次第二型の反対角全曲線は、源のalpha=1,delta=dとalpha=0,delta=1の二チャートから全256係数を外部生成する。右巡回で末尾がx,y,zなら-i、tならiを掛ける。公開verify_external_opposite_symmetry.pyへ元指数[4,4,4,12]、opposite_diagonal=[1,1,-1,v^4]、母数[d]または空、unit_polynomials=[]を入力する。全256対称式、非零定数トップ係数、可逆定数D、両隣接6・対向8が両チャートでPASS。全AS域alpha²+i delta²≠0を保持し、除外点をASと認定しない。既存の全両対称AS閉包定理を適用して反転74への肯定的包含を証明する。これで正反二終端を加えて計30/38終端、残りは位数4二平面一・scalar quarter二・位数2四・CY一の八終端である。

次の固定SCALAR_QUARTER_ALL_BASES_COMPLETE.tex（blob d73951095dc0373a2e904067098d53431ce00c62）は全入口を取得した。非空基底のcor:scalar-quarter-nonempty-completeが次の必要入力であり、その係数表・全域AS・空基底排除の依存はまだ採用していない。当該ラベルは固定SCALAR_QUARTER_NONEMPTY_AND_THREE_BASE_SPECTRA.tex（blob e5d7200e4f79fedca48d7b4e114789d1e29cd573）にあり、その全文も取得した。交換子数1/2/3、基点正次元、有限長4/3/2/1の全参照を列挙するが、それぞれの分類・AS証明は未採用である。次に一層の直接依存を選択取得する。XのWalsh標準表示への直接比較は否定済みなので再試行せず、必要なら正の変形・一般核鉛筆構造に切り替える。新規性・独立監査は未確定である。

## スカラー四分の一型の全二・三交換子像とトーラス判定

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fのresearch/proofs/から次を全文読んだ。二・三交換子の全被覆を外部分類入力とし、個別残存族の全域PBWとKoszul--FrobeniusによるAS証明を確認した。上流の全射影排除・全消去を独立に再実行したものではない。

| 固定ファイル | blob |
|---|---|
| SCALAR_QUARTER_THREE_COMMUTATORS_COMPLETE.tex | c7c6b58fcb0503c5cb60349352345b415d23d0d5 |
| SCALAR_QUARTER_ZERO_SYMMETRIC_BLOCK.tex | 01e0c7c3594b45e4986a280a5da4c985c545f5e6 |
| SCALAR_QUARTER_TWO_COMMUTATORS_COMPLETE.tex | 40d7a36c81b2a65211f925a01dae3b6c2321ad44 |
| SCALAR_QUARTER_CONIC_OUTSIDE_COMPLETE.tex | 23cc1c4e1d24e106678b807b21a92d1781ff5b1c |
| SCALAR_QUARTER_SEGRE_COMPLETE.tex | 1d21ec809cd01741a5e76b0d204d5cb5972482c5 |
| SCALAR_QUARTER_TANGENT_LINE_COMPLETE.tex | fd9f0e01d23fd793ddcb744a9cb60782b420142b |
| SCALAR_QUARTER_INTERSECTING_LINES_COMPLETE.tex | d72691c6d5daf071dd85e7fa34d84c4bcf43495b |

一文字独立倍率の補題は商のAS性やOre表示を仮定せず、保持する全次数の最高指標=行列式を使う。本研究の原始トーラス整数判定はD mod4の必要十分性を証明し、D=0の障害を指定トーラスだけに限定する。固定TERMINAL_FAMILY_PRESENTATIONS.tex（blob90cb456b5a79ccdcdeb105978b7959f09ff8bb90）も全文取得した。同稿のTCに対する通常twistのCY/負CY障害とは矛盾しない：新判定ではTCの重み(0,1,2,3)、D=6は二対二符号像へ送るのであり、CYを与えない。本稿でのTCのWalsh所属は別の全量子流入定理による。

二交換子の全九表示をverify_external_torus_reduction.pyへ外部入力する。cyclotomic_order=8,root_symbol=v, sigma=v²、元指数[2,2,2,2]、torus_parameter_exponent=2、出力全零。weightsは本文の独立文字だけ1とする。三曲線だけparameters=[q]、他は空、Segre Nの根はzeta=v。係数分母はqの冪だけで、固定源の除外母数は別途保持する。円錐Dだけrank_columns=[1,2,3,6,7,14]を使うと単元小行列が全q≠0で有効となる。この任意指定をcheckerへ追加し、旧repeated-root Fの入力も回帰してPASSした。指定なしの従来動作は変えない。全九件の斉次性・階数六・指標式が厳密PASSである。

三交換子のFは既知の可換多項式環の通常twistである。TC/CLの固定六関係をverify_external_eighth_images.pyのquantum_limitへ供給し、weights=[-1,0,0,-1]とする。全480交叉・最高直線・全四切断・全24量子語と関係空間・全三角積をQ(i,sqrt2)上で確認した。重み差はTCが0,1,2、CLが0,1である。CHはweights=[0,0,0,0]で同じWalsh量子類を確認した。全AS性は固定源の全重なり解消とFrobenius双対を入力とし、有限計算を全次数証明へ置き換えない。源の係数表・元テンソルは公開repoに保存しない。

次の一交換子層の入口も取得済み：SCALAR_QUARTER_ONE_COMMUTATOR_COMPLETE.tex（blob d3e38de27f00beac7d1d6d3a902b8137c1597070）、SCALAR_QUARTER_POSITIVE_DIMENSIONAL_BASE_COMPLETE.tex（blob ba15a1f01c3bc873dd5067e1969f63d21409870a）、SCALAR_QUARTER_FOUR_INDEPENDENT_POINTS_COMPLETE.tex（blob d3ca92747e22ec94de90d1565594403de15747b2）。後二つは1–170行指定で末尾まで取得した。各表示の個別全域分類をまだ一括採用していない。MODULI_PRIMITIVE_POSITIVE_COMMUTATORS.tex（blob3665b4713361e80c215707814a63b542eb684016）も全文読んだ。有限射影群の残余A_v,C_u,Q1,Qcon1を選択取得する入口として使い、通常graded成分の個数・次元・一意性をindexed側へ移さない。次は正次元または有限一交換子の一群を、独立倍率と原始トーラス判定でまとめて処理する。一・零交換子が残るので還元済み終端数は30/38のままである。

直近の入力SCALAR_QUARTER_SMOOTH_CONIC_COMPLETE.tex（blob d304fcc81414c39299eba6320f51860b894b16e7）も全文取得した。全tauの反復Ore・PBW証明、二類の全被覆と全群を読んだ。有限自己同型H=diag(i,-1,-1,1)は全六関係を保つ。次は最高指標iを厳密検算してCY還元を完成する。非連結群の最高指標へトーラス補題を無条件に使わず、トップを直接比較する。

## スカラー四分の一型の既存被覆接続と正次元CY表示

正交換子数全体のAS4-POSITIVE-COMMUTATORS-COMPONENT-COVER、零交換子のAS4-ZERO-POSITIVE-BASE-IMAGES、AS4-ZERO-PLANAR-FOUR-IMAGESは既存の有効な結果である。再開カードの「次に一交換子全体」という指示はこの保持済み被覆と整合しなかったため訂正した。新しいCY表示は既存被覆の補強であり、円錐の反転74・TのWalsh75の再検算を新しい成分包含と数えない。

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6f、research/proofs下の直接入力：

| ファイル | blob | 今回の範囲 |
|---|---|---|
| SCALAR_QUARTER_SMOOTH_CONIC_COMPLETE.tex | d304fcc81414c39299eba6320f51860b894b16e7 | 全文、全tauのAS表示 |
| SCALAR_QUARTER_REDUCIBLE_CONIC_COMPLETE.tex | b066629d12839ab11073ba49b7b5dbfb5c9736f3 | 全文、全tauのAS表示 |
| SCALAR_QUARTER_EDGE_COMPLETE.tex | 2740a55a4d62bbd00edefdff6d03b978256bb7a8 | 全文 |
| SCALAR_QUARTER_EDGE_MATRIX_COMPONENT_COMPLETE.tex | c61b0614e1bd025fe0fd68d843aed68bb4fdefa2 | 全文、QEM10の全行列成分 |
| SCALAR_QUARTER_EDGE_NONZERO_LINE_CHART_COMPLETE.tex | d356619bae83259a1aa43acea9071c67718b6af9 | 全文、Sの全AS性 |
| SCALAR_QUARTER_LINE_DEGENERATE_PENCIL_COMPLETE.tex | da4791172f568b0eaec1dbed9d3f870aa4413edb | 1–95,166–203行、全域定理とOre証明 |
| SCALAR_QUARTER_LINE_RANKTWO_BINARY_COMPLETE.tex | 75f2edeb68cc86794fe5928f086e02c115425d23 | 全文を再確認、全lambda,hとT |
| SCALAR_QUARTER_LINE_RANKONE_BINARY_COMPLETE.tex | 9c657eb04ab39bc4d54043afa524cb03d9a1a70d | 1–95,141–158行、全etaとPBW証明 |

verify_external_torus_reduction.pyにはunit_polynomialsを追加した。既定は従来どおり全parametersの逆元、空配列では全アフィン域を許す。分母と指定階数六minorの分子・分母は、許した多項式とのgcdを反復して定数に落ちることを確認する。一般RREFの余分な零点を全域条件に追加しない。五入力はorder8、v²=i、元指数[2]*4、出力[0]*4。本文の重みとtを用いる。A_Mはparameters=[m,n,p,q]、unit_polynomials=[]、rank_columns=[1,8,9,3,7,14]、源ASのdetM det(I-M) det(M-iI)(detM+i)≠0は別に保持。退化束はparameters=[t,p,q,r]、units=[]、列[4,12,13,8,11,9]。Bはparameters=[l,h]、units=[(1+i)l+1,(1+i)l+i]、列[4,12,13,8,9,11]、指数6、全hとlambda=-1も含む。Dは本文の一定基底変更後、QQ(i,sqrt2)(eta)上のRREFを供給し、units=[]。五件と旧二交換子九件・repeated Fの十回帰がPASS。

円錐二族は全480交叉から最高核をQQ(i)(tau)上で作り、abcd係数1で正規化すると全係数が多項式となる。support_twistへorder16、H指数[4,8,8,0]、元指数[4]*4、最高指標4、出力[0]*4を渡し、全tauでPASS。非連結群に行列式指標補題を拡張しない。opposite_symmetryへD=[1,-1,-1,-1]を位置2,3に指定すると全256恒等式がPASSし、既存反転所属を再確認する。Tはweights=[0,0,-1,-1]、量子極限の全480式・全四切断・三角積をPASS。非公開入力や導出係数表は保存しない。

有限射影群側の全像接合ではMODULI_COMPLETE.tex（blob3047ecc372e8478dedafa8763ca5a1079559f968）を全文再読し、七源閉包の全点被覆部分を外部分類入力として採用した。H/I/C/Wの既存全AS像定理と、五・六辺・平面四点・零補正の既存比較を接続する。最後の三行は最高核が直線となる源開部分上の正則射と閉性で全AS境界へ延ばす。MODULI_QUARTER_TWO_POINT_RIGID.tex（blob3ffd50d924c0f8344c64eafb1285479ee6d600c3）全文を再確認し、零補正源が単一軌道閉包であることを使用した。L21⊂L111⊂Iの固定源包含は外部入力であり、独立再実行とは記録しない。H/I/C/Wの大規模計算も今回再実行していない。MODULI_PRIMITIVE_CYCLIC_CONTRACTION、MODULI_PRIMITIVE_LENGTH_TWO、MODULI_QUARTER_LARGE_BASESの前掲固定blobも全文再読した。

正次元群側の入口としてMODULI_TORUS_TOTAL.tex（blob51dcf7862be2ec9616fde437e1d1b571f50ac446）、MODULI_RESIDUAL_COUNT.tex（bloba96e81149a27bca2ef177405dfc730b3630eda84）、MODULI_STABILIZER_COVER.tex（blob562826c9544386b768cd518959fa092abe34c48e）、MODULI_TORUS_0112_COMPLETE.tex（blob587222f15ad517850ba7e5f587926d4e5b849167）、MODULI_SHORT_SCALAR_SPECTRA.tex（blobbd75c37dbcaeaafb41256a98004c0ab8c734582d）を全文取得した。検索はパス発見だけに用い、数学的入力は固定commitをfetchした。

その後、全トーラス側は六重み表に依存しない内部の整数議論で縮約した。Dが4の倍数なら原始八乗根tでtwistし、固有値はsigma t^{-D}(-1)^{d_j}となる。奇重みはちょうど二つなので位数四二平面型で、元の非スカラートーラスはtwistと可換して残る。既存二平面の全通常表示の未処理二行は全群Gm×mu2であるため、正次元射影群のこの表示はそれらの通常同型類ではない。これをindexed不変量の比較と取り違えない。六重みの個別係数計算は不要になった。source0112の十二成分数やその係数表を新たな分類入力へ昇格していない。

非トーラス正次元射影群側も次項の全単冪還元で処理した。六重みや全七単冪成分を個別に再計算せず、スカラーの全自己同型群と有限最高指標を用いる。

## スカラー四分の一型の単冪側と全二終端

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6f、research/proofs下の次の直接出典を全文読んだ。

| ファイル | blob | 用途 |
|---|---|---|
| QUADRUPLE211_QUARTER_ORBITS.tex | a1d46578f68df19176f6531de006d168ca32a013 | 全正規形、Oの四つの全二母数域、全特殊値の全群 |
| QUADRUPLE211_QUARTER_REGULARITY.tex | 89fe3ce38ceab4944c6c4323781e29d98adbd417 | 全最高重み型と下位係数のPBW・双対Frobeniusによる全AS性 |
| QUADRUPLE31_QUARTER.tex | 059ff582c03e093f87b8f556d0fb04b005f51879 | 全二行、全母数でGm²を含む群 |
| QUADRUPLE22_QUARTER.tex | 568add59aa0750fe6a20fc74c551814d7fdbd5f4 | 二鎖の全排除とPfaffian・指数増大証明 |
| MODULI_REGULAR_UNIPOTENT_TOP.tex | 38aa2bb9f2c1eb0d85b85cdf8c1c14f9fe653f7a | 長鎖と原始四乗根スカラーの不両立 |

内部のverify_scalar_quarter_unipotent_exclusions.pyは外部の係数表を使わず、全256語の原始巡回60次元空間をQ(i)上で作り、指定冪零の全核を重み別に計算する。Jordan4の非零次元は重み1,2,3,4,5に1,1,3,2,3、重み6以上は零。Jordan22は重み0,1,2に3,13,6で、最高部分の4×4/8×8交代ブロックの全四次Pfaffianの係数行列は階数21。選んだ21次minorは非零の厳密円分数である。これは固定排除証明の有限入力を再生成したもので、有限検査から全次数AS性を推定しない。新しい排除定理の初出を主張しない。

残るOは源順(a,u,b,c)、epsilon=delta=1、全A,Bで、H=diag(1,1,-1,-i)が全群のr=-1,t=-iに属する。N=E01と可換するため半単純解除後にも作用し、最高テンソルの一定aubc係数1から指標iを得る。H⁴=Iとtwist公式により全域CY。非連結群の指標を行列式から推定しない。外部30座標を固定ORBIT表のOへ代入し、全巡回式とN不変式からQ(i)[A,B]上の全256語を再構成した。公開checkerの符号規約では右回転係数は-i、逆中山はi。全支持44、非零一定係数1、二対二の零始まり行・列(1,2,3,6,7,11)のminor1を確認。一般RREFのA²のminorは用いずA=0も含む。support_twistへorder8、指数[0,0,4,6]、元中山[2]*4、最高指標2、出力[0]*4を与えてPASS。元係数表・テンソルは本repoに転記しない。

各自己同型は中山およびその単冪対数と可換するので、非半単純表示のトーラスは解除後へ残る。この事実と全群表により、O以外のJordan211および全Jordan31を、トーラスなしの残余から除く。有限群・トーラス・残る単冪の三場合で全スカラー±iを尽くし、32/38終端へ更新した。源の通常群とindexed群、全像還元と全AS対象被覆は区別する。

## CY三交換子以上と二つの源閉包

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6f、research/proofs以下の直接入力は次の通り。全係数・全場合の構造結果を採用し、全通常軌道分類の独立再監査を主張しない。

| ファイル | blob | 確認範囲・用途 |
|---|---|---|
| CY_VERONESE_EXCLUSION.tex | b7cb1adf01007344b79fba60cdfa62b039428444 | 全文、c>=3のSS成分排除 |
| CY_THREE_COMMUTATORS_REDUCTION.tex | 17e6df7f4eab519ca805b3b3399f1ed122d7935d | 全文、五外積型、volume非零で最大等方、alpha商の全AS性、betaの全導分表示 |
| CY_FOUR_COMMUTATORS.tex | c81b1767883d6295aa6c8c4673e101d8b408aa01 | 全文、全Hamiltonian導分表示を採用。全軌道表のtargetへの移植なし |
| SCALAR_LARGE_COMMUTATORS.tex | 4d3888813f9294a752e6650444fce42695e09295 | 全文、c>=5の全三類のOre表示 |
| MODULI_CENTRAL_TERMINAL_ORDINARY.tex | a7140ce9bba13b900119ec795d7976010e578786 | 全文、六関係独立な全係数域とAS商部分族の同じ通常閉包 |
| MODULI_CY_FINITE_COMPLETE.tex | 78c025e997f8cbee8fd1d1d7823918a6147f3c39 | 全文、有限射影群側の十四源閉包入口 |
| CY_COMPLETE.tex | c490fe1d09dae1ced2b7a4be19a85745cabb98c1 | 全文、全層の所在だけ。未取得のc0/1全表を採用済みとしない |

固定papers/as4-moduli.tex（blob20ab871c28532d2cc0c2bba63bdf557d78eed6f0）の1791–1962、2862–2908、3023–3048行を選択して読んだ。Zcy3の稠密四点AS族・非等方全源束の閉包、Zceの定義族と全potential係数の規約を確認した。新しいtarget包含には源23/22の成分数や接計算をtargetへ移さず、稠密源の像と最高核正則射を使う。CYの混合反巡回テンソルについて、s=(12)(34)、tau=(1234)の積が両反対交換になる恒等式は本repoの新しい接続証明である。verify_cy_mixed_reversal.pyが全256語から反巡回66、混合45、SS零46、KK射影volume1をQで再生成する。外部係数表を転記せず、AS性を有限計算から推定しない。

c>=3全像はB74・P67・S23に入り、非等方Zcy3と中央Zceの全AS境界もそれぞれB74・P67へ延びる。後者は特殊点のAS商仮定を追加しない。二つの十四源閉包を処理したのであり、全CY・全indexed成分・全ファイバーを完成したものではない。

## CY二交換子全域の四面体型・二次錐型と共有平方二源

固定MODULI_CY_SMALL_COMMUTATORS.tex（blob6d1ae5612221602c3feafa013f6f1d246d968acd）は全文、CY_TWO_COMMUTATORS_VERONESE_MIXED_RANKTWO.tex（blob8ca7ebbdea10290adba4704199f1cbe075ce4b34）も今回151–264行を加えて全文確認した。全c2通常像が量子Q_qとVeroneseの二閉包に入り、VR全t(3t+1)(t-1)!=0と全rがPBW・ASであること、全特殊群と追加係数・I・VM1の包含を採用する。

新しい軌道流入補題は、連結四位置群が各成分を保つことと、多項式窓を通る全六成分の決定を組み合わせる。固定対象の軌道閉包が多項式窓を含むなら、その対象を通る全成分も多項式窓を含む。一般対象の同型類が動く任意の変形から同じ結論を出してはいけない。

再現入力は固定VRでr=(0,0,0)、parameters=[t]、point={t:2}の六行16列、contraction_weights=[1,1,0,0]、modular_prime=97をverify_external_relation_families.pyへ渡す。元係数表・テンソルは本repoへ保存しない。全480核を点で解き、同じ255階数チャートでt微分を解く。係数はQ(t)、計算器は既定Q(i,sqrt2)で厳密に処理する。軌道59・軌道+微分60、97上隣接6/6・対向12・接上界66がPASS。初期六行は全母数で一定の交換子、最小重み(2,1,1,1,1,0)、補正重み差0/1/2。一点のpivot determinantは(t+1)(3t-1)(3t+1)^2/[32t^3(t-1)^3]であり、これはt=2での微分計算だけのチャートである。t=-1,1/3を全像から除外しない。

中央Pは接上界、純平方Nは対向階数、量子Lと導分S23は一般軌道上界58で除く。E3は射影次元59・開アフィン軌道60だが、Veronese源は一般gradedAut次元3から全飽和像の一般アフィン軌道が59以下である。飽和像の微分下界60と合わせE3包含を除く。全六成分被覆と既約性により肯定的にQ62へ入れ、その後全AS境界へ最高核直線の正則射で延長する。量子源には同じ延長でL60。これでCYc>=2を五既知成分で被覆した。

共有平方二源の直接出典CY_ONE_COMMUTATOR_SHARED_RANKTHREE_SQUARE_COMPLETE.tex（blob1030aca9f10181aa6090fb9af3998a670393dde6）は1–100、143–164行を確認。SRQ1–5の全母数と特殊群、AS性の二つの独立性因子1-kappa²を採用。固定papers/sections/spectra-opening.tex（blobf804fd1f1f3f1f15dc4cf8e363fca9adb28f3e27）1–176行を読み、rank-two-amalgamとshared-square-amalgamの全次数証明・左右自由基底・埋込みの条件を確認した。新しいtarget包含はその外部AS性と有限窓の滑らか認証を組み合わせる。

SRQ1へkappa=3,z=5,h=±i/4,ell=m=0を入れ、Q(i)上の全480最高交叉核から最高テンソルを再構成する。核1、i=22/75 modulo97で両方の隣接6/6・対向8・軌道61・Schur階数181（接上界75）を得る。verify_external_finite_window.pyへprime97と256剰余係数を外部入力すると、射影四層は基底次数(1,3,1),(3,4),(2),一点で全て有限。有限台と接上界75から既存命題が一意の滑らかなB74点を認証し、二源の全AS境界も同じBへ入る。非被約性・点数を推測しない。二つのsource成分を二つのtarget成分として数えず、全forgetful fiberは未決定のまま維持する。

## CY一交換子の中央・反転接続と四交差の通過成分

固定MODULI_CY_EXTERNAL_AND_DIAGONAL.tex（blob9d1e6f0615f860853cf22d0a0439247739d753af）とMODULI_CY_DOUBLE_SPLIT_REMAINDER.tex（blob467023589563fb2a21ac1ba8b02cebb2557ab332）は全文確認。Zisoの全九表と他射影の外側境界、ZddのDC1/DE2境界を採用する。前出MODULI_CY_SMALL_COMMUTATORSのZfd/Zfsも全AS閉包を対象とし、一般点だけで終えない。

直接AS入力はCY_ONE_COMMUTATOR_DOUBLE_SPLIT_ISOTROPIC.tex（blob53d0e9f011d1d081d5b055f4366078dd4483b01a、1–115行、PBWと全許容域）、CY_ONE_COMMUTATOR_DOUBLE_SPLIT_DIAGONAL_NONISOTROPIC.tex（blob503c38f37bad8d61c8c71b6577ab7c15b393e59b、全文、DD6の十イデアル）、CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_DECOMPOSABLE_REGULAR_EXTENSION.tex（blobb0b0c4b80d33e74639f24cda519418a6499732ee、全文）、同OPEN_REGULAR.tex（blob1dc2beebb7cca85dcd976ca80334cdf952146847、全文）、CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_NONDECOMPOSABLE_REGULAR.tex（bloba888bbaea62841b553d28e2993b58699ec8202f9、全文、FNRの十四イデアル）である。分解四交差のFRE4と非分解のr!=0,1は全次数Koszul filtrationの条件であり、有限Hilbert検査で代用しない。

外部構成コードはcode/verify_moduli_cy_full_cross_component.py（blob78645e5f7cff04342c9a4cf074c93a66c34a1ac4、1–115行）、verify_moduli_cy_external_components.py（blob32d9a65f0d7453560cb8e47184baf34e28c3a88b、全文）、verify_moduli_cy_cross_support.py（blob62a6d4f1cd9f6082ec9eaf75135bc5dfbec329a0、1–86行）を確認した。以下の共通prefixはcode/verify_cy_one_commutator_である。

| suffix | blob | 読取範囲 |
| --- | --- | --- |
| double_split_cross_triple_reduction.py | ce8cb506f474608fa39c84396de868bd6428ff0d | 全文50行 |
| double_split_external_both.py | 87d527f282c8a3ff1501c83bea75394da5680b7f | 全文 |
| segre_two_squares_external.py | 91c8f23ac6402e67ce82c4efc2d0a87d85364117 | 1–100行 |
| rankfour_projections.py | 883a4559c74bbf4693bc65e2580aa239eda79aa1 | 全文 |
| double_split_full_symmetric_candidates.py | 7b1ca8a25a6ddc3a8772051e0f17574c3f6d5efe | 1–65行 |
| double_split_isotropic.py | bd00bf1e124ca4f214083134977a52ba459a837f | 1–80行 |
| double_split_diagonal_nonisotropic.py | 7b19d5177d2924f4ad3a8e1318b542cfbb916ea7 | 1–78行 |

tensor_quadの対称化係数はcode/verify_cy_three_commutators_reduction.py（blob1b5c665f70a8ba4cfbe7daf4068a82f6ab87aead、1–45行）、Kと巡回規約はverify_scalar_large_commutators.py（blob2bea232dd16d7521b35b4ec248aad98878ba152f、1–48行）で確認した。これらの係数表・証明本文・最高テンソルは本repoへ保存しない。

再現：DI1のHn(s,A,B,C)を外部構成し、verify_external_central_twist.pyへtensor、parameters=[s,A,B,C]、twist_diagonal=[1,1,-1,-1]、central_vector=[1,1,0,0]を渡す。Q(i)(s,A,B,C)で反巡回性、最高指標1、変換後CY、中心三関係包含がPASS。これは稠密開の有理恒等式の検算であり、全AS境界は最高核正則射とPの閉性から別に証明する。商AS性を追加仮定にしない。

DD1の最高テンソルはverify_external_opposite_symmetry.pyへparameters=[s]、cyclotomic_order=4、root_symbol=z、opposite_diagonal=[1,-1,-1,1]、nakayama_exponents=[0,0,0,0]、unit_polynomials=[s,4*s-z]として外部入力する。全256係数の両対向対称化、一定非零係数、分母所在、一般階数6/6/8がPASS。全特殊値のAS性は固定DD定理、全境界は正則最高核射から得る。試験点s=2の接上界77だけでは有限点強制命題を使えず、直接対称化が必要だった。

FDC3の点(p,m,z,v)=(2,1,2,3)でFRE4十一因子は順に3/2,1/2,-63/64,-15/64,2,6219/2048,-8289/2048,207/64,16785/64,13333023/128,11866095/128。FSC2は(r,W)=(3,4)。最高480交叉核を各々Q、Q(i)で独立に再構成して核1と外部巡回トップとの一致を確認する。prime97、FSC2ではi=22へ還元した256係数をverify_external_finite_window.pyへ渡す。両点の隣接6/6、対向14、軌道61、Schur180。射影四層の基底次数はFDC3が(14,14,14,15),(1,1),(2),一点、FSC2が(10,10,11),(1,1),(1),一点。後者の共役i=75でも線型階数だけ確認した。有限点と接上界76から各源を含む一意な75次元成分を得るが、その相互同定は後述の正二周期変形によりWalshと確定し、十五成分の数は増やさない。

両固定点について、verify_external_quartic_center.py --graded-exact --input PATHでQ(i)上の正確な四次中心を再構成した。巡回スカラーは-1、四つの224x35系の核次元は(3,0,2,0)、合計5。verify_external_center_open.py --input PATH --prime 97 --i-residue 22は、正確な五切断の整還元と独立性、全四始点の四中心商(次数0–13:1,4,10,20,31,40,44,40,31,20,10,4,1,0)、次数16までの全関係、四つの504x224導分系の階数189、零ファイバー第五中心のT^4、非零ファイバー中心次元4・trace64・平方自由四次式、平面四次切断の全射影層の滑らかさを確認した。有限証明書を既存Euler持上げと中心自由性の証明へ接続し、両通過成分の全AS開・全中心・PI16と全AS境界のs32=0を得る。成分同定はまだ従わない。

共有平方(SRQ1)の(h,ell,m,kappa,z)=(0,1/4,-1/4,i,0)を次の接続点として固定する。固定共有平方証明blob1030aca9f10181aa6090fb9af3998a670393dde6の152–207行も確認した。全域amalgamによるAS性と、MODULI_CY_SMALL_COMMUTATORSのh0全閉包→Zfdを用いる。全480最高交叉核をQ(i)上で再構成し、mod97,i22の巡回構成と一致させた。verify_external_finite_window.py --ranks-onlyで隣接6/6・対向8・接上界77・軌道61、verify_external_quartic_center.pyで中心行列階数135。verify_external_center_tangent.pyは接と軌道の次元を入力から計算する形に一般化し、残る全16方向の次数1–5一次平坦性と中心核→余核写像の階数1を確認した。五中心接次元76が標数零へ上界として持ち上がり、既知Cfdの次元下界と一致するため五中心局所枝は一意となる。Walshがこの点を含むとの証明は未取得である。近接のmod97試験点(kappa,z,ell)=(0,0,1/4),(3,0,1/4),(3,5,1/4)でも線型階数は同じだが、これを全域の主張としない。

一般graded群はスカラーだけで、有限四窓群の非空開では全gradedファイバーが一類となる。従って一般点の別graded表示の探索は繰り返さず、上の五中心局所一意性と実変形を使う。c0の取得と接続は次項。有限群十四源の十三源を既知成分へ含め、残るP源の75次元通過成分と正次元群c0/1を区別して進める。

## CY零交換子六源と有限群十四源の現行還元

固定MODULI_CY_ZERO_FOUR_POINTS.tex（blob1454b8882b1af51d04d53e1b4c96ee76531696eb）とMODULI_CY_COLLIDING_POINTS.tex（blobcaa26b6199c9dca46f0e9f0c2585bbf023c90540）は全文確認。四単純基点のS,H,P,Rと二重被覆A_I,A_IIの六既約源、全基点衝突の包含を採用した。MODULI_CY_FINITE_COMPLETE.tex（blob78c025e997f8cbee8fd1d1d7823918a6147f3c39）は既確認全文に加え1–100行を再照合し、有限射影群CY十四源の被覆を用いる。係数表・証明本文は転載しない。

直接AS入力はCY_ZERO_COMMUTATORS_DOUBLE_COVER_COMPLETE.tex（blob8c2d438e096bfda3182151c38c8234b50c675c56、全文、DCC14全域filtration）、CY_ZERO_COMMUTATORS_FOUR_SIMPLE_SECOND_SHARED_OPEN_COMPLETE.tex（blobde30a0a76cdc8d86dcb36f0aa9dfe54ca734c09c、全文、FO6八イデアル）、同GENERAL_BOUNDARY_COMPLETE.tex（blobeb3e34a44910f238c255e50bab4571b1ec120617、1–230行、FG6twist・FG10正規正則列と双対降下）、同FULL_SHARED_ALL_REGULAR.tex（blobddfba5ae36df406dcdbeaa7b61a5a04f0d11a49d、全文、apolar有限Frobenius代数の全域filtration）である。FIRST_SHARED_COMPLETE.tex（blobfc7e8316ad80de8ecfcc2afb882b7ee1a5aab79d）も全文読んだが、H一般点の直接入力はSECOND_SHAREDの方である。Sklyanin源は固定源の標準関係への同定と、nc-p3既存の均衡純平方表示を直接比較し、三対角指標の全射性により一般点を含める。全AS境界の包含は最高核正則射による。

構成入力はcode/verify_moduli_cy_zero_four_points.py（blobea7d000008f91163172b207691893e7338939147、全文）、verify_cy_zero_commutators_four_simple_diagonal_open_complete.py（blob9ce7c1a18545586bffb57673747667ab99f604ce、1–110行）、同full_shared_invertible_reduction.py（blob060402882a5c5bea0d5e5ae45ec27dfd5100a20f、1–90行）。H(2,5),R(2),P(2,3),A_I(2),A_II(2)の全480最高核をQ(i)で再構成し全て核1、外部の巡回構成と一致。mod97,i22の対向階数は8,8,16,6,8、接上界75,77,76,76,77、全軌道61。H等の所属にはこの点検を代用せず、全母数対称化を用いた。

verify_external_opposite_symmetry.pyへ、Hはparameters=[l,p]とunits=[l,l+1,p-1]、Rは[l]と[l,l+1]、二重被覆は[h]と[h]を渡す。cyclotomic_order=4、root_symbol=z、Nakayama指数は全0。位置2,3の対角行列はH,R,A_IIが(1,-1,-1,1)、A_Iが(1,-1,1,-1)。全256係数恒等式、分母所在、一定非零トップ、両対向対称化がPASS。楕円八次被覆型の全両対称AS閉包定理から四源全AS閉包が入る。Rの負符号は共役、hの零境界はAS点に限って正則最高核写像で含める。

P^+の(lambda,r)=(2,3)では正則域因子a0=13,d0=-2。verify_external_finite_window.pyの全四層の基底次数は(12,12,13),(1,1),(1),一点、Schur180・対向16・軌道61。有限点強制から一意な75次元成分CPを得る。verify_external_quartic_center.py --graded-exactはQ(i)上で(1,1,2,1)、合計5。verify_external_center_open.py --prime 97 --i-residue 22は五切断の整還元、四中心商の同じHilbertベクトル、全四位置次数16、全導分四系189、中心ファイバーと全射影層の平面四次滑らかさがPASS。前項の中心AS開の証明がそのまま適用できる。CPとWalshの同定は未決定で、成分数を増やさない。Cfd,Cfsは次項でWalshと一致する。

量子境界探索で固定CY_ONE_COMMUTATOR_SEGRE_SPLIT_INTERNAL.tex（blob6387a14b33b793ef8826c0c5f0a1a372c37b5d8c）、同ISOTROPIC.tex（bloba9a7cb964bd0aa6457bcb3e5aa3b4be17fd8a500）、同NONISOTROPIC.tex（blob97f4900c65c99a7fc19e78a8d16d2508717a04cb）の各1–90行を取得した。これらの全像包含は今回証明していない。FDC曲線の非AS極限と正二周期枠の階数2障害は現行graded_image_fibersノートを参照し、同じ探索を繰り返さない。

## 正二周期固定点の奇数長と四交差二源のWalsh同定

新しい外部係数・分類入力は加えない。既取得のFDC3(2,1,2,3)、FSC2(3,4)の最高核を用いる。奇位置1,3のD=diag(1,1,-1,-1)でH=-epsilon/4をQ、Q(i)で確認。最高テンソルの単元スカラー正規化は射影的に同じである。固定八点は三二次式の被約完全交叉で、座標四点と全座標非零点を含む。FDは全固定点が単純、FSは座標四点だけが非単純。FSの局所長はQ(i)上でm^3,m^4商の次元がともに3であることから正確に3。奇数長固定点は有限平坦点環の対合の非零トレースにより全形式近傍に残る。

公開verify_external_positive_two_frame.pyへ既存mod97入力と--odd-diagonal 1 1 -1 -1を渡す。FSにはさらに--exact-input PATH（既存Q(i)最高テンソル、tensorの256文字列）--i-residue 22を渡す。入力は恒等比例で正規化し還元との一致を確認する。全点層・Jacobi小行列、正二周期接40・整列接25、全200 Schur式の16次までの係数を検算する。76次単元Jacobi小行列と自由座標の整数持上げが標数零の全形式曲線を定める。FD/FSともSS三次小行列付値1、q行列式2、Y評価行列式は-2/0、固有値判別式は0。誤差追跡後の判別式精度はO(t^12)/O(t^10)。有限無矛盾性そのものを全次数の証明には使わない。五中心AS開と全軌跡の滑らかさは既証を用いる。

結果はCfd=Cfs=Walshで、通常源の全AS境界と共有平方境界の五中心枝も含む。有限群十四CY源の十三源が既知四成分へ接続済み。残るP源のCPとWalshの関係は未決定であり、Pの一つの周期構造での非Klein性を成分分離としない。

## 分解四交差全AS層の次の接点課題

固定commit `57f6b7e615d4b97135d688f11752f98841d9eb6f` の `research/proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_DECOMPOSABLE_COMPLETE.tex`（blob `a31a9eca9b06c0c5edb19631abfd165684b375c2`、全文）を確認した。`prop:cy-double-split-full-decomposable-complete` により、標識対S4,22・四交差・外側両非零・実交換子分解可能という指定層の全AS点は、生成元変換でp!=0、ed!=0のFDC3チャートへ移り、FRE4の十一因子の非消失が必要十分となる。固定OPEN_REGULAR（blob `1dc2beebb7cca85dcd976ca80334cdf952146847`）とREGULAR_EXTENSION（blob `b0b0c4b80d33e74639f24cda519418a6499732ee`）も全文を再確認し、Frobenius入力、四軸・四平面・超平面族のKoszul filtrationを確認した。後二命題単独では十分性だけなので、必要性・主チャートへの全点移動にはCOMPLETEを用いる。七次の一様障害と各既約境界への恒等式の延長が必要性を与える。既存外部コードの全再実行・独立監査はしていない。

同じ固定commitの `code/verify_moduli_cy_full_cross_component.py`（blob `78645e5f7cff04342c9a4cf074c93a66c34a1ac4`、1–110行）の `coefficients(p,m,z,v)` と構成経路を確認した。この関数の十五係数を、次節の固定cross_triple_reductionのR、external_bothのFへ代入する。定義だけを取り、外部コードのトップレベル計算は実行しない。Q(p,m,z,v)上で全256反巡回式、F=RHR^t、det(H)=-1/16を直接検算した。元の座標chartは恒等的に零になるため、六行の定数射影Pを用いる。文字をa,b,c,dとし、最初の五行は順にac+ca,ad+da,bc+cb,bd+db,ab+baの係数を取り、最後はac-caの係数を取る。全域でdet(PR)=-2となる。これは関係空間の階数証明であり、テンソルの文字を変更する操作ではない。R(PR)^-1は係数式を増大させるので、計算には原Rを使う。

公開 `verify_external_fourier_rank_cover.py` へRの六列を転置してrelations、parameters=[p,m,z,v]、unit_polynomialsにFRE4十一因子のQ上の分子、rank_projectionにP、expected_ranks=[61,57,61,57]を渡す。FSCの指標別期待階数を流用しない。定数点(2,1,2,3)ではparameters=[t]のダミー変数・unit_polynomials=[]とし、Q(i)上の定数単元消去で四階数61/57/61/57、余核9/3/5/3を認証した。全母数の反巡回式と階数6の認証を、全母数の巡回商20の証明と混同しない。

`verify_external_cy_tangent.py --input INPUT.json` は同じ定数relationsだけを使い、Rの零化空間Qの二つの積Q⊗Qとその巡回から200本の余法方程式を作る。四文字巡回の各固有基底へ直接制限し、Q(i)上で階数を求める。FDC点では接指標20/18/20/18、TN1のv=0では22/18/18/18を認証し、指標商からの公式と別の線型計算で照合した。必要ならexpected_tangent_charactersへ四値を指定する。新しい一般証明は余法和の核の符号twistと有限群固定点の正則性による。指標束の局所定数性から、異なる通常CY源の閉包の交点は階数6ならindexed特異点となる。通常閉包と四位置基底群による飽和閉包を区別する。

FDC全許容域のindexed滑らかさは未証明。通常CYの全域滑らかさは下記の三角残余認証で確定した。有限体97の許容136標本で余核9/3/5/3だったが証明には使わない。まずunit_elimination_only=trueで許容単元だけの全域消去の実際の下界を取る。未達ならPARTIALと出力し、期待階数で上界を置き換えない。factor_unit_polynomials=trueは十一許容多項式を一度因数分解し全積を検証してから、反復gcdを完全除算へ置き換える。因子の積の恒等式から、許容域を拡張しない。Q有理係数の全域証明書はiと-iの共役で移せるが、任意複素点で二階数が等しいとはこの理由だけでは言えない。現行の大域ペンシルによる縮約は後節を参照する。三交差TD・対角二交差EBや表示外の全源境界へ無条件に延ばさない。入力JSON・外部係数表・大量の生成物は公開repoへ保存しない。

## FDC特異性の全域判定と有理係数の計算経路

新しい外部分類入力はない。`lem:four-cycle-rational-blocks` はQ上の三直和1,{i,-i},-1を用い、任意の幾何点で120行ブロックの階数を二複素指標の階数の和と同定する。`prop:fdc-full-domain-rank-drop-gate` は全FDC域の既約性、全W所属、既知点の四余核、固定通常源の射影次元19を使う。一般点で四余核の和20が下界と一致するため、全域の成分別下界9/3/5/3が得られる。三行列の61/114/61小行列式イデアルの零点の和がindexed特異集合、第一イデアルの零点が通常CY特異集合となる。特異集合と特異スキーム、特異点と追加AS成分を区別する。第一イデアルは下記で全域単位と証明した。中央・第三も下記の全域証明で認証済みである。

公開検証器に `rational_character_blocks=true` と `expected_ranks=[61,114,61]` を指定する。指標番号0,1,2は1,{i,-i},-1で、行列は70×96、120×192、66×96。全点のQ(i)係数演算をQ演算に移せる。入力は前節と同じR/Fを使い、必要なら零始まり列5から列4の倍数を引いて、bd-db成分を零にする。倍率はその二列のbd-db成分の比であり、分母はFRE4の許容単元。これは行列式1の関係基底変更で、固定Pによるdet(PR)=-2を保つ。列5の分子・分母の単項式数合計は2896から1040へ減る。全六列を規格化する操作や分解交換子のDarboux生成元変更は、今回の係数表示では式を増大させるため既定経路にしない。

`factor_unit_polynomials=true` は許容多項式の因数積を検算する。追加の `localized_unit_arithmetic=true` は有理三ブロックでのみ使い、全分母を許容既約因子の指数で追跡する。加減乗算と単元による除算では共通分母を指数の最大値で作り、許容因子だけを約分する。各結果は分母係数を払った原始整数係数対と正の分母先頭係数に戻すため、通常のQ有理関数の正規形・等値判定と一致する。全行操作は局所化環で有効で、一般の多変数gcdをこの演算内で必要としない。160個の厳密な積交差恒等式と通常有理関数との等値を照合した。

`--flint` は `computations/exact_mpoly_backend.py` の任意の高速経路で、requirements-symbolic.txtのpython-flint==0.9.0を使う。Q/ZZの二変数以上・辞書式順序の係数辞書をそのまま移し、多項式積・冪・除算・gcdと余因子を厳密計算する。整数係数の非完全除算では余りの規約が異なるため元の経路を保ち、他の係数域・順序・多除数除算も元の演算を使う。終了時に全演算を復元する。非モニック例を含む328個のQ/ZZ演算比較と復元を検査した。FLINTの指数型fmpzはSymPyの後続の冪演算でTypeErrorを起こすため、全復号でPython intへ戻す。公開 `python computations/verify_exact_mpoly_backend.py` は328比較に加え、指数型・有理式再構成・メソッド復元を再現検査する。この型修正は未完の代入計算の実行障害を直すもので、既存の完了証明書の数学的誤りを示すものではない。浮動小数近似や有限体からの外挿は行わない。

再現照合には同じ固定FDC点を三ブロックで計算し61/114/61を得る。公開の量子例では、関係をx_a x_b-q_ab x_b x_aとし、qの順を01,02,03,12,13,23とする。全q=1では35/120/66、q=(2,3,1/6,5,2/5,15)では65/120/66で、既存面値公式の巡回商35と5に一致する。後者へG=[[1,t/(t-1),0,0],[0,u,0,0],[0,0,1,1/t],[0,0,0,1]]を全文字位置で作用させる。parameters=[t,u]、units=[t,t-1,u]、Rを(G⊗G)R、rank_projectionをP(G^-1⊗G^-1)へ移し、Pは元の六関係座標01,02,03,12,13,23の選択行とする。detG=uであり、許容域全点で同じ三階数を、通常経路と--flintの両方で認証した。FDCの全域計算はこの照合とは別で、途中pivotや有限標本を最終証明書にしない。

## FDC全AS域の大域ペンシルと全直線の認証

`thm:fdc-global-as-pencil` は上記固定FDC係数を使い、eta=J/d、xi=sz-kへ移す。s=(p+m)/2、t=(p-m)/2、h=(1-16p^2)/64、k=(1-16m^2)/64、g=p-m*eta、ell=m*h-k*p*etaとする。全基礎単元はs,t,h,k,p,eta,g,ellであり、z=(xi+k)/s、v=(xi*ell/g-k^2)/sが逆写像。全AS域を保ち、m=0や元のf=0などを追加除外しない。削除一次式P_plus,P_minusと恒等式は定理を正本とする。各ファイバーは直線から高々三点を除いた非空開集合である。

公開 `python computations/verify_external_fdc_pencil.py --input INPUT.json --pencil-output PENCIL.json` を使う。前節の固定R、rank_projectionに加え、auxiliariesを文字列辞書とし、s,t,h,k,e,d,J,A,C,G_plus,G_minusを固定FD2/FRE1–FRE3からQ(p,m,z,v)の式で与える。新しい非公開係数表の転記は不要である。検証器は逆写像、全AS削除因子の恒等式、bd-dbを消す行列式1の関係基底変更、全96係数のxi次数、分母が基礎単元だけからなること、固定射影行列式-2を厳密検算する。六列のxi次数は1,1,1,1,0,1、全分母のxi次数は0。生成したPENCIL.jsonも外部一時入力として扱い、公開repoに保存しない。

基礎(p,m,eta)=(2,1,1)へ生成したペンシルを特殊化し、parameters=[xi]、unit_polynomials=[xi,128*xi+2250,1152*xi+1242]、expected_ranks=[61,114,61]、rational_character_blocks=true、factor_unit_polynomials=true、localized_unit_arithmetic=true、unit_elimination_only=false、univariate_module_certificate=true、prime=97、sqrt_minus_one=22を指定する。samplesのvaluesは1,2,3,-1,4,-2,5,-3,6,-4,7,-5、shuffle_seedは順に0,...,11。その後values=86をseed0,1,2、values=10をseed0,1,2で加える。公開 `python computations/verify_external_fourier_rank_cover.py --input LINE.json` により、単元pivot43/79/35、残余階数18/35/26、必要な行射影8/2/16で全三階数61/114/61を認証する。各射影ではN*C=Bを再検算し、det(B)のgcdから許容因子だけを除くと定数になることをQ(i)[xi]上で確認する。有限体標本は行の選択にのみ用い、全直線の証明は標数零の多項式恒等式による。

この全直線の削除点は0,-1125/64,-69/64。少ない射影に残る二次因子(64xi+25)(832xi-75)は特異反例ではない。二根xi=-25/64,75/832を代入すると、元の(p,m,z,v)は(2,1,-5/12,25/256)、(2,1,-5/52,-225/3328)。全四指標の厳密階数61/57/61/57と、別経路の200余法方程式による接指標20/18/20/18を確認した。未認証の選択小行列の零点と真の階数低下を混同しない。

全FDC基礎の三イデアルは下記の全域証明で単位と認証済みである。`cor:fdc-entire-singular-pencil-base` は、全AS点が特異となる基礎の閉条件と、その外の各直線の特異点数上界236を与える。旧四母数の巨大分数Gaussianを再実行せず、低次数ペンシルのSmith/Kronecker形や一変数Bezout条件へ進む。一般基礎で認証できても、追加分母の零点を落とさず別途扱う。

## FDC縮約ペンシルと全基礎の有限判定

`prop:fdc-global-reduced-pencils` の基本段階は、上記PENCIL.jsonに `pencil_preserving_variable=xi` を追加し、`unit_elimination_only=true` として `python computations/verify_external_fourier_rank_cover.py --flint --input PENCIL.json --save-pencil REDUCED.json` で再現する。pivot自体がxiに依存せず、その行または列の全係数もxiに依存しない場合だけ許容単元消去を行う。全分母と各操作後の一次性を検証し、31/30/16本のpivotを分離する。零行・零列を除いた行列は35x62、90x160、50x80で、元行列の階数はpivot数と残余階数の和となる。全点で必要な残余階数は30/84/45。出力PARTIALはこの残余階数が未認証であることを正しく表すが、全域の縮約と階数恒等式は認証済みである。追加の基礎因子を反転しない。REDUCED.jsonは非公開係数から生成される外部一時資産とし、公開repoへ保存しない。

各ブロックへ `pencil_staircase=true` を追加し、`--sector 0/1/2` を別々に実行すると、一次係数の許容単元行・列操作から定数行・定数列を作れる。第一の一次係数pivotは各段階13/2/2、全行列から除くpivotは51/1/0で、残余は14x41・必要階数9。第三の一次係数pivotは16/2、全行列のpivotは44/0で、残余は22x51・必要階数17。一次係数pivotを全行列の階数へ加算しない。中央はさらに `fractional_residue=true` を指定すると、一次係数pivotは30/0、全行列のpivotは98/0、残余22x87・必要階数16を得る。全要素で分子のxi次数<=1、分母のxi次数0、許容基礎単元性を厳密検証する。全行を一括して通分せず、基礎環上の一次行列として出力する。全特異ファイバー以外の各直線の特異AS点数は42以下、通常CYでは9以下となる。`lem:univariate-localized-bounded-bezout` は次数D以下の全判定多項式f_jと非零の削除多項式F（次数c以下）に対し、局所化イデアルが単位であることを、F^D=sum(a_j*f_j)、deg(a_j)<=cDの存在と同値にする。gcdの重複度がD以下であることと、非零生成元での剰余計算から係数次数を証明する。全零生成元、次数低下、定数F、重複した削除根も含む。

`cor:fdc-full-pencil-finite-base-test` ではD=9,16,17、F=xi*P_plus*P_minus、c=3とする。全D次小行列式にxi^q（0<=q<=3D）を掛け、次数0,...,4Dの係数列を並べたLと、F^Dの係数列vを作る。全ASファイバーの滑らかさはrank(L)=rank([L|v])と同値で、行数は37/65/69。全基礎では各qについてI_q([L|v])がradical(I_q(L))に入ることと同値となり、xiの存在量化を三母数の基礎上の有限代数判定へ除去する。全小行列式を用いるので必要十分であり、一部の選択だけの不成立は特異性を意味しない。行数の上界は列数や実計算量の小ささを意味しない。

この根基包含の具体的な全基礎判定は未完。段階消去は全域で許容単元だけを用い、定数pivotを少なくとも一つ除けた場合に限って反復する。一次係数の操作後の零行は除き、全零行の共通因子除算を行わない。一般基礎だけで新しい分母を使う場合には、その零点を別に扱う。一本の全AS直線の滑らかさから、基礎の開近傍で全ファイバーが滑らかとは結論しない。一般の反例f=a*x-1、F=xでは、a=0だけに許容零点がない。旧全域証明のないGaussian途中値を完成した証明書にしない。

新しい段階消去の独立な既知例として、q=(2,3,1/6,5,2/5,15)の量子関係へG=I+t E_01を全文字位置で作用させる。Rを(G⊗G)R、rank_projectionをP(G^-1⊗G^-1)へ移し、parameters=[t]、unit_polynomials=[]、expected_ranks=[65,120,66]、rational_character_blocks=true、factor_unit_polynomials=true、localized_unit_arithmetic=true、pencil_preserving_variable=t、pencil_staircase=true、unit_elimination_only=trueとする。det(G)=1で全tが同じ代数に同型であり、全三階数と巡回商5を新経路で厳密認証した。

### 残余因子層の全域認証と補集合

Delta=16p^2-16m^2*eta^2+eta^2-1の零点層は、g=p-m*etaを用いて全域でp=(16g^2+1-eta^2)/(32g)、m=(1-eta^2-16g^2)/(32g*eta)と表す。基礎単元はg,eta,eta±1,16g^2-eta^2+1,4g±eta±1の9因子で尽くされる。公開 `verify_external_fdc_divisor.py` は引数なしで逆写像（元座標への差はDeltaの倍数）、基礎単元の同値、二削除根の差の単元性、0/1/lambdaへの全域正規化を確認する。lambda0/1の許容例(g,eta)=(-15/4,4),(15/4,4)も確認し、削除点の衝突を落とさない。

同検証器へ `--input PENCIL.json --pencil-output DELTA.json` を渡すと、上記で認証済みの全FDCペンシルをこの座標へ移す。全96係数の分母は基礎単元だけ、xi次数<=1、固定関係小行列式-2、分子総項数690を厳密確認する。DELTA.jsonは外部一時ファイルであり、非公開係数をrepoへ転記しない。公開Fourier検証器を `--flint --sector j --input DELTA.json --save-pencil REDUCEDj.json`（j=0,1,2）で実行する。元のprivate作成入力と新公開検証器の出力はJSON全内容が一致することを確認し、三階数計算で同じ入力を使った。

第一の全行列pivotは47/13で合計60、残余6x1。中央は110/4で114、第三は56/4/1で61、いずれも残余零となる。第一は `--residual-first REDUCED0.json` を新検証器へ渡し、行3と行1がそれぞれA=eta^2+16g^2-1、B=(4g+1)(eta^2-1)+16eta*g^2の基礎単元倍であることと、B-(4g+1)A=-16g^2(4g-eta+1)が基礎単元であることを正確に確認する。これで全AS域の第一階数61を得る。別経路としてDELTA.jsonでfractional_residue=false、unit_elimination_only=false、all_residual_minors=trueとし、--sector0で六個すべての1次小行列式の局所化イデアルを計算しても単位イデアルとなる。有限標本は全域認証の代用にしない。

`thm:fdc-delta-divisor-smooth` はこの三階数61/114/61、既存の全FDC像Walsh所属、接次元定理を合わせ、Delta=0全AS域と四位置基底変更の全像について唯一通過成分Walsh・アフィン76次元の滑らかさを結論する。通常CY表示点はアフィン20・射影19次元で滑らか。m=0、lambda=0,1も含む。これは全FDCの認証ではなく、残るDelta非零の補集合を次に扱う。

補集合の再現では元のPENCIL.jsonのunit_polynomialsへDeltaを追加し、pencil_staircase=true、fractional_residue=true、pencil_preserving_variable=xi、unit_elimination_only=trueとする。第一は55 pivot・11x26・必要階数6、第三は49 pivot・17x47・必要階数12となり、分母のxi次数0・分子次数<=1を全要素で確認した。中央は既存の全域98 pivot・22x87・必要階数16をそのまま使える。補集合中央の追加消去が進行中なら完了出力を先に確認する。`cor:fdc-delta-open-closed-test` はこの開集合と認証済み閉層を合わせ、全特異ファイバー以外の点数上界34、通常CYではその全特異ファイバー以外6を与える。全AS直線の滑らかさはDelta0で自動合格、Delta非零でD=(6,16,12)の25/65/49行の係数階数条件に同値。後者の全基礎根基包含は未判定である。追加局所化の零点を黙って落とした証明ではない。

### 全通常CY滑らかさの三角残余認証と二ブロックへの還元

第一ブロックの全域認証は `thm:fdc-all-ordinary-cy-smooth`。上のDelta非零の55 pivot後の11x26一次残余を外部保存して使う。公開Fourier検証器の `input_reduced_blocks=[{sector:0,matrix:...}]` はrelationsの代わりに供給行列を受け取り、その行列だけの階数を返す。relations/rank_projection/rank_columnsを外し、parametersとunit_polynomialsは保存出力から保持、expected_ranks=[6,0,0]、pencil_preserving_variable=xi、pencil_staircase=false、pencil_general_finish=true、fractional_residue=true、native_rational_input=true、unit_elimination_only=true、rational_character_blocks=true、factor_unit_polynomials=true、localized_unit_arithmetic=true、prime97、sqrt_minus_one22、samples=[]とする。`--sector 0 --flint --save-pencil RANK2.json` でさらに4 pivotを厳密分離し、7x22・必要階数2・分子xi次数3・分母次数0を得る。供給前の55 pivotを新出力へ再加算して記録しない。証明では二つの認証済み恒等式を合成して59+rank残余とする。

次に同じ公開検証器へ `--flint --sector 0 --input RANK2.json --triangular-rows 0 1 4 --triangular-columns 1 2 4 14 15 18 --triangular-values 2 1 1 1` を渡す。全域の右上零配置を検査し、対角3x6と4x16の全18/64要素の許容単元因子だけを除く。Q[p,m,eta,xi]の逆変数順lex標準基底から許容単元多項式を各々見つけ、次数14/8の二式について元の全生成元からのlift線型結合を多項式恒等式として確認した。零生成元も含むlift行列の全行を検査する。標本は許容域の検算にしか使わず、明示行列式を厳密計算する。二つの対角部分が各点で非零なら、それらの要素を対角に持つ二次三角小行列式が非零であり、必要階数2が全点で成り立つ。Delta0の既認証第一階数61と合わせ、全FDC域でc1=9、通常CY表示アフィン20・射影19次元の滑らかさと唯一通常CY成分を得る。

`cor:fdc-indexed-two-block-test` の現行判定は、下記の第三全点認証を合成してindexed残余をJ2だけへ限定する。Delta0は全indexed滑らか、全ファイバー判定は65行一条件、全indexed特異ファイバー外の非滑らかAS点数は高々16。通常CY特異AS点は全ファイバーで不在。indexed全域滑らかさとは区別する。第三は49 pivot後の17x47を同様の供給行列モードへsector2・expected_ranks=[0,0,12]で渡すと、さらに6 pivot、残余11x38・必要階数6・分子xi次数2・分母次数0となる。元行列の合計pivotは55で、ここからの全点階数61は下記の単元行差と例外グラフ被覆で証明する。中央の元行列からの補集合追加段階消去は未認証のまま停止した。以後は既認証の全域98 pivot後の22x87残余を再利用し、unit_polynomialsにDeltaを追加、sector1・expected_ranks=[0,16,0]・general_elimination_from_start=true・native_rational_input=true・fractional_residue=true・pencil_preserving_variable=xi・pair_unit_terms=80で一般消去する。元の巨大な段階消去を重複再開しない。

供給行列モードは元のFourier行列との関係を仮定として明示し、四点巡回商次元を返さない。native_rational_inputは整数/有理多項式比をFLINTで正確に読み、小数と非許容分母を拒否する。`verify_external_rank_matrix_mode.py` は両parser、x=1で実際に階数が落ちる行列、元の可換多項式環の独立既知階数35/120/66、三角零配置と正しいlift恒等式、誤った零配置の拒否を検査する。

### 第三ブロックの全点認証と四グラフ被覆

`thm:fdc-all-third-block-maximal` が全FDCで第三階数61・c_-1=5を認証する。第一の全域認証と合わせ、indexed非滑らか軌跡は中央J2だけである。全ASファイバーの判定は65行一条件、全特異ファイバー外の非滑らか点数は高々16となる。中央の全点階数114はcor:fdc-all-indexed-smoothで認証済みである。全target被覆は別に未証明。

第三の55 pivot後の11x38行列Bでは、B[4,37]-B[8,37]=1が全域恒等式である。この出力をinput_reduced_blocksのsector2へ渡し、expected_ranks=[0,0,6]、general_elimination_from_start=true、pencil_preserving_variable=xi、fractional_residue=true、native_rational_input=true、unit_elimination_only=true、bezout_certificate={"2":[[37,0,[[4,"1"],[8,"-1"]]]]}とする。他の許容単元・体・局所化算術設定は保持する。`--sector 2 --flint --save-pencil THIRD5.json --save-bezout ROW.json` で全行結合を恒等検査し、さらに一pivot、11x37・必要階数5・分子次数2・分母次数0を得る。元の合計56 pivotと供給行列だけの追加pivotを区別する。

THIRD5.jsonの行I=[0,1,2,9,10]、列S=[0,4,16,23,26,33]（0始まり）では右上部分が恒等零である。対角部分Uは5x6、Vは6x31。上側全C(5,3)C(6,3)=200組を辞書順にexplicit samplesのrows,columnsへ与え、values=[2,1,1,1]とする。native_determinants=true、fractional_residue=true、normalize_selected_minors=true、compute_selected_minors_only=true、unit_elimination_only=falseで、158個の恒等零と42個の非零3次小行列式を厳密確認する。明示した零小行列式は階数認証に使わない。

下側はprime97、values=[2,1,1,1]で非零となる二次小行列式を選び、四要素の文字列長の合計をコストとして、(コスト,行組,列組)の昇順最初24組を厳密計算する。この24式のgcdはH_plus=4p-4m*eta-eta-1である。H_plus=0でも全残余の階数5、上側3、下側2である許容有理点(2,1,7/5,1)を持つ。良97のvalues=[2,1,79,1]で選んだ次の8組を追加する（下側部分行列の添字）：([0,2];[11,12]),([2,3];[11,12]),([2,4];[11,12]),([0,2];[12,18]),([0,2];[10,12]),([2,3];[10,12]),([2,4];[10,12]),([2,3];[12,18])。

保存した32式を `verify_external_factor_exclusions.py` へ parameters、unit_polynomials、product_generators=[全32多項式]、max_power=1で渡す。Q上の因数分解の積を全検査し、単項因子をmonicに揃えて全極小因子集合を逐次列挙する。10因子、4集合([0,1],[0,8,9],[1,4,5,6,7],[2,4,5,6,7,8,9])の全てについて、許容単元積Uの一次所属を逆変数順dp標準基底と明示liftで検証した。従って下側階数2は全域で成立する。因子の絶対既約性は不要で、乗法恒等式と全因子集合の被覆だけを使う。UNKNOWNを非空性へ昇格しない。

上側42式の全域単位性は偽である。許容点(2,0,1,1/1984)ではU,Vの階数は2,2、全Cの階数は5であり、三角十分条件の失敗は第三階数低下ではない。この不可能な全域単位イデアル計算を再開しない。`verify_external_fdc_third_graphs.py --input UPPER_MINORS.json` は8因子と7極小集合([0,1],[0,2],[0,5],[2,4],[2,5],[1,2,7],[2,6,7])を再構成し、[0,2],[1,2,7],[2,6,7]を単元積一次所属で排除する。残る集合の3本のxi終結式と4本の有理代入恒等式を検証し、rankU<3を次の四グラフへ含める。因子0,1,2,5をprimitive整数係数でA,B,C,Dとすると、終結式はそれぞれ基礎単元倍の16mp-1,m,16mp+1となる。m=0のA,C、m=1/(16p)のB、m=-1/(16p)のCを代入して表示したグラフ方程式を得る。因子順序・正規化も検証器が照合する。

|mの代入|xiの代入|C全体の認証|
|---|---|---|
|0|-1/(32*(eta+1))|3 pivot後6x34、必要階数2|
|0|1/(32*(16*p^2-eta-1))|5 pivot、残余零|
|1/(16*p)|1/(512*p^2)|5 pivot、残余零|
|-1/(16*p)|-(16*p^2-1)*(eta+16*p^2)/(512*eta*p^2*(16*p^2+1))|5 pivot、残余零|

各行について `verify_external_matrix_pullback.py --input THIRD5.json --output M.json --variable m --numerator NUM --denominator DEN` を用い、次いでM.jsonからxiを同様に代入する。この公開汎用検証器は多項式斉次化、約分前後の交差積、全407係数と元の全許容単元の逆像を検証する。入力するNUM,DENは表の整数係数多項式である。代入分母は可逆化されるが、最初二グラフでは元の一次方程式が分母零の解を許さず、後二つでは元の基礎単元から分母が可逆になる。従って解を失わない。

引戻し出力のblocksをinput_reduced_blocksへ移し、parameters=[p,eta]、expected_ranks=[0,0,5]、general_elimination_from_start=true、pencil_preserving_variable=eta、pair_unit_terms=80、native_rational_input=true、fractional_residue=true、unit_elimination_only=trueとする。他の有理指標・許容単元分解・局所化算術設定は保持し、prime97,sqrt_minus_one22,samples=[]でFourier検証器のsector2を実行する。供給行列の結果を元の56 pivotへ合成する。

第一グラフの3 pivot後の6x34を再利用し、必要階数2の二次小行列式を32個選ぶ。prime97、values=[2,1]で非零の候補を上記と同じ文字列長コストで並べる。選択(行組;列組)は ([2,3];[9,20]),([2,4];[9,20]),([0,2];[9,20]),([2,3];[9,12]),([2,4];[9,12]),([0,2];[9,12]),([2,3];[9,23]),([2,4];[9,23]),([0,2];[9,23]),([2,3];[4,9]),([2,3];[9,30]),([2,4];[9,30]),([2,4];[4,9]),([1,2];[9,20]),([2,5];[9,20]),([0,2];[4,9]),([0,2];[9,30]),([1,2];[9,12]),([2,5];[9,12]),([0,2];[12,20]),([2,3];[12,20]),([2,4];[12,20]),([0,2];[9,18]),([0,2];[20,23]),([2,3];[9,11]),([0,2];[9,11]),([2,4];[20,23]),([2,4];[9,11]),([0,2];[3,9]),([2,3];[20,23]),([1,2];[9,23]),([2,5];[9,23])。全式をQ上で厳密に計算する。因子被覆検証器で10因子・3極小集合([0,7],[1,2,3,5,6,7,8,9],[1,3,4,5,6,7,8,9])の全てをUの一次所属とlift恒等式で排除した。これが残余階数2の全点証明である。

汎用因子検証器の旧pairs入力とideals=[[全生成元]]も保持する。全零生成元や探索上限超過から被覆を主張しない。`verify_external_rank_matrix_mode.py` は、旧pair/新ideal、両parser、零生成元を含むlift、全域被覆と真の共通零点を持つ因子集合、定数生成元、有理引戻しと空の逆像の拒否、高次残余からの行結合再生を検証する。

### 中央指標対のノルム単元消去

`lem:four-cycle-rational-blocks` の二次エタール代数版を用いる。A[iota]=A[t]/(t^2+1)でH=E+iota*Oと書くと、中央の有理行列Nは実行列化[[E,-O],[O,E]]に等しい（定数の並べ替えを除く）。ノルムa^2+b^2がAの単元となるpivotの分離は、A上の可逆な二次ブロック操作であり、r個の複素pivot後は全幾何点でrankN=2r+rank(realification(H_residual))となる。Aがiを含む場合にも二次エタール代数を使い、各点のi/-i階数の等しさを仮定しない。

公開 `verify_external_complex_rank.py` はFLINTのQ多項式対でQ(i)を実装し、各有理要素を[実分子,虚分子,共通実分母]として扱う。分母とのgcdを先に取り、全分母が許容単元から成ることを保つ。各逆元の積恒等式、元の全許容単元の因数分解、各pivotノルムの許容性を検算する。pencil_variableを指定した場合は、定数の全行列pivotと先頭係数の基底変更を分離する。先頭係数だけのpivotは元行列の階数寄与へ数えない。

FDCでは既存の大域xiペンシルの96係数をrelationsとして与え、Deltaも可逆とする。parameters=[p,m,eta,xi]、unit_polynomialsは元の全AS開のものとDeltaを保持し、expected_rank=57、pencil_variable=xiとする。`--input PAIR.json --output PAIR_REDUCED.json` の完了出力は、複素全行列pivot46個、有理の階数寄与92、残余14x48、必要複素階数11である。全残余はxi一次、分母はxiに依存しない。これは既存の有理98 pivot・22x87・必要階数16より強い下界ではなく、指標対を保って小行列式を扱う別表示である。既存の65行判定と特異点数上界16を弱めない。共役側も同じ全域ノルム単元証明書で扱えるが、中央階数114は未証明。

次の一般消去には、完了出力からparameters、unit_polynomials、matrixだけをコピーし、expected_rank=11とする。pencil_variableを付けずに同じ検証器を実行する。供給行列モードは元の46 pivotを出力へ加算しない。元のNとの関係は二つの認証済み恒等式を合成して記す。出力の完了を先に確認し、途中のpivot数は採用しない。全元行列からの無制限消去や、巨大な有理22x87の一般消去は未認証のまま停止し、これらを重複再開しない。定数行・列だけで進まない場合には指標対の先頭係数を先に整理する。

14x48への単独一般消去は追加0で完了した。一方、0始まりの要素には -i*g/(eta*ell)*H0[2,19]+i*g^2/(eta*ell^2)*H0[8,19]=1 が成立する。公開検証器のrow_combinations=[{column:19,replace_row:2,expected_entry:["1","0","1"],terms:[{row:2,coefficient:["0","-64*(p-m*eta)","eta*(m*(1-16*p^2)-p*eta*(1-16*m^2))"]},{row:8,coefficient:["0","4096*(p-m*eta)^2","eta*(m*(1-16*p^2)-p*eta*(1-16*m^2))^2"]}]}を用いる。expected_rank=11、pencil_variable=xi。全48列の複素分子・分母の交差積恒等式と、行置換係数のノルム単元性を検証する。第19列はxiに依存せず、さらに3個の全行列pivotを分離する。合計49複素pivot、有理寄与98、11x45・必要階数8を得た。全495要素の分子xi次数1・分母次数0を確認した。元の有理98 pivotへ新たに98を加算しない。

11x45の第二恒等式は、Delta/(2*(4p+1)*(4m+1))*H[0,8]-i*Delta/(2*(4p-1)*(4m-1))*H[1,8]=2gである。row_combinationsで行0を置換し、column=8,expected_entry=["2*p-2*m*eta","0","1"]。termsの係数は順に["16*p^2-16*m^2*eta^2+eta^2-1","0","2*(4*p+1)*(4*m+1)"]と["0","-(16*p^2-16*m^2*eta^2+eta^2-1)","2*(4*p-1)*(4*m-1)"]とする。expected_rank=8、pencil_variableを指定しない。全45列の恒等式検査と追加1 pivot（0始まり[0,8]）が完了し、合計50複素pivot・10x44・必要階数7を得た。全440要素のxi分子次数2以下・分母次数0を確認。先頭係数操作を先に行う経路も同じ最終行列になることを全要素で確認したが、再現には直接一般消去を使う。

10x44の第三恒等式は、-(4m+1)*ell/(2*(p-m))*H1[2,33]+i*(16m^2-1)*g/(2*(p-m)*(4p-1))*H1[7,33]=2gである。row_combinationsでreplace_row=2,column=33,expected_entry=["2*p-2*m*eta","0","1"]、係数三つ組を["-(4*m+1)*(m*(1-16*p^2)-p*eta*(1-16*m^2))","0","128*(p-m)"]と["0","(16*m^2-1)*(p-m*eta)","2*(p-m)*(4*p-1)"]とする。expected_rank=7、pencil_variableを指定しない。全44列の恒等式、置換係数のノルム単元性、追加2 pivot（変更前の番号[2,33],[7,9]）を完了認証した。pivot値は順に2g、i*(4p-1)*ell/(8*g^2)であり、基礎単元である。

合計52複素pivot・有理寄与104、残余Kは8x42、必要階数5となる。全336要素のxi分子次数3以下・分母次数0を確認。11x45の一次Hに戻すと、後二行変換は基礎係数だけで、三pivotの積も基礎単元である。各5次Schur小行列式は変換したHの8次小行列式をこの積で割ったものなので、xi次数8以下（ノルム16以下）である。本文cor:fdc-indexed-two-block-testで全選択について証明した。別に認証した有理98 pivotは別表示として保持する。

Kの第1行・第32,41列には、e=m^2-1/16、u=e*K[1,32]=(1+i)*(4*m*g+(eta+1)/4+i*(p+m))、v=(p^2-m^2)*K[1,41]/e=2*m*g+(eta-1)/8-i*(p-m)/2が成り立つ。恒等式(m-p)*(1-i)*u-4*(p+m)*v=64ellはQ(i)[p,m,eta]で直接展開して確認した。二列の係数はいずれも基礎ノルム単元である。公開行操作検証器へKの転置を渡し、expected_rank=5、pencil_variable無し、row_combinations=[{column:1,replace_row:32,expected_entry:["m*(1-16*p^2)-p*eta*(1-16*m^2)","0","1"],terms:[{row:32,coefficient:["(m-p)*(m^2-1/16)","-(m-p)*(m^2-1/16)","1"]},{row:41,coefficient:["-4*(p+m)*(p^2-m^2)","0","m^2-1/16"]}]}とする。全8要素の交差積恒等式・置換係数のノルム単元性から追加1 pivot（[32,1]）を完了認証。出力41x7を転置して7x41のLを得る。合計53複素pivot、有理106、必要複素階数4。全287要素はxi分子次数3以下・分母次数0である。後三行列変換と四pivotは基礎だけなので、各4次小行列式は一次Hの8次小行列式を基礎単元で割ったものである。

小行列式のノルムだけを全点での必要条件としない。lem:four-cycle-rational-blocksは、全d次小行列式s_aのノルムとs_a+s_bのノルムを合わせると、両分裂指標が階数d以上であることの必要十分条件になると証明する。これは全幾何点での判定であり非被約イデアルの等式ではない。H=[x+iota,y+iota]のx=i,y=-iでは個別ノルムがともに0だが、二項和のノルムは4である。両指標の異なる非零小行列を同じ選択へ誤って限定しない。

公開verify_external_complex_minors.py --input MATRIX.json --output MINORS.jsonは、parameters、unit_polynomials、複素三つ組matrix、selections=[{rows:[...],columns:[...]}]を使う。許容単元だけの共通分母を行ごとに掛け、Q多項式対のBareiss法で各除算の余り0を検算する。途中pivotを可逆化せず、取り出した行・列内容因子はscaleとして全て保持する。scale^2と実部^2+虚部^2の因数分解を積で検算し、許容単元因子だけを除いたノルム因子を返す。selected_minorsのzeroフラグと非単元因子の空リストを区別する。検証器は選択式だけを認証し、被覆・AS性を宣言しない。verify_external_complex_minors_checks.pyは独立Sympy行列式32例、非単元内容xの復元、ノルム、禁止分母、共役指標で異なるチャートを使う例を検算する。Kから計算した四つの5次行列式について、内容を全展開した旧計算と新検証器の結果の一致も厳密確認した。

Lの第2行には、T=4p+(1-4m)*eta、alpha=eta*(16*m^2-1)*g/(16*p^2-1)、beta=eta^2*(p-m)*(4*m-1)*g/4として、F=alpha*L[2,28]=(T^2-1)/16、G=beta*L[2,20]が成り立つ。GのT=+1,-1での値R_plus=(1-i)*(p-m)^2*(4*m+1)*(4*p-1)^2/(512*(4*m-1))、R_minus=-(1-i)*(p-m)*(p+m)*(4*p+1)^2/512は全基礎ノルム単元である。W=(T+1)/(2*R_plus)+(1-T)/(2*R_minus)、V=(1-W*G)/Fとすれば、Vの除算は基礎単元分母を払って正確であり、VF+WG=1を得る。Fの零点を捨てていない。

再現にはLをparameters=[p,m,eta,xi]、matrix=7x41、元のunit_polynomialsとともにprepare_external_fdc_two_branch_pivot.py --input L.json --output BEZOUT.jsonへ渡す。生成器は二つの正規化要素、二枝値、正確な除算と両複素係数の恒等式を検算する。出力をverify_external_complex_rank.py --input BEZOUT.json --output REDUCED.jsonへ渡す。転置Lに第28,20行の結合を従属行として加え、対応する第2列の値1を全7要素の交差積で検証する。max_whole_pivots=1で1 pivot（追加行[41,2]）を分離して41x6を出力する。転置してM=6x41、必要複素階数3、合計54/有理108を得る。全246要素のxi分子次数3以下・分母次数0を確認した。公開生成器の両係数と全元行列が、完了した全行列検証の入力と厳密に一致することも確認した。入力生成だけを階数認証と扱わない。

max_whole_pivotsは任意の非負整数で、指定数の厳密pivot後に残余を書き出す。stopped_at_pivot_limit=trueは追加pivotがないという判定ではない。一般モード・一次モード・上限0/1の既知行列で境界を検査した。この機能で、既知の一つの恒等式の認証後に巨大な全要素ノルム探索を完了させる必要をなくす。無制限の同じ単独探索は、完了証明書なしで停止した。停止前の途中計数は採用せず、上限付き再生の完了結果だけを採用した。

追加列はxiに依存しない基礎係数による結合なので、一次11x45表示Hに対する同じ列追加へ持ち上がる。五pivotの積は基礎単元であり、Mの任意の3次小行列式は拡大した一次Hの8次小行列式をこの積で割ったものになる。従ってxi次数上界8、ノルム上界16を保持する。二項和のノルムを用いた正確な幾何点判定と、既存の65行全ファイバー判定も保持する。

次の低コスト表示は、53-pivotのLからf=T^2-1可逆開と二閉グラフeta=(4*p-1)/(4*m-1),eta=(4*p+1)/(4*m-1)へ分けるものである。4*m-1は元の基礎単元なので全f=0を覆う。閉グラフは、実部・虚部を二つのblocksとしてverify_external_matrix_pullback.pyへ渡す。各有理要素は係数の整数分母を先に払って一つの分数にし、元のunit_polynomialsも非零有理定数倍で整数化する。同じeta代入を全574要素に行い、元の全AS開の逆像と代入分母を保つ。返された実虚分数を共通分母へ合わせ、交差積を検算して複素三つ組へ戻す。各領域の必要階数は4であり、そこでの追加pivotは53へ加える。Mから得た54へ重複加算しない。開の追加1 pivot（[2,28]）は完了し、6x40・必要階数3となる。二閉はそれぞれ追加2 pivotが完了し、plusでは[2,35],[1,21]から5x38、minusでは[1,15],[2,30]から5x39、いずれも必要階数2となる。これは閉領域で合計55複素pivotの厳密下界であり、残余階数2は以下の両閉枝の認証で完了した。二閉の二次小行列式は、四要素の項数積の最大値をコストとして全選択を並べ、最初の300個を正確に計算した。plusは280非零、minusは277非零である。各行組の非零選択の先頭4個ずつ、plus31個・minus36個を公開complex_minorsで再計算し、ノルムから許容単元と重複因子を除いた積を因子被覆検証器へ渡した。負閉枝の被覆は完了した。8因子の唯一の極小集合[0,1,2,3,4,6,7]について、許容単元積Uの一次所属と全lift恒等式をQ[p,m,xi]で認証した。したがって全T=-1のAS点で中央階数114、全indexed接次元76、滑らかで唯一のWalsh通過成分となる。正閉枝のノルム8因子・7因子集合の大きなGroebner計算は未認証のまま停止し、次の複素小行列式イデアルの直接証明へ置き換えた。ノルム因子集合そのものの単位性は主張しない。

T=-1の固定二次小行列式（行組;列組、全て0始まり）：([0, 1];[27, 38]), ([0, 1];[12, 38]), ([0, 1];[14, 38]), ([0, 1];[15, 38]), ([0, 2];[12, 38]), ([0, 2];[14, 38]), ([0, 2];[15, 38]), ([0, 2];[27, 38]), ([0, 3];[12, 38]), ([0, 3];[14, 38]), ([0, 3];[15, 38]), ([0, 3];[27, 38]), ([0, 4];[12, 38]), ([0, 4];[14, 38]), ([0, 4];[15, 38]), ([0, 4];[27, 34]), ([1, 2];[27, 38]), ([1, 2];[12, 38]), ([1, 2];[14, 38]), ([1, 2];[15, 38]), ([1, 3];[27, 38]), ([1, 3];[12, 38]), ([1, 3];[14, 38]), ([1, 3];[15, 38]), ([2, 3];[34, 38]), ([2, 3];[27, 38]), ([2, 3];[27, 34]), ([2, 3];[29, 38]), ([2, 4];[27, 29]), ([2, 4];[27, 34]), ([2, 4];[34, 38]), ([2, 4];[12, 27]), ([3, 4];[27, 29]), ([3, 4];[27, 34]), ([3, 4];[34, 38]), ([3, 4];[12, 34])。各normを正確に因数分解し、許容単元と重複因子を除いた積をproduct_generatorsとして公開因子被覆検証器へ渡す。出力CERTIFIED_COVER、唯一の極小集合のunit_product_power=1を確認する。有限体標本を証明に用いていない。


T=+1の固定二次小行列式（行組;列組、全て0始まり）：([0, 1];[26, 33]), ([0, 2];[14, 33]), ([0, 2];[16, 33]), ([0, 2];[14, 37]), ([0, 2];[26, 33]), ([0, 3];[26, 33]), ([0, 3];[28, 33]), ([0, 3];[14, 33]), ([0, 3];[26, 37]), ([0, 4];[26, 33]), ([0, 4];[14, 37]), ([0, 4];[14, 33]), ([0, 4];[26, 37]), ([1, 3];[26, 33]), ([1, 3];[17, 33]), ([1, 3];[18, 33]), ([1, 3];[14, 37]), ([1, 4];[14, 37]), ([1, 4];[14, 33]), ([2, 3];[14, 33]), ([2, 3];[16, 33]), ([2, 3];[26, 33]), ([2, 3];[28, 33]), ([2, 4];[14, 37]), ([2, 4];[26, 37]), ([2, 4];[16, 37]), ([2, 4];[14, 33]), ([3, 4];[17, 33]), ([3, 4];[18, 33]), ([3, 4];[26, 33]), ([3, 4];[28, 33])。公開complex_minorsのdeterminant_parts=[a,b,scale]とclearing_denominatorsを使い、generators=[a*scale,b*scale,積(clearing_denominators)]の31三つ組を作る。同じparameters=[p,m,xi]と全unit_polynomialsをverify_external_complex_ideal.py --input INPUT.jsonへ渡す。分母と除去共通因子は元の許容単元だけであることを検査し、23個の重複しない正規化生成元を得る。SingularのQ(i)上の標準基底とliftから許容単元積Uの一次所属を得る。係数を輸出してQ上のFLINT実虚多項式対へ戻し、元の恒等式と共役恒等式を独立に掛け戻す。出力CERTIFIED_UNIT_IDEAL、unit_product_power=1、independent_rational_pair_identity=PASS、conjugate_identity=PASSを確認した。従って各幾何点の両指標で残余階数2が成り立つ。31式の選択は前述の有理数上の直接計算で、有限体を証明に使わない。

一般の複素イデアル検証器は元の複素生成元を保ち、実部・虚部を独立生成元へ置き換えない。例えばx+i単独のイデアルは単位でない。x+iとx-iの組は単位であり、各個別ノルムがx^2+1で共通根を持つことは妨げにならない。検証器の検査はこの区別、許容因子の除去、零分母・許容外分母・浮動小数の拒否、単元積の必要冪、独立掛け戻しと共役を含む。これは小行列式イデアルの証明で、全次数AS認識の代用ではない。


開層f!=0の6x40残余M_fでは、行を{0,1,5}以外の全19個の3元集合、列を[4,23,39],[20,23,39],[21,23,39]とした57個の複素3次小行列式を検算した。最初はprime97,i=22,(p,m,eta,xi)=(2,1,1,1)で非零の選択を取り、各行組で要素の実虚分子項数の三重積の和が小さい3組を選んだ。証明はQ(i)上の直接3次行列式と公開complex_minorsの分母払いBareiss計算の全57式一致である。factor_norms=falseは行列式の正確性・全内容因子を保持し、ノルム因数分解だけを省く。nonunit_norm_factors=nullとfactor_product_identities=NOT_REQUESTEDを返すので、空因子リストによるノルム単元認証と混同しない。既存32個の独立Sympy行列式検査を保持し、この省略状態も検査した。

この57式は許容AS開を被覆しない。values=[[0,1/4],[0,0],[1,0],[-1/80,1/160]]（各値を有理文字列で指定）、parameters=[p,m,eta,xi]として、元のmatrix=6x40・全unit_polynomials・上の57selectionsをverify_external_complex_point.py --input INPUT.json --output POINT.jsonへ渡す。さらにselectionsへrows=[0,1,2],columns=[0,1,2]を加える。全許容単元は非零、character_ranks=[3,3]、先頭57個のzero[0]は全てtrue、追加式のi指標値は13853/13107200000-5001*i/3276800000である。逆指標の同じ小行列式は零だが、行列全体の逆指標階数は3である。点の複素パラメーター自体を共役しない。全57式の単位イデアル計算とQplusを加えただけの計算は、この正確な共通点によって不成立と判明したため未認証で停止した。再開しない。

列[0,1,2]の全20行組は展開が大きいため、完了証明書を得ずに停止した。正確な共通点で非零かつ低項数の8式に縮約した。固定行[1,3,4]、列[15,23,39],[23,29,39],[23,38,39],[23,28,39],[23,27,39],[15,16,23],[15,23,30],[16,23,29]である。公開complex_minorsへfactor_norms=falseで渡し、8式の正確な計算は完了した。元の57式と合わせた65生成元も、以下の第二の正確な共通点により被覆しない。単独イデアル探索は未認証で停止した。一次xi生成元だけを消去した25終結式にはQplus=16*p*m+1+4*i*(p+m)が共通に割り切れる。Qplusのノルムは256*p^2*m^2+16*p^2+64*p*m+16*m^2+1であり、元の許容単元ではない。上の点でもQplus=0である。したがって一次式の消去だけで残余全域を被覆したとは扱わない。終結式をQplusで割ったイデアルの単位性は未認証であり、それが得られても結論はQplusの元イデアルへの所属までである。


65式の第二の許容共通点は(p,m,eta,xi)=(i/4,0,-1+i,i/64)である。complex_pointへvalues=[[0,1/4],[0,0],[-1,1],[0,1/64]]を有理文字列対として渡す。全65式のi側は零、全行列のcharacter_ranks=[3,3]である。行[1,3,4]だけの3x40行列ではcharacter_ranks=[2,2]となる。第一の点と異なり、固定行への列追加だけでは解消できない。行・列[0,1,2]の小行列式は235/67108864-101*i/33554432で非零である。これらは特異点の主張ではない。列[15,23,39]と全20行組の計算を完了した。元の65式との重複を除く84式にはQplus上の有限97探索で共通点を見つけなかったが、この探索を被覆証明とはしない。

### Plucker分離とモニックグラフによる中央開層の再現

小行列式を個別に追加する方法は、lem:four-cycle-plucker-factor-coverの行列式恒等式へ置き換えた。M_fの全20行組、reference_rows=[1,3,4]、reference_columns=[15,23,39]を用いる。column_setsは順に[20,23,39],[21,23,39],[4,23,39],[15,23,39],[23,29,39],[23,38,39],[23,28,39],[23,27,39],[15,16,23],[15,23,30],[16,23,29]の11組とする。M_f、parameters=[p,m,eta,xi]、全unit_polynomialsを含む入力をprepare_external_plucker_ideals.py --input INPUT.json --output FACTORS.jsonへ渡す。行列式は内部で公開Bareiss検証器により再生成される。共通因子候補DをQ(i)上で計算した後、全20個のD除算と全11列因子の正則性・積をQ多項式対で検算する。Dのxi次数は0、総次数は6である。Dや基準行列式を単元として除外しない。最大公約性は十分条件の仮定として使わない。

生成されたrow_ideal_inputは20式、column_ideal_inputは11式である。後者をverify_external_complex_ideal.pyに渡すと7個の正規化生成元、unit_product_power=1、CERTIFIED_UNIT_IDEAL、独立掛け戻しと共役PASSを得る。二つの公開入力は、完了した因子計算・列証明の入力と全有理関数が厳密に一致した。rank<=3は点の検査ではなく、一般係数体での共役対称性とWalsh所属の次元下界から示す。各特殊点の二指標階数が等しいとは仮定しない。全有限gridの小行列式は単元倍の行因子×列因子なので、行イデアルの単位性を認証すれば十分である。

row_ideal_inputにpencil_variable=xiを加え、prepare_external_monic_graph.py --input ROW.json --output GRAPH.jsonへ渡す。10個のxi一次生成元の最高係数を三基礎変数へ移すと、9個の正規化生成元が基礎単元積Uの一次冪を含む。include_witness=trueで輸出した係数・元入力との単元倍から、全基礎でF=xi+aを行因子の結合として作る。aの実虚分子・共通分母は合計22項、分母はp*eta*(p-m)*(p+1/4)である。全20式についてu_I=q_I*F+r_Iを交差積で検算し、全分母が基礎単元であることを確認する。元のxi,P_plus,P_minusの3単元をxi=-aへ同時に引き戻す。各引戻しを元多項式との差がFの倍となる恒等式でも検証し、積から許容共通因子と分母を除いたHを得る。Hは実虚分子の合計681項である。

GRAPH.jsonのtarget_inputはparameters=[p,m,eta]、元の10基礎単元、20剰余式、complex_target=[H_real,H_imaginary]を持つ。これをprepare_external_localized_ideal.py --input TARGET.json --output REDUCED.jsonへ渡す。gを(g-q*h)/uへ替えてhを保持する初等操作は、uが許容単元である限り局所化イデアルを変えない。Gaussian定数の規格化、零と重複の除去も行い、全57回の恒等式と単元をQ多項式対で検証して12生成元を得た。REDUCED.jsonのoutputをverify_external_complex_ideal_chain.py --input INPUT.jsonへ渡す。出力はinput_generators=normalized_generators=12、basis_generators=20、verified_divisions=14、target_factors=4、unit_product_power=target_power=1、CERTIFIED_TARGET_MEMBERSHIPである。独立な基底所属・除法列・標的因子積・係数共役は全てPASSである。

chain検証器はliftstdで補助生成元を元の12式の結合として求め、その全20恒等式をQ上のFLINT実虚対で掛け戻す。標的の定数を含む四因子も積を検算する。1から始め、元の10単元と標的四因子を順に掛け、Singularと同じ逆変数順序のdegrevlexによる明示的な多項式除法を行う。各剰余恒等式とその共役を独立に掛け戻し、最後の剰余が零であることからU*H所属を得る。基底の完全性・因子分解の完全性・有限体の推定に依存しない。単元積の冪と標的の冪はmax_power/target_power（既定1）で指定できる。基礎全体の単位性ではなく、元のグラフAS開を保ったlem:four-cycle-monic-graph-coverにより行イデアルが単位になる。列単位性とPlucker恒等式から両残余階数3、中央階数114を得る。既認証のDelta=0、T=±1と合わせ、cor:fdc-all-indexed-smoothが全域で成立する。

大きなUHの一括lift、同じ展開標的を用いた除法、S対の無差別追加は完了証明書を得ず停止した。基底だけの計算は短時間で完了し、重い段階は巨大な標的表示だった。再開は上の因子別chainを使い、停止した一括表示を再起動しない。基礎単元だけの旧UNKNOWNは非空の証明ではない。chainの小例検査では直接検証器と単元・標的の必要冪、複素係数、真のイデアル、因子積、許容外分母の拒否が一致する。局所化縮約の検査では非単元零点を保持し、許容単元の除去だけで結論が変わる例を確認した。

複素イデアル検証器はSingularから輸出した係数を、補助変数ciを持つQのFLINT多項式へ直接読込み、ci^2=-1で実虚対へ戻す。全恒等式と共役の独立掛け戻しを保持し、巨大な中間Sympy式を作らない。従来の正閉枝31式と列因子11式の出力が旧経路と一致することも確認した。target_powerとUNKNOWNの区別、複素標的の虚部、include_witnessの正確な正規化情報を検査した。新しいPlucker検査は非単元の基準pivotを持つ外積行列を全点で扱い、非単元の列因子分母を拒否する。モニック検査は基礎では残るが元のxi開条件で排除される二点、空グラフ、未認証の一次係数イデアルを区別する。

四変数の20行因子イデアルの直接探索、25一次終結式のQplus商の探索は、完了証明書を得ずに停止した。未認証の途中計数を採用せず、上記の全点恒等式と三変数標的へ再開先を一本化する。

既知の探索障害も区別する。Lの第40列ではL[5,40]=i*L[4,40]である。第4,6行のxi一次式の終結式は基礎単元倍でDelta-i*(16*g^2-(eta+1)^2)となり、そのノルムPsi=Delta^2+(16*g^2-(eta+1)^2)^2は許容単元ではない。第3行のxi二次式との終結式にも同じPsiが残る。この列単独の全域単元性を仮定しない。古い8x42の単独列ノルムの大きなGroebner探索は停止済みである。現在のMの低項数・xi独立要素だけを使う単独行探索では対象が空であり、これは行全体の単元イデアル性を否定しない。

`verify_external_complex_rank_checks.py` は、行列式1とxiの二実ペンシル、虚係数で行列式-1のペンシル、p+iのノルムp^2+1を許容/不許容とする二例、可換多項式環の独立既知指標階数60/60、零分母の拒否を検査する。実際に階数が落ちるxi=0やp=-iを、許容されていない分母で取り除かない。新コードは中央の計算方法だけで、AS性・全成分被覆の仮定を追加しない。

### 削除二点による全基礎の分数線形座標

`cor:fdc-global-torus-coordinate` はP_plus=a_plus*xi+b_plus、P_minus=a_minus*xi+b_minusの係数行列式Omega=1024*t*s^2*g*ellが全基礎単元であることを使う。w=P_plus/P_minus、D=a_plus-w*a_minus、N=w*b_minus-b_plusとすればxi=N/D、P_minus=Omega/D、P_plus=w*Omega/Dとなり、全AS域はO(T)[w,w^-1,D^-1,N^-1]と同型である。Pの次数低下、DやNの根が0/無限遠と合流する場合を除外しない。`verify_external_fdc_pencil.py --torus-coordinates` が外部入力なしで全恒等式を検査する。さらに `--torus-reduced-input REDUCED.json --pencil-output TORUS.json` により認証済み一次残余をD倍してw一次行列へ移し、全分母の基礎単元性と階数同値を保つ。第一の11x26補集合残余で全係数の変換と一次性を確認した。座標同型だけを全点階数認証と混同しない。

第一ブロックにpencil_general_finish=trueを加えると、一次性を保つ段階消去の後で通常の許容単元消去を続ける。さらに3 pivot、合計55となり、11x38行列の必要階数6へ移る。この残余のxi次数は3であり、一次ペンシルの次数上界9と、6次小行列式の計算を区別する。出力degree_boundに実際の次数を記録する。bounded_bezout_degree=1の定数目標探索では追加行を得なかった。この全AS域の6階数問題は、以下の選択10式だけでは認証できないが、開閉被覆と三角残余による全域定理で解決した。

6次小行列式の被覆を試す場合は、同じ全入力でunit_elimination_only=false、pencil_general_finish=true、--sector 0、--flintを使う。prime=97、sqrt_minus_one=22で、samplesのvaluesを次の順にし、shuffle_seed=0,...,9とする：[[2, 1, 1, 1], [3, 0, -1, 1], [-1, 0, 3, 3], [4, -2, 1, 2], [2, 1, -1, 1], [2, 0, -1, 2], [2, 0, -1, 3], [-1, -2, 1, 3], [3, -2, 1, 2], [-1, 0, -1, 1]]。有限標本は行・列の選択だけに用い、証明にはQ上の小行列式と局所化Groebner証明書を要する。この10式の全域被覆は下記の許容共通零点により不成立である。同じ単位イデアル計算を再開しない。式が増大する場合には、選択小行列の行・列の共通許容因子を先に除くことや、低次数ペンシル側の全基礎判定へ戻る方法を比較し、同じ巨大展開を繰り返さない。

小行列式計算には `fractional_residue=true`、`normalize_selected_minors=true`、`native_determinants=true` を併用できる。選択行の分母だけを許容因子指数から払い、各要素の交差積恒等式を確認する。行・列の共通許容因子を除く際にも対角スケール恒等式を確認する。`exact_mpoly_backend.flint_determinant` は全行・列内容を取り出し、非単元も必ず積へ戻す。完全pivot Bareissの各除算で余り零を確認するので、途中pivotの零点を除かない。計算済み小行列式から許容単元だけを除き、残るイデアル判定をQ上のSingularへ渡す。公開backend検証器は328演算比較と51個の独立Berkowitz比較（零行、重複行、入替え、非単元内容を含む）を通過した。

最初の選択6次小行列式は厳密に136654項、許容単元を除いて30086項となり、因数分解の積恒等式を確認した。xi一次の六因子と、Delta=16p^2-16m^2*eta^2+eta^2-1の二乗に分かれる。このDeltaを新しいAS除外条件へ加えない。基礎(p,m,eta)=(3/20,0,4/5)、xi=1はDelta=0かつ元の全AS単元が非零で、公開四指標検証器のQ(i)上の正確な階数は61/57/61/57、巡回商20である。従って選択小行列式の零点には滑らかなAS点も含まれる。この選択式だけで全域を認証できないことに変わりはない。第一ブロックの全域認証には下記の開閉被覆と三角残余を用いる。これらの係数と大きな出力は外部一時資産だけに置く。

`prop:fdc-cy-singular-codimension` は最初の四標本だけを使い、`divisorial_rank_drop_only=true` を加えて再現する。Q上の厳密行列式計算と許容単元除去の後、逐次gcdの項数は30086、2255、48、1となり、四式で `PASS_NO_DIVISOR` を返す。これは全点での階数認証ではなく、四変数多項式環の一意分解性と体拡大での次元不変性から共通零点の次元<=2を与える。通常CY特異逆像はその部分集合なので同じ上界を持つ。三母数基礎への構成可能像の閉包は次元<=2で、その補集合上のAS直線は全点通常CY滑らかとなる。全通常CY特異ファイバーの基礎は既存の係数イデアルにより閉で、逆像の相対次元1から基礎次元<=1を得る。indexed特異性には他の二ブロックも必要である。

選択10式は、許容有理点(p,m,eta,xi)=(3/20,0,4/5,-5/128)で全て零になる。全10式の因数分解をQ上で行って各積恒等式を確認し、この点で各積の少なくとも一因子が零となることを正確に確認した。元の全AS単元は非零で、元関係の四指標検証はQ(i)上で61/57/61/57、巡回商20となる。従ってこの10式のイデアルは許容局所化で単位ではなく、巨大なGroebner計算は停止した。最初の四式の再現入力へ `minor_zero_witness=["3/20","0","4/5","-5/128"]` を追加すると、許容単元の非零と、展開行列式から独立な6x6有理行列の行列式零も検証する。追加chartは下記の通り得られており、現在はDelta層の全域認証から補集合へ進む。良97での候補値は[5,0,59,28]で、使用前に全許容単元の非零を確認する。因子全組合せを逐次処理せず、二因子の共通零点や残余行空間から縮約する。

第三ブロックにも `pencil_general_finish=true`、`fractional_residue=true`、`unit_elimination_only=true`、`--sector 2 --flint` を用いると、段階消去44 pivotの後でさらに3 pivotを分離し、合計47、残余19x48・必要階数14を得る。全要素でxi分子次数<=3、分母次数0を確認した。これは全AS域の階数恒等式だが、一次残余の必要階数17・次数17の小行列式による点数上界は保持する。

追加chartはprime97・values=[5,0,59,28]・shuffle_seed=10から選ぶ。元の全AS単元が良97で非零であることを確認済み。第一の55 pivot後で選ぶ行は[5,3,2,1,8,10]、列は[4,33,19,6,15,0]（0始まり）。`compute_selected_minors_only=true`、`native_determinants=true`、`--save-minors MINORS.json` により、未証明の被覆を要求せず厳密小行列式を外部へ保存できる。第一の一般消去・fractional_residue・normalize_selected_minorsは上記と同じ。追加式は許容単元除去後28603項で、元の多項式残余から独立に計算した式と非零有理数倍を除き一致し、許容点(3/20,0,4/5,-5/128)で非零となる。これだけで全残余の被覆とはしない。出力はPARTIALで、実際のpivot階数だけを返す。以後は保存した厳密多項式を因子・イデアル計算へ再利用し、元の55 pivotを毎回再実行しない。

因子両立性の再現では、元の10選択式をこの保存モードで出力し、変数を(p0,p1,p2,p3)へ改名する。各式をpython-flint0.9.0のQ多変数factorで分解し、積恒等式を全件確認する。原始整数係数の因子文字列を辞書順に重複除去すると33因子となる。因子添字の各2組について、それが全10式の因子集合それぞれと交わるものを抽出すると16組である。これは二因子で全式を消す候補だけであり、全共通零点の分解とはしない。公開 `verify_external_factor_exclusions.py` にparameters、factors、unit_polynomials、pairs、max_power=1を渡すと、[3,26]、[7,15]、[7,16]、[7,24]、[15,26]の5組で許容単元積Uが二因子のイデアルに入る。各成功についてSingularのlift係数a,bを求め、U=a*f+b*gを多項式恒等式として再確認した。従ってその同時消失は全AS域から排除できる。他の11組はUNKNOWNで、非空・AS存在・次元を結論しない。検証器は合成例(x,y)、(x^2,y^2)、U=x+yでも、一次所属、探索上限1でのUNKNOWN、上限3での三乗所属を正しく区別し、各恒等式を確認した。

## 非分解四交差源の全表示点の接空間

非分解四交差FSCの全表示点の認証は、固定commit `57f6b7e615d4b97135d688f11752f98841d9eb6f` の全AS入力と既存の全源像W所属を使う。非分解四交差全正則証明 `research/proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_NONDECOMPOSABLE_REGULAR.tex`（blob `a888bbaea62841b553d28e2993b58699ec8202f9`、全179行）を再読し、r!=0,1、W任意の全次数Koszul/CYと、W=1の自己同型群増大を確認した。`MODULI_CY_SMALL_COMMUTATORS.tex`（blob `6d1ae5612221602c3feafa013f6f1d246d968acd`、330–394行）の全源被覆・通常同型W↔2-Wを確認した。源の全像包含と全通過target成分を区別する。新規性・独立監査は未確定である。

全母数入力の再構成に確認した同一固定commitのファイルは次の通り。`code/`を省略した行はその直下である。

| 固定入力 | blob | 確認箇所 |
|---|---|---|
| research/proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_FULL_SYMMETRIC_CANDIDATES.tex | 4ee523a2db4adb620501560407052b473c5d0c07 | 1–95行、FSC1/FSC2 |
| verify_cy_one_commutator_double_split_full_symmetric_candidates.py | 7b1ca8a25a6ddc3a8772051e0f17574c3f6d5efe | 1–95行、normal() |
| verify_cy_one_commutator_double_split_full_zero_external.py | aaf771b050bb2c7e883e3b6fdf09ee85454fec55 | 1–82行、R/Fの入力経路 |
| verify_cy_one_commutator_double_split_cross_triple_reduction.py | ce8cb506f474608fa39c84396de868bd6428ff0d | 全50行、11行のR |
| verify_cy_one_commutator_double_split_external_both.py | 87d527f282c8a3ff1501c83bea75394da5680b7f | 1–65行、B/D/F |
| verify_cy_one_commutator_segre_two_squares_external.py | 91c8f23ac6402e67ce82c4efc2d0a87d85364117 | 1–60行、A/AA/J/C |
| verify_cy_one_commutator_rankfour_projections.py | 883a4559c74bbf4693bc65e2580aa239eda79aa1 | 1–55行、S4_22のU |
| verify_cy_three_commutators_reduction.py | 1b5c665f70a8ba4cfbe7daf4068a82f6ab87aead | 1–32行、対称テンソルの1/2規約 |
| verify_scalar_large_commutators.py | 2bea232dd16d7521b35b4ec248aad98878ba152f | 1–34行、標準交代基底と巡回規約 |

再現には `normal()` の置換を、cross_triple_reduction.py のRと external_both.py のFへ適用する。関係はRの六列を転置してJSON `relations` に渡す。外部コードはトップレベルに特殊化計算を含むため、定義と上記依存だけを抽出する。全係数表・外部証明・入力JSONを公開repoへ保存しない。原座標で選択行1,2,3,4,6,7（零始まり）の行列式は-i(r-1)/64。全256係数の反巡回性と im(F)⊂im(R) をQ(i)(r,W)上で再検算し、(3,4)でtop階数6も確認した。全域の階数6とAS性は固定全正則定理を入力とする。

公開 `computations/verify_external_fourier_rank_cover.py --input INPUT.json` には `parameters=[r,W]`、`unit_polynomials=[r,r-1]`、`rank_columns=[1,2,3,4,6,7]`、`expected_ranks=[63,57,59,57]`、`univariate_bezout_variable=r`、`univariate_bezout_degree=1`、`prime=97`、`sqrt_minus_one=22` を渡す。samplesは values=(3,4),(2,0),(2,2),(2,1),(-1,0),(4,1),(3,-1),(4,2)、後五点のshuffle_seed=3,...,7。さらにr=-2でW=0,1,-1,2,3,4,22,-22の八点をshuffle_seed=8,...,15で加える。最初の三指標では全16点を小行列の選択だけに使う。行結合は係数線型代数でWを消し、Q(i)[r]のgcdexにより単元係数を作る。全行恒等式と全乗数の分母を再検算する。単元pivot数61/52/54/55、追加行数9/9/9/11、残余階数2/5/5/2である。

指標番号は1,i,-1,-iの順で0,1,2,3。`--sector 0 --sector 1` は標準指定のままで、16小行列式とur(r-1)-1の単位イデアルを標数零で認証する。`--sector 2` は `localized_elimination_certificate=true` とし、Q(i)[W,r]、辞書式W>rで小行列式イデアルの標準基底を実計算する。その基底元の一つがr,r-1の因子だけを除くと非零定数となり、許容域を全て覆う。`--sector 3` は `all_residual_minors=true` とし、補助変数を用いる標準指定で実行する。残余5行35列の全5950個の二次小行列式による単位イデアルを認証する。部分実行は全巡回商の上界を出力せず、四証明書を揃えて上界20を結論する。全四指標が標数零で認証され、`thm:fsc-all-parameter-smooth-walsh` により全表示点は滑らかなWalsh点となる。W=1の安定群増大値も含む。表示外の全源境界の通過成分は別問題である。

探索行結合は --save-bezout PATH で指標ごとに外部保存でき、bezout_certificateで再生する際も各分母と全行恒等式を再検算する。原係数表・入力JSON・大量の生成行列は転載しない。再開時は上の指標別手順を用いる。第三指標で補助変数を追加した多変数計算や、最後の指標の選択16小行列式だけを反復しない。modStdの候補やsystem("verifyGB")の応答だけを確定判定に使わない。採用した証明書はいずれも標数零の標準基底の実計算と許容単元の検査による。

## 非分解三交差境界の全表示点

固定commit `57f6b7e615d4b97135d688f11752f98841d9eb6f` の `research/proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_TRIPLE_EIGHTH_NONISOTROPIC.tex`（blob `7d7df0b5bcdfaa7a054316381c83ff47b0e0134b`、全79行）を読取。`thm:cy-double-split-triple-eighth-nonisotropic-complete` のTN1、全vでのPBW/Koszul/CY、graded同型v'=v、全graded群Gmを入力とする。`MODULI_CY_SMALL_COMMUTATORS.tex` の上記固定blobの339–394行ではFSCのW=2+r+Ar^2とFBO基底変換によるTN1への全v=-8iAの特殊化を確認した。`code/verify_moduli_cy_cross_support.py`（blob `62a6d4f1cd9f6082ec9eaf75135bc5dfbec329a0`、1–45行）は構成依存経路のみ確認し、このファイル全体の実行はしていない。

TN1の十五係数とgamma=1/8を、上記固定cross_triple_reductionのRへ代入し、六列を転置して公開 `verify_external_fourier_rank_cover.py` へ渡す。`parameters=[v]`、`unit_polynomials=[]`、`rank_columns=[1,2,3,4,6,7]`、`expected_ranks=[63,57,59,57]`、`prime=97`、`sqrt_minus_one=22`。サンプル欄は任意でよく、実行ではvalues=0,1,-1,2,3,4,22,-22、後七点にshuffle_seed=1,...,7を用意したが、実際の証明は全指標で定数単元Gaussian消去だけで完了し、サンプル選択には到達しない。関係小行列式はi/64。全256係数の反巡回性、F=RHR^t、det(H)=-1/16もQ(i)[v]上で直接再検算した。全vでの巡回商20と、既存の全源W所属による局所次元下界76を合わせ、`thm:tn-all-parameter-smooth-walsh` の全表示点の滑らかさ・唯一の通過成分Wを得る。原係数表・入力JSONは公開repoへ保存しない。全FSC閉包・全indexed成分の被覆ではない。

## 非分解対角二交差境界の全表示点

固定commit `57f6b7e615d4b97135d688f11752f98841d9eb6f` の `research/proofs/CY_ONE_COMMUTATOR_DOUBLE_SPLIT_EIGHTH_NONISOTROPIC.tex`（blob `5bddba341231c123d7c60771f99f386b97b8398d`、全120行）を読取。`thm:cy-double-split-eighth-nonisotropic-complete` のEN2全zとEN3のepsilon=0,1、全次数Koszul/CYを入力とする。一般域のKoszul filtration、両端点と孤立表示のPBW、端点交換同型を確認。graded同型と安定群増大の記載はindexed全同型の結論に流用しない。上記固定 `MODULI_CY_SMALL_COMMUTATORS.tex` の339–394行のFSCからの特殊化により、全EN表示点の既知Walsh所属を使う。FSC全表示域の滑らかさには依存しない。

EN2またはEN3の十五係数とgamma=1/8を、上記固定cross_triple_reductionのRおよびexternal_bothのFへ代入する。Rの六列を転置して公開検証器へ渡す。`parameters=[z]`、`unit_polynomials=[]`、`rank_columns=[1,2,3,4,6,7]`、`expected_ranks=[63,57,59,57]`、`prime=97`、`sqrt_minus_one=22`。EN2では `univariate_module_certificate=true` とし、Bézout探索を指定しない。samplesは values=0,1,-1,2,3,4,22,-22、後七点のshuffle_seed=1,...,7とする。定数単元pivot数50/39/43/39、残余階数13/18/16/18、必要な行射影数4/1/4/1。各射影は全列を残し、Q(i)[z]上でN*C=Bとdet(B)の最大公約数1を厳密に検証した。EN3両表示は定数単元pivot63/57/59/57で完了する。全256係数の反巡回性、F=RHR^t、det(H)=-1/16、関係chart小行列式i/64を各表示で再検算した。全パラメーター・代数閉包上の認証であり、有限標本からの推測ではない。全点滑らかなWalsh所属の結論は `thm:en-all-parameter-smooth-walsh`。外部係数表・入力JSONは転載しない。

## P源の四固定点と周期構造付きの変形障害

外部入力は既取得P^+_(2,3)の最高核で、新たな分類入力はない。verify_external_four_fixed_frame.py --input MOD_PATH --exact-input EXACT_PATH --i-residue 22は、Q(i)の最高係数を射影正規化してmod97入力と照合する。正二周期38・48係数枠14、固定関係空間11、P3xP3の全16射影層でちょうど四つの被約座標点を確認。Q(i)上の六変数局所商のm^2,m^3,m^4次元は(1,1,1),(1,1,1),(2,3,3),(2,3,3)。局所Nakayamaと対合の接線作用から長さ1,1,3,3、有限平坦点環のトレース4を得る。八固定点一般枠のトレース8との差は指定周期構造の枝を分けるが、CPとWalshの成分分離ではない。

探索で使える失敗判定も保持する。P(2,1)有理境界はQ(i)最高核1だが全二次関係からの経路商が次数5で58となるので標準ASではない。Walsh量子点の同じ48係数表示は、既知の量子係数(i,i,-i,i,i,-i)をdiag(i,1,1,1)でZhang twistした(-1,-1,1,i,i,-i)で得る。この点の全接79・枠接19と、Pの全接76・枠接14を同一視しない。48語から作る両切断の対角合同重み系の有効階数は7であり、通常偶奇対角作用を超える収縮方向はない。これらは所属証明ではなく、同じ探索の反復を避けるための有限診断である。

## 共有Segre一交換子の統一収縮と全十一射影の被覆

固定commitは57f6b7e615d4b97135d688f11752f98841d9eb6f。以下はresearch/proofs/下の.tex。全域正規形・全次数AS性と被覆を採用し、内部の新しい軌道収縮を別途検証した。全源証明の独立監査ではない。

| ファイル | blob | 取得範囲 |
|---|---|---|
| CY_ONE_COMMUTATOR_RANKFOUR_PROJECTIONS | a1b57ec4047c4b046f549ba01e9466ef0c97e208 | 全文、全16射影 |
| CY_ONE_COMMUTATOR_SHARED_ONE_SQUARE_COMPLETE | 7e893ab7b3916fc25cf9ecc671d551a450ba21e7 | 全文、SOS1・全域PBW/Frobenius |
| CY_ONE_COMMUTATOR_SHARED_TANGENT_PRODUCT_COMPLETE | 771b09bf0bd380e9f62e5d733bbbcb4fb7a9ca38 | 全文、STP1/STP14・全lambda |
| CY_ONE_COMMUTATOR_SHARED_PARABOLIC_SQUARE_COMPLETE | 7b72c299be6a0630619d1aaa4a5cab44d3fdc38a | 1–75,150–末尾、SPQ1/SPQ2/SPQ16と全域PBW |
| CY_ONE_COMMUTATOR_SHARED_PARABOLIC_TWO_SQUARES_COMPLETE | 9817bc50a0d1e4556fb233484b2c56364d2a1000 | 1–90,140–末尾、SPQ2の平方追加と全特殊値 |
| CY_ONE_COMMUTATOR_SHARED_TANGENT_SQUARE_COMPLETE | 32466c1e8e2319042e983d1e657e8294349ffdd8 | 1–75,130–末尾、STS1と全h非零、h=-1/4も含む |
| CY_ONE_COMMUTATOR_SHARED_TWO_SQUARES_COMPLETE | 7d47a283101ce8d70dc0f03c5efa2df0c8d49843 | 1–90,160–末尾、TWS1・全16射影の統合表 |
| CY_ONE_COMMUTATOR_SPLIT_CONIC | c900b9d7f9aa3b08efccf9b3a7142bd28a9498de | 全文、SC両epsilon・座標順・全次数AS |

再現時は各固定表示の六行を語順aa,ab,...,ddで外部JSONへ入れる。parametersは自由母数の文字列、unit_polynomialsはSPQ/SPTでt,t-1,t+1、STSでh、他は空。SPQ2とその平方追加では列ba,ca,da,cb,db,dcの逆行列で六行を正規化する。他は指定PBW行を用い、SCは原行順でよい。contraction_weightsは共有順で[0,-1,-2,-4]、SC出典順だけ[-1,-2,-4,0]。公開verify_external_relation_families.py --contraction-only --input PATHで全係数の分母と定数交換子極限を再生成できる。SPQのAjとC、SPTのC、SC二点、SOS、STP、STS、TWSの全九入力を厳密係数体で照合した。母数の点代入や有限体検査ではない。私有六関係・JSON・係数表は保存しない。

全次数平坦性と最高交叉の延長はlem:weighted-commutator-contractionの公開証明による。七射影のAS点を通る全成分は多項式六成分に限られる。源閉包のAS境界ではその和への包含だけを主張し、追加通過成分を排除しない。既存のB/W接続と空二射影を合わせた全十一共有射影の被覆はthm:cy-shared-segre-component-cover。非共有五射影、零交換子の正次元群、全CY被覆は未完。

## 非共有平方・二直線射影の全域被覆

固定commitは57f6b7e615d4b97135d688f11752f98841d9eb6f。以下はresearch/proofs/下の.tex。元の全分類・全次数AS定理を採用し、新しいindexed成分包含と変形を独立に点検した。

| ファイル | blob | 取得範囲 |
|---|---|---|
| CY_ONE_COMMUTATOR_SEGRE_SQUARE_INTERNAL | 55a6ceaaf6884fe8091a8a37fa8f138f2757a1f1 | 全文、I1/I2と全内部表、全平方射影系 |
| CY_ONE_COMMUTATOR_SEGRE_SPLIT_INTERNAL | 6387a14b33b793ef8826c0c5f0a1a372c37b5d8c | 1–95、全内部表とPBW/Frobenius証明 |
| CY_ONE_COMMUTATOR_SEGRE_SQUARE_TRANSVERSE | 094ec9be2fda1199ecdafd0eaeb05e73df3e264b | 1–75,125–末尾、全四型・全h・直接AS証明 |
| CY_ONE_COMMUTATOR_SEGRE_SPLIT_ISOTROPIC | a9a7cb964bd0aa6457bcb3e5aa3b4be17fd8a500 | 1–85,98–末尾、全三型・全許容k・直接AS証明 |
| CY_ONE_COMMUTATOR_SEGRE_SPLIT_NONISOTROPIC | 97f4900c65c99a7fc19e78a8d16d2508717a04cb | 1–85,105–末尾、量子/C/D/E・全AS・全射影系 |
| CY_ONE_COMMUTATOR_SEGRE_TWO_SQUARES_EXTERNAL | a45e4d15dc11264e4e9b34176b070425fbb22d7a | 1–95、次のE1外側表。今回の二射影包含の入力ではない |
| MODULI_CY_EXTERNAL_AND_DIAGONAL | 9d1e6f0615f860853cf22d0a0439247739d753af | 全文を再取得、次の三射影のDN1/Ziso閉包変形とDX1への入口 |

公開の自己随伴平方方程式の補題は、各Witt対上の2行2列行列により階数0,1,2全体を半単純化する。内部表I1の任意の二次式fを固定してこの曲線を入れ、gamma=1/8-2s^2とする。一般SO4共役はSL2xSL2のテンソル積作用で実現し、行列Oreへ比較できる。全次数自由性は一般・特殊の全Hilbert級数から従う。

再現はverify_relation_symmetrizer.py --twist PATH。内部半単純ではsymbols=(h,F0,F1,F2)、恒等automorphism、I1の六行と本文指定の行列Ore六行を入力する。語順はaa,ab,...,dd、三つのminor_columnsは全て[4,8,12,9,13,14]。源小行列は-(4h-1)^3(4h+1)^3/128、目標は1で、fの係数を反転しない。平方横断四型では本文のJを入れ、twist後の六行をverify_external_relation_families.py --contraction-onlyに重み[0,-1,0,-2]で渡す。全四入力が同じ定数交換子極限となる。

等方全三型の中央ポテンシャル比較はk,s0,s4を記号として行い、非等方C,D,Eも本文のHまたは恒等行列と公開Oreの目標六行を使う。源・移動・目標の小行列は本文に記した単元であり、分母は許容域でのみ反転する。公開verify_ore_component_limits.pyのmatrix_ore_contractionsは第一合流のFを任意のF0*a^2+F1*a*b+F2*b^2へ拡張し、全係数体で四曖昧性と六基底変更恒等式を検証する。Eはr=-1,kappa=-i/2,F=iabで入り、混合項を平方項だけで置き換えていない。私有六関係・係数表・JSONは本repoへ転記しない。源の全分類の独立監査、全CY被覆、源境界を通る全成分の排除は未完。

## CY一交換子の全被覆とDXの等調和五直線型認識

固定commitは57f6b7e615d4b97135d688f11752f98841d9eb6f。以下はresearch/proofs/下の.tex。源分類・全AS定理・閉包包含を採用する。一般群が有限な部分の定理の結論だけで正次元群部分まで被覆したとはしない。

| ファイル | blob | 確認範囲と用途 |
|---|---|---|
| CY_ONE_COMMUTATOR_DOUBLE_SPLIT_NONISOTROPIC | ed71ccf6828549314ee9a7d7eb794d2979786144 | 全文。DN1全三型、DN2/DN5、全許容域 |
| CY_ONE_COMMUTATOR_SQUARE_SPLIT_NONISOTROPIC | 0cd9152fc61c971ba01e5c2b9ce67d05f5fd12bb | 全文。SN1全四型、SN2/SN5、全共鳴除外 |
| CY_ONE_COMMUTATOR_DOUBLE_SPLIT_DIAGONAL_EXCEPTIONAL_VOLUME | c23892348e4659ccd6896585c205e933a3ac86ce | 全文。DX1、Q(sqrt(-3))最高形式、全ASと全群 |
| MODULI_CY_EXTERNAL_AND_DIAGONAL | 9d1e6f0615f860853cf22d0a0439247739d753af | 全文。全純外側のDN/Ziso閉包変形、DX通常twist成分 |
| MODULI_CY_DOUBLE_SPLIT_REMAINDER | 467023589563fb2a21ac1ba8b02cebb2557ab332 | 全文。二重分裂射影全域の六通常閉包 |
| MODULI_CY_FINITE_COMPLETE | 78c025e997f8cbee8fd1d1d7823918a6147f3c39 | 全文中の二平方・平方分裂の全枝、SN等方九表のZiso変形、交差五族のZfd包含 |
| CY_ONE_COMMUTATOR_RANKFOUR_PROJECTIONS | a1b57ec4047c4b046f549ba01e9466ef0c97e208 | 全文。十六射影と階数四関係の全空間 |
| CY_ONE_COMMUTATOR_SHARED_TWO_SQUARES_COMPLETE | 7d47a283101ce8d70dc0f03c5efa2df0c8d49843 | 160–末尾を再確認。rankfour-completeの全16射影の対応 |
| FIVE_QUADRICS_RANKFIVE_UNIQUE | cb25641f3afac610801ea98e8edb09c47f1e7af5 | 全文。階数五関係の一意性 |
| FIVE_QUADRICS_RANKFIVE_CONIC_CLASSIFICATION | 0e6c79b9b8d99bcc0b495d857e151c26b2f0449b | 全文。全射影の円錐曲線型帰着とrankfive-excluded |
| CY_ONE_COMMUTATOR_CONIC_BASE_EXCLUSION | 867352464a52a969f781f867ca32cf62d0705d98 | 全文。全十五混合係数と体積係数の排除 |

新しい比較は公開模型への包含である。DN2/SN2の六行を語順aa,ab,...,ddで外部JSONへ入れ、symbols=(p,q,r,s)、恒等automorphismと、本文のsigma=M・二次補正で作る公開行列Ore六行を使う。全行チャートは列[4,8,12,9,13,14]。verify_relation_symmetrizer.py --twist PATHで全関数体の恒等式と小行列式を検査した。分母と小行列式はs,kappa-s,kappa+sだけに依存し、全許容点を覆う。私有源の表は保存しない。

DXは出典DX1の係数を同出典DE1と既読のrankfour-projectionsの埋込み行列へ入れ、256最高係数を外部JSONのtensorへ語順辞書式で格納する。verify_external_split_isolated.py PATHはQ(sqrt(-3))へ全係数を厳密変換し、分解[0,3]/[1,2]の全重み、全四色階数、一文字階数、純因子行列式、二交代切断の可逆性、72 M^dagger Mの特性多項式を検査する。判別式-2^20*3^3、e3^2-e1^2*e4=2^10*sqrt(-3)は両共役で非零。比較先のBell曲面・直線を構造的に排除し、既存の全分類から孤立類を同定する。有限体接次元だけから成分同一性を結論しない。全gradedファイバーは既存の等調和五直線型全根定理を移して得る。

rank5除外の直接依存を本文で確認したが、外部計算器の全再実行や独立監査は未実施。新しい被覆は全CY一交換子と各源の全AS境界に限る。零交換子の正次元群、全CY終端、全AS成分被覆、全点の成分所属条件と交叉は残る。具体的新規性の網羅確認も未実施。

## CY零交換子四単純基点の全域比較

固定commitは57f6b7e615d4b97135d688f11752f98841d9eb6f。下表はresearch/proofs/下の.tex。源の尽くしと全次数AS入力を採用し、係数表は転記しない。

| ファイル | blob | 確認範囲と用途 |
|---|---|---|
| CY_ZERO_COMMUTATORS_CI22_COMPLETE | 96ee3d2a177670cafc9b8b782a3968ddfae42fb4 | 全文。七射影型、四単純基点の全一覧、同型比較の範囲 |
| MODULI_CY_ZERO_FOUR_POINTS | 1454b8882b1af51d04d53e1b4c96ee76531696eb | 全文。H1→S、F1/G1/M1→H、J/T→P、有限群条件で除かれた正次元群族 |
| MODULI_CY_COLLIDING_POINTS | caa26b6199c9dca46f0e9f0c2585bbf023c90540 | 全文。衝突基点の有限群側の閉包、次手の正次元群の所在 |
| CY_ZERO_COMMUTATORS_FOUR_SIMPLE_SHARED_ZERO_COMPLETE | 84c2b563284c820626ebc91b5c2055ff05c0ebee | 1–100、150–末尾。Q/O/H0/H1と全域AS、FZ4全許容域 |
| CY_ZERO_COMMUTATORS_FOUR_SIMPLE_FIRST_SHARED_COMPLETE | fc7e8316ad80de8ecfcc2afb882b7ee1a5aab79d | 1–105。FN2共通族、全域の分類定理。L/MのASは新しいOre比較からも従う |
| CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ZERO_FIFTH_OPEN_COMPLETE | 8f0237cbc1fa25226c02d54b17f0dadffa5440fc | 1–155。M0/M1、N、全AS証明のKoszul flag |
| CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ZERO_FIFTH_BOUNDARY_COMPLETE | e7cdfdbe30e7b3494f3a20c2753772331afb8684 | 1–90、130–195。C、T_rからR_1への同型とr=0、CのKoszul flag |
| CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ADJACENT_SHARED_ZERO_CORNER_COMPLETE | 8159e4d4562b421ab4a4aa403a59046fcf847f2e | 1–105。残余AZ2二通常代表の定理と群。詳細AS証明は次手で確認 |

再現入力の構成は既読のFOUR_SIMPLE_PROJECTION_KERNELS(FS1/FS2)と各表の表示に従う。源の六関係を標準語順aa,ab,...,ddの外部JSONへ入れる。OはFZ4、H=diag(1,-1,1,-1)と本文の行列Ore六関係、列[4,8,12,9,13,14]をverify_relation_symmetrizer.py --twist PATHで比較する。全小行列式・分母の因子はFZ4の許容域で単元であることを別途式で照合した。

L/MはFN2のlambda=1,e=r=0、x5=fの共通族で、源パラメータをhとする。symbols=[h,f]、unit_polynomials=[4*h-1,4*h+1]、generator_changesは本文のG0,G1,G2,G3、minor_columns=[12,4,7,8,11,9]とする。目標は本文のU=(a,d),x=b,y=cの行列Ore関係。verify_relation_symmetrizer.py --gauge PATHは全入力分母・全基底行列式・全辺チャートの単元性と四行空間一致を検証する。四周期反復が全整数位置の同型を与える。通常自己同型twistへの還元は仮定しない。

NはZERO_FIFTH_OPEN(FZ3)、beta^2=-3の最高256係数を外部tensorへ入れ、verify_external_split_isolated.py PATH --scale 8を実行する。全split条件と特性多項式・判別式・排除不変量をQ(beta)で確認した。二共役は同じ非零条件を満たす。全CYファイバー二点の結論は、既存の全gradedファイバーと通常twistの中山公式から証明する。

五つの軌道極限は本文の表に従い、tensor、target_tensor、weights、symbols、unit_polynomialsをverify_external_tensor_orbit_limit.py PATHへ渡す。F0/G0/Kは既読のCY_ZERO_COMMUTATORS_FOUR_SIMPLE_FIRST_SHARED_ONE_ZERO_COMPLETEのF/G表、他は上表。各族の自由係数を1から0に変えた両最高テンソルを入力し、全256係数の余重み0/2と極限一致を検査した。非定数分母はlambda,lambda+1またはp-1。定数族では補助変数一個を置いても式はそれに依存しない。ASは有限計算から推測せず、源の全次数定理を用いる。

CはFB2の最高テンソルとopposite_diagonal=[1,-1,-1,1]を既存のverify_external_opposite_symmetry.pyへ与え、円分次数4の両共役で対向対称化と階数6,6,8を確認した。肯定的所属には本文のT曲線によるR閉包包含も示した。

AZ2の二代表は相異なる孤立成分を定める（[十七成分の下界](../sections/global_component_coverage.tex)の thm:seventeen-distinct-as-components）。衝突基点の正次元群とCPの同定はこの入力の範囲外。新しい有限体接空間探索をこの版の成分定理には用いない。外部全分類・AS証明の独立監査、全源の計算再実行、網羅的新規性調査は未実施。

## 原始三乗作用の二つの孤立三対一成分

固定as4 commit57f6b7e615d4b97135d688f11752f98841d9eb6fのresearch/proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_ADJACENT_SHARED_ZERO_CORNER_COMPLETE.tex（blob8159e4d4562b421ab4a4aa403a59046fcf847f2e）を全文確認した。今回の追読は105–末尾で、AZ13/AZ14の全colon、有限双対のFrobenius対合、全次数Koszul/AS証明、二通常類と全graded群の確認範囲を含む。源の全分類とAS定理を採用し、係数表と証明本文は転載しない。源の全検証器の独立再実行はしていない。

外部入力は同出典AZ2と既読FOUR_SIMPLE_PROJECTION_KERNELS(FS1/FS2)から作る最高256係数である。JSONのtensorへ辞書式語順でQ(sqrt(-3))の文字列を入れ、normal_index=2、prime=97、beta_residue=71を指定する。verify_external_cy_normal_line.py PATHが両符号についてPASSした。検証器は最高テンソルの反巡回と一正常文字の支持、純/混合六関係、正規作用sigmaの三乗と特性多項式、最高指標1、sigma逆による通常右twistと全中心拡大関係を厳密に比較する。三次交叉とその固有な巡回行列Dを再構成し、特性多項式X^3-omega^(-eta)を得る。Q(zeta9)上のスペクトル射影で全27係数を調べ、正確にa+b+c=eta modulo3の九係数が非零であることを検査する。

さらに全二切断の一次Schur条件と全四位置作用を良い素点97で生成し、アフィン接次元上界60、軌道次元下界60を得た。源は標数零の全次数ASであり、各切断の階数6がこの素点でも保たれる。従って局所化整数環上の核の持上げが可能で、これらは標数零の厳密な上下界となる。有限体の次元だけから成分数を推測していない。

新しい構造証明は、三対一支持と原始三乗固有値からの多重安定性、軌道閉包の周囲成分性、全半安定点＝全AS点＝一軌道、中央三次元商の巡回不変量による二類の区別である。既知十五成分とは次元・一般商・恒等安定群の表現重複度・多項式窓の存在を用いて区別した。各全gradedファイバーは全安定群と全根の捩れ共役定理から三つのk*と決定し、群の増大がないことと唯一のCY表示も証明した。既存のKempf–Ness、全AS半安定性、中心直線の同型消去、全根定理を用い、これらの原典の新たな網羅監査とはしない。

この二成分の証明からは十七成分の下界を得る。上界には別の全点被覆を使う。四単純基点の全像は七既知成分とCPで覆われる。孤立二成分については全AS点と全gradedファイバーを決定したが、非半安定な射影境界全体の分類を主張しない。新規性の包括確認と独立監査は未実施。

## 衝突基点二二・二一一型の全域包含

固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fのresearch/proofs/から次を確認した。全一覧と各族の全AS条件を採用し、通常同型条件をindexed条件へ転記しない。

| ファイル | blob | 確認範囲 |
|---|---|---|
| CY_ZERO_COMMUTATORS_CURVILINEAR_TWO_TWO_COMPLETE | a8556940e798d10cd43c78543716ae808114b19d | 全文。TT1–TT3、全許容域、Koszul filtrationと全Frobenius行列式、Fの独立Ore証明、全群、C→Dの正則極限 |
| CY_ZERO_COMMUTATORS_DOUBLE_SIMPLE_NONZERO_COMPLETE | 8e5698091e3ce9f3e6792215788faeb49ea38265 | 1–115。DS1/DS2、全族表、全AS・全群定理、個別Pの入力。Pの詳細AS証明の独立監査は未実施 |
| CY_ZERO_COMMUTATORS_DOUBLE_SIMPLE_SECOND_COMPLETE | 609c6cb54b24018db982f45c0df088ed0db4cd18 | 1–190。全DT二族、全残余排除、許容環上のKoszul filtration、全Frobenius行列式、群作用 |
| MODULI_CY_COLLIDING_POINTS | caa26b6199c9dca46f0e9f0c2585bbf023c90540 | 既読全文。有限群側の全通常源閉包包含を再利用 |
| CY_ZERO_COMMUTATORS_CI22_COMPLETE | 96ee3d2a177670cafc9b8b782a3968ddfae42fb4 | 既読全文の完全分類定理と一覧。二一一型にこれ以外のAS層がないという外部入力を採用 |

二二型の全関係RはTT1/TT2、二一一型はDS1/DS2の固定基底から作る。最高係数は16行6列の関係行列に対するF=RAR^tを語順辞書式に並べる。係数表を本repoに複写せず、外部JSONで入力する。

TTA/TTB/DS-Pのtensorに、円分次数4、root_symbol=z、opposite_diagonal=[1,1,-1,-1]、nakayama_exponents=[0,0,0,0]を付け、verify_external_opposite_symmetry.pyへ渡す。両円分共役で全256対向対称式と階数6,6,8がPASSした。全AS性は出典定理による。

TTCはsymbols=[r]、unit_polynomials=[r,4*r-1,4*r+1]、twist_diagonal=[1,-1,-I,I]、letter_permutation=[0,3,1,2]をverify_external_pure_square_trace.pyへ渡す。最高指標-1、規格化係数i(16r^2-1)/8、本文のH0,H1,H2,H3,E,p,qへの全256係数一致、E(p+q)=2、pq+TE^2=1+Tを全有理関数体で検査した。各除算は全許容域の単元であり、rの特殊値を追加除外しない。Dへの極限は固定出典末尾の明示的な基底変更を用いる。

TTEとTTFはdiag(1,1,-1,-1)による通常右twistと、本文の公開二方向Ore極限を比較する。verify_relation_symmetrizer.py --twist PATHへ、列[13,3,1,11,9,8]を入れる。源・移動後の小行列式-1/64、目標-1で、t以外の分母を反転しない。t=2,h=0も含む。新しい公開verify_two_sided_ore_contraction.pyは全八母数の有理関数体で全四PBW曖昧さ・六基底変更・e=0での正則性と特殊化を再現する。全次数AS・平坦性は本文の可逆Ore表示から証明し、有限次数の一致から推測しない。

DS-Aはa→a-b/(4l)の自己同型と公開の二可換行列M,N、qを比較する。列[4,8,9,12,13,14]で小行列式-(4l-1)^4(4l+1)^2/64、目標1。全分母はl,4l-1,4l+1のみ。M,Nは同じ冪零行列Jの一次式なので可換で、半単純化する実際の全次数平坦変形により四面体型へ入る。DS-Bはdiag(1,1,-I,I)で三変数可換環上の導分へ移る。列[1,2,3,9,13,14]、源i/8・移動後-1/8・目標1で、rは全域。D(b)=ib^2-4cd,D(c)=(4r-i)bc,D(d)=(-4r-i)bdを全六関係から確認した。

この保存では二二・二一一全源の被覆を示した。各点を通る全成分、既知成分の全交叉、全AS対象の大域被覆は未決。長さ四一点型CF2/CF3の成分所属は次項の固定入力と証明による。外部全計算の一括再実行・独立監査・包括的新規性確認は未実施。

## 最後の衝突型と通常CY像の全被覆

固定as4 commitは57f6b7e615d4b97135d688f11752f98841d9eb6f。以下はresearch/proofs/下の.texであり、源の全係数・証明本文は転記しない。

| ファイル | blob | 今回の確認範囲・使用箇所 |
|---|---|---|
| CY_ZERO_COMMUTATORS_CURVILINEAR_FOUR_COMPLETE | b03959f79a6b3a13ce6e952cdf8e4605e40137b5 | 全文。CF2/CF3六関係、CF14全次数Koszul filtrationとFrobenius、CF4/CF5全通常群 |
| CY_ZERO_COMMUTATORS_CURVILINEAR_THREE_ONE_COMPLETE | 6654a321558279cbbc3432a7967622aacfc17732 | 全文。唯一CT2、CT18全次数AS、通常群がスカラーのみ |
| MODULI_CY_COLLIDING_POINTS | caa26b6199c9dca46f0e9f0c2585bbf023c90540 | 全文再確認。V_hからCT2への明示的な正則衝突とSklyanin源閉包への包含を採用 |
| CY_ZERO_COMMUTATORS_CI22_COMPLETE | 96ee3d2a177670cafc9b8b782a3968ddfae42fb4 | 全文再確認。七射影型の完全表と全許容域の尽くしを外部分類入力として採用 |
| CY_ZERO_COMMUTATORS_DEGENERATE_CHART_SECOND_QUADRIC | 1d6fecfed71a49495b29a7e8c6f69bbf6243eb09 | 全文。退化接三平面から第二二次関係、全零交換子CY像がCI22である系を採用 |
| MODULI_CY_FINITE_COMPLETE | 78c025e997f8cbee8fd1d1d7823918a6147f3c39 | 全文再確認。既存有限群部分の被覆と今回の七型の照合 |

再現ではCF2/CF3の六関係を16語の行に取り、同固定源のQの対称行列Aでw=R^t A Rを外部生成する。公開verify_external_weighted_poisson.pyへのJSONはtensor256有理係数、weights=[0,1,2,3]、prime=97。第二表示だけquadrics=["a*d+b*c","2*b*d+c**2"]を加える。最小四次係数10/21,2、関係重量差1–5,1–4、全93x60 Jacobi/divergence行列階数46,43、第二のJacobian倍率−1/4、厳密対向階数14,8を確認する。二切断全Schur階数196,193、全軌道階数60,60は97上の良い小行列から標数零へ持ち上がる。CT2も同様に同源Qから作り、verify_external_finite_window.py --ranks-only --input PATHで6,6,8・Schur193・軌道61を確認する。有限点スキームの認証とはしない。

新構造補題は、星積のHKR一次項と、Poisson方程式の斉次性を使う。実変形の形式像を最初のeの冪で割り、滑らかなPoisson点を通る唯一の成分を認識する。Jacobian鉛筆点はR22の17次元成分に属し接次元も17なので、第二表示の純平方所属を肯定的に証明する。第一は固定軌道の多項式極限と接次元60からE(3)となる。CTの閉包包含は上記固定源の明示式を採用し、その外部計算器全体の独立再実行とは記録しない。

PymQuantumP3のDefinition2.8/Proposition2.9は比較用で、一次交換子の規約は本文で指定する。今回PDF/HTMLの再取得はHTTP403で未了であり、新たな一次資料通読とは記録しない。六枝の既存証明の依存を保持し、特定量子化の解析収束を追加仮定しない。新規性の網羅確認、外部全分類の独立監査は未完。

全零交換子CY像は九既知成分とCP、c=1,2,>=3の既存全域定理と合わせ全CY像は十一既知成分とCPへ還元した。CPは[零交換子P源の合流](../sections/terminal_image_reductions.tex)の thm:cy-zero-p-in-walsh により75次元の30節点四次三様体型に一致する。この被覆から、CY点を通る全成分や一般indexed対象を被覆したとはしない。

## 位数二の反転偶部分と三符号源

固定as4 commitは57f6b7e615d4b97135d688f11752f98841d9eb6f、以下はresearch/proofs/下の.tex。係数表・証明本文は転載しない。

| ファイル | blob | 確認範囲と採用状態 |
|---|---|---|
| SCALAR_MINUS_FOUR_COMMUTATORS | 2c09fa878dc90c69611c46b9c69d980d04a1603f | 全文。混合15次元と階数下界を照合。本稿では構造証明と全有理線型計算を再構成し、全m=0領域の成分包含へ用いる |
| SCALAR_MINUS_TERMINAL_COVER | ff0553a0437dd5f8f6c67f63b2c0ff9a1fa334ba | 全文。c,mの全残余区分。現在c>=2とc=1,m=4,5の全像を処理済み |
| MODULI_SIGNED_FOUR_ODD | b6573fb1b0a3525129be0cc8061b24c4a92938ca | 全文。SI4既約性、PBW基準点、全有限群四奇関係とその全AS境界のSI4閉包への包含を採用 |
| MODULI_SIGNED_TWO_ODD | e75bab14705aeb5d53a5a7c7c7b03d0eec65583a | 全文。SS1の全E≠0、DS1の全t≠0のAS性、両TD1の全係数閉包、RP2を含む有限群二奇関係の三源全被覆を採用 |
| MODULI_SIGNED_INVERTIBLE_PENCILS | 5326101d78bd69946b9b1a71edf539f33f204cdb | 全文再読。RP2源の既約性と全接線AS閉包を採用。indexed全AS像は新定理でWalsh |
| SEMISIMPLE_DIRECT345_MIXED_RANK_TWO_PENCILS | 99f86f9d293ce513b9800e4f8bf6314198a0d6fe | 全文再読。RP2行列規約と六関係、全係数域を再構成に使用 |
| SEMISIMPLE_DIRECT345_SECANT_SURFACE | c2f8833fcb08a9620264f02e1b24abef14d8cb7d | 全文。RP2全AS域と群、全閉点Koszul証明を読取・採用。外部検算器の独立全再実行ではない |

反転偶部分についてはverify_scalar_minus_reversal.pyだけで70=55+15、体積への全16作用素の像と核、二つの反対交換を再現できる。非スカラー混合写像の階数3下界は本文の全ベクトル証明であり、有限標本の帰納ではない。全m=0（特にc≥4）のB所属は、既存の全両対称AS閉包定理を使う。

三符号源の再現には固定表から外部JSONを作る。SI4は同出典の二偶関係の対称積と8×8奇ブロックを16×16行列へ埋める（VUの添字もUV順に並べ替える）。uv≠0でU逆倍率によりu=vとし、この値とzの和をsに取って原典の二次式を解く。両固有平面へH0を作用させる。SS1/DS1は六関係の四偶・二奇順Rから、前四行の対称積10個と後二行の交代積1個の線形結合を作り、全256巡回方程式の一次元核でトップを復元する。SS1にはH0⊕H0、DS1にはt=h²としてH1⊕Hhを作用させる。Hの具体式は新定理に記載した。JSONのtensorは辞書式全256係数、cyclotomic_order=4、root_symbol=i、nakayama_exponents=[0,0,2,2]、klein_cocycle=true。opposite_diagonalはSI4/SS1で[1,1,1,1]、DS1で[1,1,-1,-1]。parametersとunit_polynomialsは順に[a,t,s]/[s]、[C,D,E]/[E]、[h]/[h]。verify_external_opposite_symmetry.pyが全巡回・文字・交換恒等式、隣接6,6、反対8/6/6、色階数1122/2211/2211を厳密検算する。DS1の平方根の両符号を含む。一般チャート以外のAS値は正則な最高直線射と閉包包含で扱い、特殊値を有限階数でAS認証しない。

三基準点の元の六関係を480交叉方程式へ入れると最高核は一次元で、四つの隣接切断が有理数上で全て6となる。全二切断Schur行列と全四位置軌道をverify_external_finite_window.py --ranks-only --input PATHへ渡すと、97で階数191と60/61/61を得る。源の全AS性、先に得たC-所属と既知次元65を合わせて初めて周囲の滑らかさ・一意性が従う。独立監査・全成分交叉・全gradedファイバーは未実施。

RP2基準点(k,A,c)=(1,5/2,6)の六関係を固定RP2式から16語順に組み、外部JSONのrelationsへ渡す。verify_external_resonant_half_period.py --input PATHは全480交叉の最高核一次元、全256巡回、隣接6、反対16、97でSchur180・軌道61、全四射影層の有限点台を検証する。奇位置の(01)置換だけで位数4枠へ移り、s=deltaS=4/5,q=alpha beta=-4/25,deltaT=Delta=0,detS=detSgamma=-208/625を得る。F不変Lagrangeグラフの相対接空間は4次元、d(deltaT)は(-30/13,0,-15/13,24/13)。任意のh0,h1,h2,j0,j1,j2,q,sで行列式をqに保った普遍反シンプレクティック対合と、基準点から二倍率を独立に動かす恒等式を正確な有理関数体で確認する。deltaS側の微分消滅に依存せず、deltaT=tの相対滑らかさで共鳴点を五次元半周期族の閉包へ含めた。有限窓下界により唯一成分Walshとなり、既約源の全AS境界へ延長する。旧正負二周期探索・c=0,k=-1/2の局所精密化は不要になった。私有係数表・最高JSONは保存せず、固定出典と汎用検証器だけを保持する。

MODULI_SIGNED_TWO_ODD/FOUR_ODDも全文再読。RP2へのDS2全係数・交代語零の唯一有限軌道の包含、有限群全体がSI4/SS1/DS1/RP2の四源に尽きることを採用した。全外部計算器の独立再実行とはしない。新系でこの全通常像と四源の全AS境界はC-とWalshの和集合に入る。SI4・SS1・DS1はC-、RP2はWalshへの包含である。任意の正次元群対象への被覆を含意しない。MODULI_TRIPLE_SIGNED_FINITEも次の残余入力として全文再読したが、今回そこから新たな包含は主張していない。

続く三重符号終端の入口も固定refで確認済み：MODULI_TRIPLE_SIGNED_FINITE（91ae04c24abfa25d49c12e1583dbf53b55e631c0、全文）、SEMISIMPLE_DIRECT337_NEGATIVE_HYPERPLANE_COMPLETE（099ee2c7babb2f89787f903700bb7ffcc6c600ad、全文）、SEMISIMPLE_DIRECT338_POSITIVE_HYPERPLANE_COMPLETE（17674d607642219cd4d855ee8177c776f52bc7d2、全文）。これらの全源をindexed成分へ接続したとはしない。GitHubのcontentsディレクトリ一覧が先頭1000件で止まるため、そこにないファイルは検索でpathを確認して固定commitで読む。

## 分離交換作用素とスカラー負型の層の一括還元

固定as4は57f6b7e615d4b97135d688f11752f98841d9eb6f。以下はresearch/proofs/下の.texを全文確認した。非公開係数表・証明本文は転記せず、源の全回収・全AS性は外部入力として採用し、独立全監査と区別する。

| ファイル | blob | 採用範囲 |
|---|---|---|
| SCALAR_MINUS_THREE_COMPLETE | 2e17c6f0d118541bd68df0662820e5d10dbd3f64 | 四内在型の全一覧。反転偶三型の細分を新たな入力にせず、既証の全m=0包含で一括処理 |
| SCALAR_MINUS_THREE_MIXED | cf46b95ef12fc00bab32ff4c6f3a84d18e70a7cd | 非零奇部分の唯一量子星型への全回収、Jordan型の尽くし。符号twistによる多項式類への同定は本稿 |
| SCALAR_MINUS_TWO_RANK_FOUR_MIXED | 885614cff1d0c92c7077787b6584b189f1567efb | Jordan22全排除と半単純22の全分離交換表示、例外の全冪零型。新しい量子平坦変形を全域へ適用 |
| SCALAR_MINUS_TWO_MIXED_COMPLETE | 32071c76da8bfb24fca95131448ec338e3159960 | 非零反転奇部分・二交換子の全五型と残る三型の位置 |
| SCALAR_MINUS_TWO_MIXED_STAR_ZERO_SQUARE | 5c29cffae453b27c630a2194ccadec9ee5a7e4bc | 全D+LDLᵗ=0とdet(I+L)≠0、全次数AS、最高ブロック。共鳴因子と全域CY twistを新たに証明 |
| SCALAR_MINUS_TWO_MIXED_STAR_DEFORMATION | 5db2446daec67553f5105ecc0e0cecfea8513212 | 共通一点因子の唯一例とPBW。上記零自乗層のD=B=0に含まれる |
| SCALAR_MINUS_TWO_MIXED_STAR_NONZERO_SQUARE | 2cc5f14e2717fea53f20428866a3d95e9bd38391 | 全10方向ブロック、水平rank2全AS、rank3の階数一帰着。全rank2像は新しい量子流入でWalshへ接続 |
| SCALAR_MINUS_TWO_MIXED_STAR_ANISOTROPIC | 79180f865806ce91fcc5e144dc94b7cb59ac66bc | h≠0,detA2=h²の全AS域、全局所化係数上の有限Koszul filtration。新しい共通AS族により全像をWalshへ接続 |
| SCALAR_MINUS_TWO_NILPOTENT_TRANSVERSE_SQUARE | 48e8fe937314a42316ba9d8f42d6ae2db9b28b2d | 全γ(ac-b²)≠0、双対の二正規二次式からの全AS証明と全群。一定二位置符号で全B像を新たに証明 |

verify_separated_plane_exchange.pyは外部表を使わず、任意の二行列X,Yとqの九独立係数で全四重なりを再生成する。混合規則はqI+X⊗Y、内部は可換。Yを三角化してMd=qI+dX,Mf=qI+fX、δ(u)=e(Xu)w0を得る。全次数AS性は二回の可逆Ore拡大定理を使い、有限次数の計算だけから推定しない。X+s diag(1,-1),Y+s diag(1,-1)の判別式は先頭4s²で、交換行列式の非消滅開は特殊点を含む。全係数環でPBW自由なので、実際の平坦AS族の一般点が量子となる。元の源の中山を変形中に固定する必要はない。

零自乗層ではLの特性式z(z²+d)から、対称補正の全作用素の固有値1,1,1,1+d,1-d,1-dを得る。d=0は冪零性で処理し、AS域d≠−1では非零補正がd=1の二固有平方方向だけとなる。D=0ではvの符号対合、d=1では固有基底(v,x,y,z)で重み(0,1,3,2)の四乗根自己同型を使う。最高指標は双方−1、四乗は恒等で、通常twist後の中山は恒等となる。非零補正だけを一般点として特別扱いせず、全D=0・追加平方・水平係数を含む。

支持検算は、原典の反転奇部分と対称ブロックから全語の和集合を外部入力する。D=0の64語ではtwist_exponents=[2,0,0,0]、共鳴36語では[0,1,3,2]。verify_external_eighth_images.pyのsupport_twistモードへcyclotomic_order=4、nakayama_exponents=[2,2,2,2]、top_character_exponent=2、expected_nakayama_exponents=[0,0,0,0]を渡す。全係数の支持、両円分共役と全例外の零係数を包含する。支持和集合を作る際には、原典の対称ブロックSの曲率C_abcd=S_adbc−S_acbdと反転奇体積作用を用い、全256巡回式も記号的に確認した。全AS性は上記固定原典から別に採用している。

RP2については指定した基準点で、位置2,3の単項基底変更の支持を全24²通り絞り、残る二支持の正負二回転式を可逆対角係数で飽和して解がないことを探索で確認した。任意基底による二周期化や所属の不存在を主張しない。c=0,k=−1/2の特殊AS点では単項二回転表示があり、反対rank8・Schur上界77である。この局所情報だけでは成分を識別できず、同じ探索を全被覆の必須経路としない。

非零自乗の次手の基準点は、rank2でB=diag(1,1,0),m=(0,0,1),D=diag(2,3,0),α=5、rank3でB=I,m=(0,0,2),D=diag(0,3,3),α=3で、双方c=1。後者はA2=diag(1,4),detA2=h²を満たす。固定10方向ブロックをf,Q,k,eの16語ベクトルへ埋め、その列像から六関係を取り、全480交叉で一次元最高核を回収した。巡回不変も全256係数で確認。両点で97の隣接6,6・反対15、全Schur180・軌道61。これは接次元上界76であり、局所次元・滑らかさ・CP/Walsh所属を認証したものではない。


非零自乗の二水平階数の新比較は thm:scalar-minus-star-nonzero-walsh。rank2ではD2=[[p,t],[t,r]],alpha=p+rを固定10方向ブロックへ代入し、16語へ埋めた列像を六関係とする。共通基底(v,x+iy,x-iy,z)で逆順六列[4,8,9,12,13,14]を単位行列にする。Q(i)[p,t,r]上で全分母は定数、重み(-1,-2,-2,-4)の全初期六平面の比は(-i,i,-1,i,1,1)、三角積(-i,i,-i,i)。verify_external_relation_families.pyのquantum_ratios、expected_triangle_ratios、unit_polynomials=[]、--contraction-onlyで再現できる。元の外部表・256係数は保持しない。三係数の全零点を含む。全最高係数でも最小重み-9の24語を検算した。
共通AS族は本文のb,p,r,hと三つの3×3ブロックで再現する。F=h²-(1+bp)(1+br)に対して三行列式は-pF,-rF,F、二次小行列は-(1+bp),-(1+br),-1。h≠0の全域でrank6。b≠0の共通基底diag(sqrt(b),1,1,1/sqrt(b))は固定ANISOTROPICのA2=diag(1+bp,1+br)へ移す。全次数AS、一定Hilbert級数、被約滑らかな基底から平坦性を得る。rank2基準点の正のWalsh所属と既存のSchur180により初めて局所次元76・滑らかさ・唯一成分を認証した。上の旧接上界だけでの未判定状態を置き換える。rank3の全重根境界は既約係数域と最高直線の正則性で覆う。
次手の冪零横断平方型では固定六関係を(f,v,x,y)順で入力し、gamma=1,a=2,b=1,c=3を取れば全480最高交叉は一次元、巡回不変な54支持となる。この表示ではfとv双方を含む語も四文字全異の語もない。従って同基底の共通対角流入を再探索せず、四位置変更または半単純源との実変形を使う。未認証の成分所属・滑らかさは主張しない。


### スカラー負型の二交換子完了と一交換子の上位混合階数
2026-12-10、単独担当が次の固定57f6b7e615d4b97135d688f11752f98841d9eb6fのresearch/proofs以下を全文確認した。全表・全AS・排除は外部入力であり、全独立監査ではない。

| 固定ファイル（.tex） | blob | 採用範囲 |
| --- | --- | --- |
| SCALAR_MINUS_ONE_ODD_THREE_EIGENVALUES | 6fd07104df9a2a2e5c63240958c5b1aea503b85a | 一交換子m5の全係数、三共鳴、全AS。t=0全域とt非零半単純域にCY twist、残る境界に閉包を適用 |
| SCALAR_MINUS_ONE_ODD_COMPLEMENTARY_JORDAN | 2e54244b883253dec94464497364d043080aa261 | 補空間Jordanの全AS類。全二次数(2,2)からCYへ |
| SCALAR_MINUS_ONE_ODD_REMAINING_RANK_FIVE | 7cc4bdd7ad6c4a6ded5baa2f6bd9704df224569b | 残る(21)|(1)、(31)の全排除 |
| SCALAR_MINUS_ONE_ODD_RANK_FOUR_SEMISIMPLE | ed8e0c47c3dc91d0c7233dc9348d5a6e4546ea83 | 一交換子m4の全二表と全AS Koszul filtration。全域をBへ接続 |
| SCALAR_MINUS_ONE_ODD_RANK_FOUR_NIL | c7e79ecea626da81f5729dfa2d1e1bbbd1533096 | Jordan22の全排除 |
| SCALAR_MINUS_ONE_ODD_NIL_FLAG_COMPLETE | 8eb41ede487c0f6f6ad3efe8e5b9f37554831419 | 全六関係、全AS、cor:minus-one-rank-three-coverage。全域Bへ接続 |
| SCALAR_MINUS_ONE_ODD_STAR_HORIZONTAL_COMPLETE | c87aa500470f390c08e1efbfad79c0ec7a3c1c7e | 全水平束の二追加族と四単点族への依存。全ASと全群を全文確認。第一族はL、第二族はWalshへ接続 |

二交換子冪零型の再現は(f,v,x,y)順の全六関係から最高核を取り、verify_external_opposite_symmetry.pyへopposite_diagonal=[1,-1,1,1]、cyclotomic_order=4、nakayama_exponents=[2,2,2,2]を渡す。Q(i)(a,b,c,gamma)の全最高係数はffff=1で規格化し、全480交叉も確認した。分母はgammaの冪、一般階数6,6,8。全a,b,cの零値は外さず、最高直線の正則性と固定全ASにより全域Bを得る。
一交換子m5ではsupport_twistの入力を全二次数(2,2)96語、重み(0,0,1,1)、または全異24語とppqq全6語、重み(0,1,0,1)とする。全指標2、元中山指数2、四乗根なので新指数0。前者はt=0と補空間Jordanの全域、後者はt非零でXを対角化できる稠密開。三固有値の原11方向行列でも、Y=Z=0,X対角にした全256最高係数の30語支持と巡回を恒等検算した。X²=0境界には別の既約quadric閉包証明を用い、CY twistの全点延長を主張しない。
一交換子m4は原対称五方向・曲率・奇作用素T=diag(0,0,1,1)から最高テンソルを構成する。原偶部分の七係数を独立にした段階でE=diag(1,-1,-1,1)の二対向恒等式を全256係数で確認した。第一表のalpha非零局所化Q(alpha,C,t,u,v)と第二表Q(A,C,u,v)を公開opposite checkerでも確認、双方一般6,6,8。第一表の全域はalpha gamma=1+(t-uv/t)^2の既約開なのでalpha=0、特に両方零のlambda=+-iも含む。原表と最高係数は外部入力のままとし公開repoへ保存しない。

冪零旗は元の最高交叉から再構成し、(x,y,z,t)でopposite_diagonal=[-1,1,1,1]を用いる。全域を(C²-AZ²)(mu²-A lambda²)≠0,fj-g²=1へ可逆に置換し、f≠0でjを消去する。対称五方向x²,Qxy,Qxz,元の二純対称式のブロック係数七個を未定にした曲率と奇作用素x⊗t*から全160交叉式を解き、巡回から全480式を保証する。58支持の全二対向恒等式を公開checkerで確認。f=0は既約性と最高直線の正則性で別途含める。
水平二元場は元の六関係と、原稿の導分Oreの六関係をverify_relation_symmetrizer.pyの--twistへ渡す。symbolsは六係数、automorphismはdiag(1,1,1,-1)、三つのminor_columnsは全て[1,2,3,6,7,11]。自己同型性と両包含が恒等成立し、三小行列式は-1,-1,1。全例外値にも同じ証明が適用される。
水平二重点の零点は原稿のF0,F1,F2,F3でWalsh階数14のR=1,Q=sqrt2,N=0に送れる。公開verify_external_eighth_images.pyのmode=walsh14_anchorへ固定第二族(v,m)=(0,0)の六関係、原稿のbases、prime=97を渡す。全480交叉から最高を回収し、全256係数と隣接6・対向14、Schur接空間上界76・軌道60を確認する。Walsh所属と次元76から初めて局所次元76・唯一成分を結論する。

### 一交換子半単純m3の全水平被覆と非水平の次入力
2026-12-10、固定57f6b7e615d4b97135d688f11752f98841d9eb6fのresearch/proofs以下を単独担当が全文確認した。

| 固定ファイル（.tex） | blob | 採用範囲 |
| --- | --- | --- |
| SCALAR_MINUS_ONE_ODD_STAR_FOUR_HORIZONTAL_POINTS | d45a4a0dd149f7c21af8932f971dec35fc782a74 | 全h(h²(N+1)-1)≠0、全AS Koszul filtration、全同型。共通Gと階数族で全Walsh像を新たに証明 |
| SCALAR_MINUS_ONE_ODD_STAR_GRAPH_UNCOUPLED_COMPLETE | 7ada3f700382ae1bf8a0ac00c57a257d0e2b5ab3 | 全AS像をWalshへ帰着済み。V=0全候補GT、自由基底と全次数Hilbert、12次までの有限必要十分AS判定、認証点(1,0,1)、全群。全所属は後掲の固定全閉包包含による |

水平比較族の再現は原稿のA,V,Cを固定源の対称・曲率・奇作用素構成に入れ、u=(1+rb²)/(1-rb²),v=2b/(1-rb²)を代入する。公開checkerのmode=rank_six_family、parameters=[r,b,M]、unit_polynomials=[1-rb²,1+rb²]、minor_rows=minor_columns=[1,2,3,4,5,7]、point=(0,0,0)、bases=原稿F0..F3、prime=97とする。全分母と小行列式の単元性、全Schur零、巡回、特殊点の全四位置Walsh比較を検査する。中間ASは検証も主張もしない。独立に四単点源の原五方向行列から最高を構成し、全480交叉と共通G後の全256係数一致をQ(i)(h,N)で確認した。Gでの係数比較はr=1,u=i(h-h^-1)/2,v=i(h+h^-1)/2,M=-(h²-1)N/4、交差束係数=-(h²+1)N/4。u=0,-1は稠密開からの全AS閉包で扱い、N=0を除外しない。

統合入口SCALAR_MINUS_ONE_ODD_STAR_GRAPH_DIAGONAL_NONZERO.tex（固定同commit、blob01d5cf7dd11cf923a307dc921593621c25e1955b）を全文確認した。二つの対角表の全AS判定と末尾cor:minus-star-semisimple-rank-three-coverageを読取。全半単純m3は単根平方束、水平束、graph束で尽きる。平方束も未処理でありgraphだけが残るとはしない。graphは恒等特異水平束、結合rank0,1,2の完全表を必要に応じ選択取得する。GT認証点(1,0,1)はopp14,affT<=76,orbit61、一般候補(5/4,3/4,2)はopp16,affT<=76,orbit61、双方good97。対角二位置符号は両点で失敗したが、任意基底での所属・非所属は未決。一般候補のASは別途必要十分条件を検査する必要がある。


### 一交換子半単純m3の零ブロックと全rank2結合の像
2026-12-10、次を固定57f6b7e615d4b97135d688f11752f98841d9eb6fのresearch/proofsから全文確認。全source回収・AS・閉包は採用入力で、全独立監査ではない。

| 固定ファイル（.tex） | blob | 採用範囲 |
| --- | --- | --- |
| SCALAR_MINUS_ONE_ODD_STAR_SQUARE_PENCIL | ef78de513a1e61cd1bcd0e55473b16e104cc2d25 | 全単根平方束と全AS。全係数CY twistへ帰着 |
| SCALAR_MINUS_ONE_ODD_STAR_GRAPH_ZERO_BLOCK | 8f76fa1be5b80825d55f5c8918a1b0c167d35928 | 非水平A0=0全回収、全Ore AS、全群。全CY表示を構成 |
| SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SINGULAR_PENCIL | a430b10405aecb0f6492d70b9f027bd38e6a9d98 | 恒等特異な水平束、共通二元支持、A0=0の全同値 |
| SCALAR_MINUS_ONE_ODD_STAR_GRAPH_INVERTIBLE_ORBITS | d057689339c740f84d86beb5a07960904fcbd9e5 | ID/IA全係数と群、例外g直線の全g≠0,1 AS。g=1を水平二重点へ接続 |
| MODULI_ONE_COMMUTATOR_GRAPH | 4ecdb876a738c9f0c690c2bb9f06f552920c20cc | 全二方向結合の既約19次元源、ID/IA/TN/TI全AS境界包含。全indexed像をWalshへ新たに同定 |
| SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SQUARE_SINGULAR | 9295abdce06a00265eed1a759588e675e392c94e | 全lambda≠0 AS、正規語とTor上界、全群。後掲全閉包包含で全Walsh像 |
| SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SQUARE_SMOOTH | 3d4fd818ed664489aa0678a815cadf51757d2f57 | 排除・全候補と同型。全AS域は後掲TRANSVERSE_REGULARで取得。全AS像はWalshへ帰着 |

全零ブロックCY比較はQ0,Q1の六係数とlambdaを独立とし、原稿の導分Ore六関係をverify_relation_symmetrizer.pyのtarget_relationsへ置く。元の三源を統合するsigned六関係を外部入力とし、automorphism=diag(1,1,1,-1)、三つのminor_columns=[1,2,3,6,7,11]で全七係数を比較する。三detは-1,-1,1。曲率の二対{xt}とQ0、{yt}とQ1+lambda*t²、および星型奇体積から最高を作り、全480交叉・巡回・定数非零係数・奇t支持を確認した。support_twistには全120奇t語、order2、weights[0,0,0,1]、元Nakayama指数[1,1,1,1]、character1を渡す。全零係数も計算から除かない。
全rank2包含はINVERTIBLE_ORBITSのg直線の六関係をそのまま再生成する。g=1のtargetは既存水平二重点(v,m)=(0,1)、恒等automorphismと三minor_columns=[1,2,3,4,5,7]で全六平面一致を確認する。family checkerにはparameters=[g]、point g=1または2、modular_prime=97。関係det-1、最高核1、Schur上界76、軌道61、軌道+母数微分62を両点で確認。対向階数は順に15,16。正のWalsh所属・局所次元76は原稿の別論証であり、計算値のみから推定しない。
GTの素朴なt縮小境界（scaled n=o=g=1,t²係数0）は最高交叉次元4で失敗する。GSでは元の五対称方向とJ=diag(0,1)、V=(y,0)、A0=diag(-1,1,1)、lambda自由から全最高を構成し全480交叉を確認。両対向核の行列はXZ+ZX、rank2。lambda=±1,±2でopp15,affT<=76,orbit61（97）。Walsh正常形の核は可逆なので直接同型とはしない。これら私的入力は公開repoへ保存しない。


### 全正交換子域の完了と零交換子冪零像
2026-12-10、固定57f6b7e615d4b97135d688f11752f98841d9eb6fから以下を確認した。

| 固定入力 | blob | 読取・採用範囲 |
| --- | --- | --- |
| research/proofs/MODULI_STAR_GRAPH_BOUNDARIES.tex | db3fa3c0ad33477a46d02330d0e93b004c3b760d | 全文。六rank1表・GTの肯定的全閉包包含と一交換子m3の全被覆。通常成分数はtargetへ移さない |
| research/proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_SQUARE_TRANSVERSE_REGULAR.tex | e175a4d09161045179afcc6e7a62102fbed45af8 | 全文。GQの全閉点で次数3–10の八階数がAS必要十分、(1,0)の認証。候補全域ASとはしない |
| code/verify_moduli_star_graph_boundaries.py | f1d2476697986c424532de537839db0bde958ba2 | 全文読取。二段有理極限を独立に再検算。十点の通常接行列全再実行はしていない |
| research/proofs/MODULI_MINUS_MIXED_THREE_ZERO.tex | cfbc38447d303f1271d3f44885ad645ccf597fe3 | 全文。c0m3の全Y/Zzb被覆、冪零NZ1全回収。後者を新たに全Bへ帰着 |
| papers/as4-moduli.tex | 20ab871c28532d2cc0c2bba63bdf557d78eed6f0 | 3660–3935のうちNZ1定義・全係数AS証明・PH点、4190–4385のY成分・曲線を選択読取。全稿を読んだとはしない |

GQは元の六関係を外部JSONへ置き、parameters=[p,Kq],point={p:1,Kq:0},modular_prime=97をverify_external_relation_families.pyへ渡す。pivot列[0,1,2,3,5,6]、det=p²、最高核1、affT<=76、orbit61、orbit+母数63、対向15。これは正の源全閉包包含を代用しない。
零交換子冪零の全対称性は新しいverify_nil_zero_opposite.pyがZ上で21独立基底の全256係数を検証する。源の数表は不要で、ASは固定NZ1の全次数証明から取る。固定PHのNZ5と、対称Fの辞書順十係数(1,2,3,5,7,11,13,17,19,23),a=1,B=Iの有理AS点で、外部最高をverify_external_opposite_symmetry.pyに渡して二位置E=diag(1,1,1,-1)の全恒等式と(6,6,8)を確認した。後者のapolar三二次式のGroebner基底は零次元、Cdet=-168,dF=5/28。両点のSchur上界77は通過成分の一意性を与えず、Y全像は未決。非公開最高係数は保存しない。

同じ固定as4-moduli.texの4385–4470、4520–4745、5040–5138、8000–8115を追加選択読取。Zzb定義源・全次数正規拡大AS・全境界閉包を採用し、新たに全indexed像をPへ送った。全十四係数で元関係行列RにI⊗diag(1,1,1,-1)を掛けた行列と中央targetの行が項ごとに一致。自己同型は六行の符号(-1,-1,-1,1,1,1)で確認。水平交代係数ブロック2lambda Iと垂直単位ブロックにより全lambda非零で独立。奇v最高指標の普遍120語検査は既検証を再利用した。
Y曲線のs=1は固定AS認証済み。六関係からQ(i)で全480最高交叉の唯一線を再生成し、97でi=22としてopp16,affT<=76,orbit61を確認した。正のWalsh/CP所属はまだ未証明であり、対向16から成分を分離しない。非公開源の曲線・最高は外部入力としてのみ保持する。

同固定稿6165–6515も選択読取。三平方源T3の全AS完全交叉証明と全Y包含、RZ3/RZ10表示を確認。次手の六標本では(1,1,1)の対向核束が共通核を持ち、Walshrank14正常形との同型は除外されるが、成分所属は未決。全六点の良素数97上界76を独立に確認した。


### 最大混合階数の全被覆と残余閉包の入力
2026-12-10、同じ固定57f6b7e615d4b97135d688f11752f98841d9eb6fから以下を全文選択読取。

| 固定入力 | blob | 採用範囲 |
| --- | --- | --- |
| research/proofs/MODULI_MINUS_HIGH_MIXED_TOTAL.tex | 6610b6ad847f21075a60749feeb7ca4f7534df23 | 全m6の0001/0011/0112トーラス被覆。証明の三固有値非零補正だけが0112を必要とすることを使用 |
| research/proofs/SCALAR_MINUS_ZERO_THREE_EIGENVALUES.tex | c7463318d09aeaaf6db671a468b68661592e903b | 三固有値の全係数、例外多項式、全次数ASを採用。非零補正を1にする基底倍率と零補正も含む |
| research/proofs/MODULI_MIXED_FOUR_CLOSURE.tex | 57f31ad340ea37fd4ccce84a658084341bc4287d | 全五閉包とN22のZaxへの実曲線・包含。残るc0三閉包のtarget所属は未決 |
| research/proofs/MODULI_MIXED_FIVE_COMPLETE.tex | 26eeacebe18ab26b5f277ace7b2bc977e14fbd47 | 全十閉包と全支持被覆。通常成分数をtargetへ転用せず、次の入力とする |

三固有値比較は外部JSONにparameters=[A,p,w]と固定源の全最高256係数（文字順b0,b1,c,d、固定対称・交代分解の規格化）を与え、`python computations/verify_external_two_unit_gauge.py --input PATH`で再現する。全係数は公開repoへ写さない。係数体Q(i)(A,p,w)、全域A(A²−1)(A²+1)≠0、源制約w(A⁴+6A²+1)=0。四位置H^(−j),H=diag(1,1,i,i)と並べ替え(0,3,1,2)、尺度i(A−1)²、公開母数beta=−i(A−1)/(A+1),P=−i(A²+2Ap+1)/(A(A−1)²),Q=(A+1)²/(A(A−1)²),Y=−2iw(A+1)²/(A−1)⁴を比較する。恒等式は源制約を課す前に成立し、全分母とbetaの共鳴因子も検証した。共鳴非零補正ではHを通常自己同型と見なさない。全次数AS・源被覆は採用入力で、全独立監査とは区別する。

m3のYに含まれる三平方源T3は固定as4-moduli.tex6165–6515の全AS証明を選択読取。RZ3対角六点(0,0,0),(1,1,1),(3,3,3),(0,1,2),(0,0,1),(-2,-2,-2)のSchur上界は76、軌道61。全1点の対向核二次元束は共通核を持ち恒等的に特異であり、既知Walsh階数14正常形へ単純比較できない。他点のopp16は成分分離を意味しない。これらは探索結果でY所属の証明ではない。


### 全混合階数四のindexed被覆
同じ固定as4-moduli.tex（blob20ab871c28532d2cc0c2bba63bdf557d78eed6f0）から1391–1512、1539–1610、2496–2580、9491–9580、9989–10108を選択読取。Z∞の全twist表示とSklyanin係数全射、Zaxの既約源、CBII定義源と全境界包含を採用した。QH3の四通常閉包の全λ AS入力を採用。全indexed像のC65包含は末尾のJordan橋で確認した。8984行はZaxではなく別のトーラス成分であり、Zaxの入口を9555行へ訂正した。

Zaxの比較点は固定MODULI_MIXED_FOUR_CLOSURE冒頭のN22、(A,B,S,T,L,xi)=(2/5,3/7,-1,-2/3,11,i)。元の六関係から全480交叉式の最高核を回収し、外部JSONにopposite_diagonal=[-1,1,-1,1],cyclotomic_order=4,root_symbol=i,nakayama_exponents=[2,2,2,2]を付けてverify_external_opposite_symmetry.pyへ渡す。全256恒等式と階数(6,6,8)をQQ(i)で確認。分母の単元性を確かめて97,i→22へ還元しverify_external_finite_window.py --ranks-onlyへ渡すとSchur階数181・affT<=75・orbit61。既知B所属の下界75と合わせて初めて局所正則性・一意性を得る。L=0の同じ係数はaffT<=76、opp6で一意性を与えない。

CBIIは全域z(z⁴−1)≠0、f,g任意、r=(z+1/z)/2,lambda=(z−1/z)/2を使う。外部の六関係Rと、R^T C Rが最高となる対称Gram Cをverify_external_character_gram.pyへ渡す。parameters=[z,f,g],unit_polynomials=[z,z**4-1],pivot_columns=[11,1,13,9,12,8],cyclotomic_order=4,twist_exponents=[0,2,1,3],top_character_exponent=2。Cは六関係の積に対する全巡回方程式とabcd係数1で一意に回収できる。全隣接rank6を保証する単元二行列式、全256巡回式、40支持の最高指標-1を検算。全f,gの零値を除かない。全次数ASは固定源入力、全AS境界は正則な最高直線と有限和の閉性から別途証明する。非公開の関係表・最高係数は保存しない。

次手の固定入力も選択取得した。MODULI_MIXED_FIVE_EVEN_WEYL.tex（blobd5d68d4fa61ad34bc12a1400fe85125ad4a423b3）は全文読取、全七係数一般化Weyl閉包とJordan補面包含を採用。MODULI_MIXED_FIVE_EVEN_ZERO_SELF.tex（blobb051f21aae393b21b9c70468f169aa28ee1e464e）とMODULI_MIXED_FIVE_XP_CLOSURE.tex（blob364372e9716cb9cc0b336da4adadada62e54517e）も全文読取。全零自己対合三行、純補面二閉包、量子空間上の全Ore表示とJordan境界包含を次手の入力とする。固定QH3のη=(1+i)/sqrt(2),λ=0,1から回収した最高はdiag(1,-1,1,i)の指標+1であり、CY帰着の証明ではない。


### 混合階数五の二つの全carrier像
固定MODULI_MIXED_FIVE_XP_CLOSURE（blob364372e9716cb9cc0b336da4adadada62e54517e）とEVEN_WEYL（blobd5d68d4fa61ad34bc12a1400fe85125ad4a423b3）の全通常carrier・全twist閉包を採用し、全Zxp→Qと全Z5Weyl→C-を新たに証明した。元の混合階数五ではWdiag,WWeylおよび既述Jordan境界を含む。

Zxpの再現では固定六関係の文字順x,w,q,pでd=-1/(ell³*v*eta⁴)を代入し、外部JSONのparameters=[ell,v,eta,f,h]とrelationsをverify_external_ore_carrier_twist.pyへ渡す。全域ell*v*eta≠0、f,h任意。H=diag(1,ell*eta,-1,1/(ell*eta))、公開順序(q,w,p,x)の係数alpha=-1/(ell*v*eta),beta=1/eta,C=(ell*eta*f,0,-ell*eta*h)を全六行で比較し、行変換行列式が単元であることを検証した。四乗根被覆は元の全非零dに全射である。別途scalar-minus切断d=-ell/vの全四係数Gramでも、qの符号の最高指標-1と全隣接rank6を確認したが、Q所属の証明にはより強い実比較を用いる。

Weyl源は固定七係数表示のdetT=i切断。Tを対角化しFの両平方を1に規格化するとT=diag(a,i/a),F=[[1,b],[b,1]]となる。外部六関係から対称Gramを全巡回式・abcd係数1で回収し、verify_external_character_gram.pyへparameters=[a,b],units=[a,b,b²-1],pivot_columns=[2,3,6,7,1,4],twist_exponents=[1,-1,0,0],top_character_exponent=0を渡す。全60支持・全256巡回式・単元六次行列式を確認。次に元の最高をverify_external_opposite_symmetry.pyへ渡し、cyclotomic_order=8,root_symbol=zeta8,nakayama_exponents=[4,4,4,4],klein_cocycle=true,opposite_diagonal=[1,1,1,1],units=[a,b]を指定する。slot_bases[j]=B^(-1)H^(-j)、H=diag(eta,eta^-1,1,1),B=diag([[1,1],[1,-1]],[[1,1],[a/eta,-a/eta]]、eta=zeta8。原最高から四基底の正則性・単元行列式、全総文字1、全対向恒等式、四色階数1122と隣接/対向6,6,8を直接確認した。新しいslot_bases分岐と既存N22の定数基底分岐の双方を実行した。中間ASを有限検査から推論せず、全源ASと全閉包は固定入力で扱う。

残余の観測：WoppのEVEN_ZERO_SELF第三行(ξ,y0,α,β)=(3,1,1,2)はQ上のAS点でopp12,affT<=63,orbit60。QH3のη=(1+i)/sqrt2,λ=0,1はQ(i,sqrt2)上で全最高回収を行い、良97,i22,sqrt2→14でopp10/12,affT<=66,orbit61。Wopp全Q所属とQH3全C65所属は後述の肯定的比較で確認した。

次手の固定取得：MODULI_MIXED_FIVE_TWO_SQUARES_CLOSURE.tex（blobdb1f436fc5f9c68e9a3dbe488ceb14c82c06c678）の1–221行を読み、全二平方境界、Z5balの認証点(2,4,3,5)、全balanced閉包とJordan衝突の入口を確認。末尾の衝突証明は未読。SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_RATIONAL_BASE.tex（blob6848ca0d9708ceea8078d71a4bff944d98653ec3）は全文読取。code/verify_moduli_mixed_five_two_squares_closure.py（blob88fb0826c7c2de4dcb1bf3b7ea84de2e11d762ac）はimportsとverify_three_eigenvaluesだけを読んだ。MODULI_MIXED_FIVE_THREE_ENTRY.tex（blob73cd558d4898679d78e22d06814b65f2b20f34ea）は取得のみ。既存固定MODULI_SIGNED_FOUR_ODD（blobb6573fb1b0a3525129be0cc8061b24c4a92938ca）も全証明を再読し、有限射影群の仮定を正次元群へ無条件に使わないことを確認した。


### 混合階数五の反対型・非対角補正・純補面の全像
固定MODULI_MIXED_FIVE_EVEN_ZERO_SELF.tex（blobb051f21aae393b21b9c70468f169aa28ee1e464e）の全証明を読み、全AS域、三つの自己対合零閉包、Z5oppの通常torus-twist閉包、純補面Z5Pの既約性と全境界包含を採用した。新規比較は原稿の三定理SCALAR-MINUS-FIVE-OPPOSITE-ORE-IMAGE / OFF-CY-IMAGE / PURE-REVERSIBLE-IMAGEである。外部AS性・被覆と内部の全係数恒等式を区別する。

反対型の再現：同原典第三行の六関係を文字x,y,p,qで取り、d=rho²,T12=A,T21=-rho²/Aを代入する。parameters=[rho,A,f,h]とrelationsをverify_external_opposite_carrier_ore.pyへ渡す。rho*Aだけを反転した有理係数環で、原稿の四周期S_jと共通B、公開順序(u,X,Y,t)への置換による全四辺の行空間一致と単元行変換を確認。f,hの零値を含む。最高の個別標本や接次元による所属判定ではない。

他二族は固定code/verify_moduli_mixed_five_even_zero_self.py（blob4f63be4cc68d27f88dd9067aaad761817bbc837b）を全文読取り、chart('off')とchart('pure opposite')の六列を使う。Jの定義だけをcode/verify_scalar_minus_zero_rank_five_complement_pure.py（blobd5ca3020ff61920664e08eba63e8cfa37f9f730f、冒頭55行）とcode/verify_scalar_minus_one_odd_three_eigenvalues.py（blobff0cd3ab6b67489891b8431596711355dd836370、冒頭35行）から取得。係数表自体は本repoへ保存しない。

各六列を転置してRとし、Cを対称6x6の21変数として全256巡回式を解く。一意のGram直線を最初の非零最高係数1で規格化する。verify_external_character_gram.pyへoffはparameters=[r,y,z,alpha,beta],units=[r-1,r-I,r+I],pivot_columns=[1,2,3,6,7,11],order4,weights[0,2,1,3],character2を渡す。全36支持と単元階数6を確認。pure oppositeはparameters=[y,z,alpha,beta],units=[1],同pivot、恒等weightsで全40支持の巡回Gramを確認した。次にpureの最高をverify_external_opposite_symmetry.pyへ、order4,root_symbol=zeta,nakayama_exponents=[2,2,2,2],opposite_diagonal=[-1,-1,1,1],units=[]で渡し、全256対向等式と一般階数6,6,8を確認。全四母数は多項式で、非定数の除算・行列式除外を要しない。offのCY比較に除外した源のAS値や純補面の基底正規化境界は、固定既約源と最高直線の閉逆像で全て含める。

### 残る釣り合い型の固定AS点と再開入力
Z5balの認証点(R,V,H,U)=(2,4,3,5)は固定TWO_SQUARES_CLOSUREの全次数入力を採用。以下のcodeは同じ固定commitの読み取りだけで用いた：RATIONAL_BASEと同名code（blob43b6e73a5cd05d67539c68aed49e6d36efb0101a、全文）、BALANCED_CONICSと同名code（blob465d6600e1d5bcf871524915a490a3f06a2392dc、全文）、BALANCED_REGULARと同名code（blobd1f89f6ff987af7397f68ceb757b0fafefe21417、1–95行）。全てcode/verify_scalar_minus_zero_rank_five_four_both_balanced_から始まる.pyである。coefficients(2,4,3,5)からgeneral()の七係数を復元し、native_tensorを用いる。

native_tensorはcode/verify_scalar_minus_zero_rank_five_complement_rank_one.py（blob456f44f13122f391b1a7baf7d5bbe77a3813feed、全文）。off行列はcode/verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive.py（blob12ab6b4c4c9ef2131b55380b22e2e8e12e29360b、全文）。cross・Gram変数順と交代符号はcode/verify_scalar_minus_zero_rank_five_complement_jordan_final.py（blobdfa053282a49b4fe5a4f8e26531409bfc3da52cc、冒頭60行）、code/verify_scalar_minus_one_odd_remaining_rank_five.py（blob816c2f6f18296d148da9ca1d5459836e6f7ff7e3、冒頭60行）。固定MODULI_MIXED_FIVE_THREE_ENTRY.tex（blob73cd558d4898679d78e22d06814b65f2b20f34ea）は1–140行の三支持・二支持の肯定的包含を読取。残りは未読。

回収した有理16x16最高は巡回、階数6で、その六列から全480交叉式の一次元核を再計算し元最高と比例一致した。verify_external_finite_window.py --ranks-onlyへの良97還元で隣接6,6、opp16、affT<=76、orbit61を得た。この接上界単独では滑らかさ・成分所属を与えないが、下記の全有限台検査で唯一75次元成分を認証した。二回転表示の差H=M-P02Mを二つの外積空間で読み、Klein対合Jに対してH^t J^-1 HはJの倍でないことをQ上で確認した。今の二移動を直接体積整列する方法の障害であり、別の二移動や30節点四次三様体型への所属を否定しない。QH3の中山-Iは既知零補正C65点の全graded fiberの四スペクトルにないため、同一点への直接同型も次手から除いた。


### 三重負第一成分とJordan四閉包の全65次元像
固定commitは57f6b7e615d4b97135d688f11752f98841d9eb6f。papers/as4-moduli.tex（blob20ab871c28532d2cc0c2bba63bdf557d78eed6f0）の2496–2580行(NJ), thm:moduli-qh3-four-components と10545–10670行prop:moduli-five-boundariesを再読。四根の全AS入力、通常閉包の既約性、D1–D4の全係数境界包含を採用した。research/proofs/SEMISIMPLE_DIRECT336_QUARTIC_HYPERPLANE_MODELS.tex（blob7d88b411c26125ed85b4b4a98bb531f60354bbcb）の全85行を再読してQH2第一・第三行の許容域を確認。SEMISIMPLE_DIRECT337_NEGATIVE_HYPERPLANE_COMPLETE.tex（blob099ee2c7babb2f89787f903700bb7ffcc6c600ad）の1–105行の全次数AS証明を再確認した。残部は既読の固定採用入力であり今回の再監査ではない。

新規の優越性逆変換と閉包証明はthm:negative-hyperplane-first-sixty-five-imageを正本とする。固定D3のm=-sqrt2から全AM!=0のQH2第一行へ達する逆変換は、非零平方根u²=2M/(mA)を選ぶだけで、1-au²=-r²u²は自動的に非零である。源のAS条件やD1–D4そのものを新規結果とはしない。

再現：外部(NJ)にλ=0,η=zetaを代入して六行relationsを用意する。verify_relation_symmetrizer.py --twistへcyclotomic_order=8,root_symbol=zeta,automorphism=diag(1,zeta²,-1,zeta^-1),common_basis=diag(1,1,1,zeta²)、外部QH2第三行h=-1,a=d=ell=0,m=1のtarget_relationsを与える。全通常自己同型式と両行包含がQ[zeta]/(zeta^4+1)でPASS、三つの列チャートは[0,1,2,3,6,7]。この恒等式は四つの根を一度に扱う。

同じrelationsからverify_external_eighth_images.pyへmode=recovered_support_twist,cyclotomic_order=8,root_symbol=zeta,nakayama_exponents=[4,4,4,4],twist_exponents=[0,2,4,7],top_character_exponent=0,expected_nakayama_exponents=[4,4,4,0],prime=97,root_residue=64を渡す。全480交叉式の一次元核、全四隣接階数6、全256回転式、全33支持の指標1、良還元自体を正確に確認。二隣接Schur微分階数190、affT<=66、orbit>=61、opp>=10を得る。正のC65所属と錐次元66を先に証明してから滑らかさと唯一成分を結論する。全AS境界へは最高直線の閉逆像で延長する。自己同型Hが非零λで保たれるとは主張しない。係数表・最高係数は非公開一時入力に置き、本repoには保存しない。


### Yの全Walsh像と釣り合い型の一意75次元成分
同じ固定as4-moduli.texの4240–4253行thm:moduli-semisimple-zero-component、6180–6190行prop:moduli-three-square-boundary、6341–6412と6478–6510行prop:moduli-singular-rank-zero-in-yのRZ3,RZ10–RZ12を再確認した。三平方全AS入力とT3⊂Y、Yの既約性・通常同型商次元6を採用する。既読の全証明を再び全監査したとはしない。RZ10の(a0,a1,a2)=(0,1,2)ではdetG=-5、b=(1,2,3)で、固定可逆比較から全次数ASが従う。

Y再現：RZ10の六関係を文字(x0,x1,x2,v)で取り、verify_external_eighth_images.pyのmode=half_period_orthogonal_frameへ、weights=[1,1/2,1/3,-5/6]とslot_bases=[I,D,I,D],D=diag(1,1,1,-1)を渡す。全480最高回収、全256係数の公開q=I四直線枠との倍率2の一致がPASS。原典の係数表・最高テンソル自体は転載しない。

Yと釣り合い型の両方について、同じcheckerのmode=recovered_support_twistへrelations、cyclotomic_order=4,root_symbol=zeta,nakayama_exponents=[2,2,2,2],twist_exponents=[0,0,0,0],top_character_exponent=0,expected_nakayama_exponents=[2,2,2,2],prime=97,root_residue=22,finite_points=trueを渡す。回収した最高そのものを良還元し、全四隣接階数6、対向16、affT<=76、orbit>=61と全四点射影層の有限性を確認。最高支持はYで63、釣り合い型で162。台の有限性と既知の有限窓次元定理を合わせて滑らかさ・唯一成分を証明し、AS性を有限計算から推論していない。Yの非空層のGB次数は(4,3,4,4,3,3,4,5),(2,2,3),(2)、釣り合い型は(16,16,17),(1,1),(2)、両方最終層は空。

釣り合い型の固定入力は既出MODULI_MIXED_FIVE_TWO_SQUARES_CLOSURE.texの105–138行thm:moduli-mixed-five-balanced-componentで再確認した。全次数AS判定と点(2,4,3,5)の非零三因子、既約性、一般Aut=Gm、通常同型商次元4を採用。全AS閉包は一意C5balに入るが、WalshまたはCPとの同定は残る。一般の全gradedファイバー一類と像次元64は有限四位置群・固定全Autの比較から従う。

### 四固定点の共通差行列と次の縮約
verify_four_fixed_difference.pyは外部入力なしで48次元線型枠を生成し、差K=M-P02Mの全256恒等式と六係数、三相補ブロックを検算する。全h非零で、三積x,y,zの一致型がrankK=12,10,6を正確に定める。rank10かつ合わせた関係階数11の共通核正規化は原稿prop:four-fixed-difference-trichotomyの線型代数証明による。

釣り合い型の元の六関係から、交代射影核がpqであること、対角点がx,y軸だけであることをQ上で計算した。p,q上の対の式はyz=-353/452,y+z=0、従って二対は(p+cq,p-cq)とその逆、c²=353/452である。元座標列をP_even=(x,y,p+cq,p-cq)、P_odd=(x,y,p-cq,p+cq)とし、最高へ(P_even^t,P_odd^t,P_even^t,P_odd^t)を作用させると四固定点枠となる。良97ではc=2を選べる。CPの既存P+_(2,3)と両点で、全48枠のSchur接核14、二周期136枠の接核38、rankK10、合わせた関係階数11を確認した。これらの一致から同一成分とは結論していない。

四固定点の有限jet探索は、次の全局所恒等式へ置き換えた。共通可逆六ブロックDで両rank6式をSchur消去すると(detC-detF)(detC+detF)=0。負向きの直交変換FC^-1は六次で固有値1を持つので差階数<=10。Pの滑らかな枠14次元局所環でd(detC-detF)非零を確認し、Cが特異な基点を含め負の向きを証明した。両基点で残り二つのh積の差が単元なので、同じ二積の等式とrank10が全局所変形で保たれる。これは二基点の大域成分同定ではない。

再現：verify_external_four_fixed_orientation.pyへ既存の外部最高256係数を渡す。P+_(2,3)は元の四固定点枠、extensions=[I],root_residues={I:22},prime=97。釣り合い型は前記P_even/P_oddの転置をslot_basesに渡し、extensions=[sqrt(39889)],root_residues={sqrt(39889):64},prime=97、c=sqrt(39889)/226とする。正確な二rank6・Schur式・detC+detF=0を確認。良97で(detD,detC,detF)はPが(62,0,0)、釣り合い型が(2,74,23)。全48枠Jacobi階数34、差の行列式微分を付けると35、和なら34。三相補差ブロックのdetは(0,50,50),(0,27,27)。元の係数表と最高は転載しない。

次の計算縮約：h=(theta,1,1,1,1,theta)と共通核01+10+23+32を48枠へ課すとtheta以外30自由係数となる。A=(01,02,03,10,20,30),B=(12,13,21,23,31,32)を取り、M_AA=Dを二つの対称3x3行列とする。L=(M-N)_ABはthetaだけで決まり、残る第二Schur式はCt D^-1 L+Lt D^-1 C=Lt D^-1 LというCの線型式である。Dの12係数を独立化するとCの12未知係数が残り、一般数値で係数階数12・増大13だった。Dの適合条件、M_BBの零パターンと第一Schur式を理論的に解くのが次手。これはまだ既約性の証明ではない。位数4XやRP2の残余へ路線変更する場合も、負向きの構造定理を再計算しない。


### 公開Walshの四固定点正則接点と残る接続
verify_four_fixed_walsh_anchor.pyは外部入力なし。色1,2,3の公開mの三行(4i/3,-4/3,0),(0,-1,1),(4i/3,5/3,1)と四対角倍率から有理最高を作る。符号付き平方Nは原稿thm:four-fixed-walsh-anchorの明示行列でrank2、全行列和0、三行三列非零。既存thm:walsh-normal-quadricsの全点AS判定を証明まで再読し適用した。有限検算からAS性を結論していない。

同checkerは全256通常正巡回fold、h=(2,1,1,1,1,2)、二切断rank6、共通rank11、良97で対向16・全接上界76・軌道61を検証する。全四点射影層の有限性、全十六固定点対の射影層、四固定点の正確な局所商次元(1,1,1)、正負二回転接上界38/38も確認。Walsh所属・AS性・有限窓下界を先に使って滑らかさと枠14を得た。指定局所商は7次元、trace4。二周期指定を忘れた全固定軌跡の新しい既約成分数は主張しない。C5bal/CPの枠14枝との既約性・明示的変形が残る。

釣り合い型R=1衝突の既試行を区別しておく。固定有理チャート(R,V,H,U)で(1+s²,4,3,5)、全位置diag(s,s,1,1)と最高のs^-2倍の極限は、全係数正則だが対向rank6・良97接上界94へ落ちた。(1+s,4,s,2+5s)の無基底変更極限も全係数正則、対向rank6・接上界82である。どちらもrank6最高だがAS性・一意成分は未主張で、Walshへの滑らかな接続には使っていない。再現は同固定RATIONAL_BASEのnative_tensor全係数から一変数Q(s)の正確な付値を取り、verify_external_finite_window.pyのranks-onlyへ良97還元を渡す。大きなSympy未約分式は不要で、既存flint_rational_functionの一変数体で計算できる。RP2は上記の共鳴閉包法で解決済みで、次は二対二正次元群と三重符号残余である。

### 二対二符号の二奇関係全域
固定commitは上記57f6b7e。research/proofs/以下のDIRECT332（SEMISIMPLE_DIRECT332_ONE_PURE_ODD_TWO_EMPTY, blob fa8aa4b8fd6c0fa8e4da223ceb21bb70ccd65dfb）、DIRECT339（SEMISIMPLE_DIRECT339_SEPARATED_MIXED_FULL_PLANES, a3123f804b5484ef796d55e421518a74196097b7）、DIRECT340（SEMISIMPLE_DIRECT340_SEPARATED_MIXED_COMPLETE, 84c7d104744bf1cf23b0e2871551d283322afd89）、DIRECT346（SEMISIMPLE_DIRECT346_TANGENT_DROP, ac811741d2da432d8ec3f80402a1ea32a69d5321）、DIRECT347（SEMISIMPLE_DIRECT347_SPARSE_SECANTS, 4b10d574395ff06aafa20bd10535aa865b9aa674）、DIRECT348（SEMISIMPLE_DIRECT348_DIAGONAL_SECANT_FILTRATION, f96144987b8bce3c9ed727b93ca6b4917d999305）、DIRECT349（SEMISIMPLE_DIRECT349_TANGENT_FILTRATION, 4a06b0cf01f7f48ec05b44a0452a4afd4742eebb）の全文を読んだ。全係数のAS判定・分離三対象・Segre鉛筆の尽性を採用し、全付属検算器の独立再実行とはしない。

再現：DIRECT339の(k,a,d,c)=(i,0,0,sqrt(-2))の六関係とその480交叉の最高256係数を外部JSONへ置く。verify_external_opposite_symmetry.pyにrelations,tensor,cyclotomic_order=8,root_symbol=a,nakayama_exponents=[0,0,4,4],klein_cocycle=trueを渡す。i=a²,sqrt(-2)=a+a³、slot_basesは主稿prop:signed-separated-two-negativeの四行列、opposite_diagonal=[1,-1,a²,-a²]。全480式と核次元1、巡回・両反対位置交換の全256係数、色階数2211、隣接6と逆捻り対向6が正確にPASS。aを-aへ替える共役で他方も覆う。元最高を97のi=22,sqrt2=14へ良還元しverify_external_finite_window.py --ranks-onlyへ渡すと対向12、接上界65、軌道下界59。ASは原典のKoszulフィルトレーションから、所属は疎な全台を含むKlein既約性から先に得るため、有限計算だけでASや所属を推定しない。係数表・最高自体は転載しない。

次の四奇関係用にDIRECT330_BALANCED_INVOLUTION22（c044442fe516f8657a2e376f030e229c9a28c435）、DIRECT331_ONE_PURE_INVOLUTION22（8c69274bd4d50cacdf07f59b50a2badf3a8fe99b）、DIRECT341_ONE_COMPLEMENT_TWO_PLANES（70deee6fc130500c9da8787fd37d4ea6ff13f7b2）、DIRECT343_PURE_SQUARE_PENCIL（9f3da4f80860e4d019bbc16a15f909485ab1f186）、DIRECT344_BOTH_PURE_NONDEGENERATE_FACTOR（d3739990932438c2c43b6d4bd68038e505fc1772）も全文読取。各ファイル名にはSEMISIMPLE_を付け末尾.tex、同固定research/proofs/下。これらの全係数AS性と尽性を新三結果の外部入力として採用する。全付属コードの独立再実行ではない。独立一平面トーラスは行列式1なので最高指標も1で、四乗によりCY/負型へ帰着する。BI1/OP1のJordan境界と特異対称形式は代数的AS変形で低位像閉包へ含めた。四奇関係の残余はOC1反射型である。

新しい構造的変形の再現：主稿のQ_s=diag(-s,1),S_s=Q_s+lambda J、N_s=JS_sまたはJS_s^tに対し、N_s^t Q_s N_s=det(N_s)Q_sをQ[s,lambda]で展開照合した。B=(u,sv;v,u)についてB Q_s B^t=(u²-sv²)Q_s、BJB^t=(u²-sv²)J、detB=u²-sv²も同じ多項式環で確認。ノルム1部分が非退化sで必要なトーラスを与える。行列式差の保持は他側の可逆形式を倍率rで変え、端点r=1の平方根を有限エタール曲線で選ぶ代数的証明による。局所微分だけで族の存在を推測していない。両内部関係対称のb=-1源はuv-zw=d!=0の既約性と自由な純追加から、有限群の稠密開のSI4閉包包含を全点へ延ばした。

OC1反射残余の再現は同固定DIRECT341のOC1/OC2でK=I,W=diag(1,-1)、Lを跡零対称行列の対角係数l・非対角係数mで取り、OC1からbetaを決める。原典の六関係から全480最高交叉の核を正確に回収し、verify_external_finite_window.py --ranks-onlyへ97還元を渡す。(l,m)=(1,2),(1,0),(0,1),(0,0)の接上界は65,65,65,66、軌道下界60,60,59,58、対向階数下界14,12,14,12。AS性は外部Ore証明による。これらは探索値であり、二捩れ点付き楕円四次型所属や滑らかさは未証明。必要な四位置変形が見つからなければ三重符号残余へ進み、この同じ探索を繰り返さない。

### 三重負第二源と正三重の純反転八点
同固定commitのDIRECT336_QUARTIC_HYPERPLANE_MODELS（blob7d88b411c26125ed85b4b4a98bb531f60354bbcb）とDIRECT338_POSITIVE_HYPERPLANE_COMPLETE（17674d607642219cd4d855ee8177c776f52bc7d2）は全文再読。DIRECT337_NEGATIVE_HYPERPLANE_COMPLETE（099ee2c7babb2f89787f903700bb7ffcc6c600ad）は1–110行を再読し、QH2第二行の全次数Ore自由合併・正規正則列・Koszul証明を採用した。各ファイルはSEMISIMPLE_接頭辞と.texを付ける。papers/as4-moduli.tex（20ab871c28532d2cc0c2bba63bdf557d78eed6f0）の10443–10554行でMQ1/MQ2の規約とprop:moduli-negative-triple-componentsの第二源既約性を確認。MODULI_TRIPLE_SIGNED_FINITE（91ae04c24abfa25d49c12e1583dbf53b55e631c0）の負孤立型全係数のQ2閉包包含も全文再読。全付属コードの独立再実行とはしない。

Q2再現：原典QH2第二行のh=i,ell=0、任意m!=0,dの六関係をrelations、第一行の(h,a,m,d,ell)=(-i,0,-im,d,0)をtarget_relationsにする。verify_relation_symmetrizer.py --gaugeへsymbols=[m,d],unit_polynomials=[m],extensions=[I,sqrt(2)],minor_columns=[0,1,3,5,6,7]を渡す。generator_changesは主稿の二周期対角Gを四位置まで反復する。全四辺の行列式は-m²、全域の一致PASS。m1,d2,ell0では六関係から全480最高核一次元を回収し、i=22の97還元で隣接6・対向10・Schur190・軌道61。対向10は数体でも正確に確認。正のC65所属と下界66を先に得て滑らかさ・一意成分を証明し、源の全AS閉包へ延ばす。

PH1再現：gammaを原始八乗根としてp=gamma²,h=gamma^-1,zeta=epsilon gamma²、epsilon=±1を固定表へ入れる。verify_external_eighth_images.pyのmode=recovered_support_twistへrelations,cyclotomic_order=8,root_symbol=a,nakayama_exponents=[0,0,0,4],twist_exponents=[4,6,0,1],top_character_exponent=4,expected_nakayama_exponents=[4,4,4,4]を渡す。両符号で全480核一次元、全256巡回、全四隣接6、非零33語の指標gamma4がPASS。四円分共役が全八点を覆う。prime=97,root_residue=64の追加探索では対向8/6・接上界77/76であり、これらだけで特定成分や滑らかさを主張しない。係数表・最高JSONは外部一時入力だけに置く。

追加の正負剛性二軌道（同MODULI_TRIPLE_SIGNED_FINITE冒頭）の最高も全480核から回収した。良97で双方とも対向下界10・接上界66・軌道下界61だが、肯定的成分所属は未証明。固定対角基底で位数8の通常twistだけを調べた範囲にはスカラー/二対二符号への帰着はなかった。別の四位置基底や成分内変形を排除する結果ではない。

### 三重負四次全表示の接続とPH1反転像
固定DIRECT336/337とas4-moduliの同既約性命題を継続採用。Q4,h=iの(m,a)=(1,0)からQH2第三行の(h,m,a,d,ell)=(-1,1,0,0,0)へ、主稿thm:negative-hyperplane-fourth-sixty-five-imageの四対角基底が全四辺を移す。verify_relation_symmetrizer.py --gaugeへ外部六関係・比較先六関係・四generator_changes、minor_columns=[0,1,3,5,6,7]を渡す。係数はQ(i)の定数なのでsymbolsに未使用の一変数を置きunit_polynomials=[]とする。全行列式-iでPASS。全480最高回収、良97のSchur190・軌道61・対向下界10。既知C65包含と下界66から一意成分を得て両hの全源AS閉包へ延ばした。

Q5全域の再現：p=a²,h=a、aは原始八乗根、原典QH2第五行の任意m!=0,dを用いる。最高のw_zzzz=1で正規化し、六点(1,0),(-1,0),(2,0),(1,1),(-1,1),(1,2)の全480核から1,m,d,m²,md,d²の候補を補間する。次数上界を未証明で仮定するのではなく、候補に全係数で巡回と全480所属式を検証し、固定AS入力の最高一次元性から真の最高と一致させる。verify_external_opposite_symmetry.pyへrelations,tensor,parameters=[m,d],unit_polynomials=[m],cyclotomic_order=8,root_symbol=a,nakayama_exponents=[4,4,4,0],opposite_diagonal=[1,-1,1,a²],relation_membership_only=trueを渡す。全480所属・全256二交換・定数非零係数・全係数の正則性がPASS。一般隣接6,6・対向8だが、特殊階数とASは別の源入力。全四根は円分共役で覆う。二母数有理関数体で36Gram変数を直接消去する方法は式が増大するため中止し、この短い候補生成と全恒等式確認へ置き換えた。

PH1八根にもopposite_diagonal=[1,-1,1,-a²]を使う。前節の二符号入力に元最高を加えて同checkerへ渡すと、全480核一次元、全256反対位置式、対向階数8/6がPASS。従って八点全てのB所属が得られる。低い対向階数と有限点台から75次元成分を推論していない。Q5のd0点も対向6で有限点台を持つが、既存の有限窓75次元判定は対向>10を要求し適用外である。Q5のB所属は全母数の実対称化で証明した。

### 正三源の全像と三次境界の接続
固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fを継続使用。DIRECT333_FILTERED_BINARY_HYPERPLANES（blobaf718b9011bc0dd0167c563eed81ae6fe8260131）、DIRECT334_CUBIC_NORMAL_HYPERPLANES（blob565a8f8dd5e967fffb1e39d962f2c2c9eac5c96a）、DIRECT335_CUBIC_NONNORMAL_HYPERPLANES（blob09036ddd227fe706b605dd1970efbe53925ac982）の全文を確認。FH1の全補正行、CH1/CH2とCN1の尽性・全係数AS性を採用する。固定as4-moduli（blob20ab871c28532d2cc0c2bba63bdf557d78eed6f0）の10381–10440行のMC/MNとprop:moduli-positive-triple-components、MODULI_TRIPLE_SIGNED_FINITE（blob91ae04c24abfa25d49c12e1583dbf53b55e631c0）の全文を選択再確認。DIRECT329（blob80900582ef7c4c5a3bf5f9e399346e544e68cb51）は全文を再確認したが既存のBell全像定理を使い、元の比較計算を再実行していない。

主稿thm:positive-triple-three-sixty-five-imageの再現：MCのh=±1、(a,b,c;d0,d1,d2)=(0,0,1;0,0,0)を外部六関係入力とする。verify_relation_symmetrizer.py --twistへautomorphism=diag(-1,-1,1,alpha²)、common_basis=diag(1,1,1,alpha^-1)、cyclotomic_order=8,root_symbol=alpha,symbols=[],unit_parameters=[]を指定する。target_relationsはCH2の(epsilon,delta,hprime,a,b,c,D)=(-1,1,h alpha²,0,0,-1,0)。三つの列チャート[1,2,3,5,6,7]で両hともPASS。全480最高核をQ上で回収して辞書式最初の非零係数を1とし、prime97のverify_external_finite_window.py --ranks-onlyで隣接6,6・対向下界10・接上界66・軌道下界60。非公開係数表や最高テンソルは本repoに転記しない。全次数AS性と境界包含は固定入力であり、今回の新しい部分は正の所属と一意接点からの全源像への延長である。

Nは既存の正CN零補正表示を通常倍率でN(0,0)へ移せるため、既存の滑らかさ定理から全源AS閉包がC65に入る。C_hも固定の負CH交代行→Q4包含と既存Q4全像定理を通りC65へ接続。三次全域の両符号はCH/CNの全分岐と固定五境界包含で尽くす。FH1の正h=±1全行は固定の明示的通常変形でC_hへ入り、有限射影群の仮定をこの全係数包含へ追加しない。

### 三重符号二終端の全像と追加剛性表示の同型
固定333–338と既存終端還元を継続採用する。FH1の追加座標全八行をC65へ含め、補正なしの残りは既存BA1→Bell全像を使う。負四次、正PH1、全三次と合わせ、二終端の全像がM∪C65∪Bに入る。全終端還元数34/38と全indexed被覆を区別する。

一係数行の再現ではFH1正h=i、三次補正0、四次AB座標非零を一に規格化する。verify_relation_symmetrizer.py --twistにH=diag(i,-i,1,1)を与えると正h=-1・残存二次補正iへ移る。六関係全三チャート[1,2,3,4,6,7]でPASS。もう一つはH=diag(alpha,alpha^-1,1,1),alpha^4=-1の後に共通基底でz,tを交換し、負h'=i alpha・補正-alphaへ移す。Q(zeta8)の四共役が負の四根を尽くす。FH1指標ABの非零軌道は一つで、零値は全点ASのアフィン直線の閉包で含める。負h=1の二座標にはH=diag(-1,-1,1,1)を用い、負h=-1・三次補正0・四次二座標の同時反転へ移す。これは全二座標での恒等式で、追加負剛性代表の六関係チャート[0,1,2,3,6,7]でもPASS。

追加正負剛性表示は固定MODULI_TRIPLE_SIGNED_FINITEの最初の二行を外部入力する。verify_external_bell_monomial.pyにrelations=正側六行,target_relations=負側六行,symbols=[],unit_parameters=[],permutations=[id,(01),id,(01)]を渡す。両480核一次元、32支持、Smith非零対角1が10個・2が3個、19零行の全乗法恒等式を確認。diagonal_base=(1+I)/sqrt(2),tensor_scalar=I,diagonal_exponents=[[4,6,5,0],[6,4,3,0],[0,2,5,0],[2,0,3,0]]で明示全256式もPASS。両最高は辞書式最初の非零係数を1とする。良97のSchur190と既知C65の下界66から共通点の滑らかさと一意性を得る。非公開源表や最高係数は保存しない。旧Bellモードの回帰はFH1正h=iの補正零、bell_parameter=I、置換[id,id,(01),(01)]で全480・24支持・Smith1が10個と2が1個を再確認した。

ここで通常同型の源成分・剛性表示をindexed成分へそのまま移していない。FH1正孤立の非零A²軌道は追加正剛性点で、零値も全AS直線の閉包としてC65に入る。負孤立型は既存Q2への全係数包含、正h=±1と負h=-1は既存C_h/Q1への全係数包含を用いる。DIRECT337/338の分岐は全点を尽くし、有限射影群の条件を加えていない。現在の終端数と残余はSTATEと課題カードに一元化する。

### OC1反射型の全負像と二対二符号終端
固定DIRECT341_ONE_COMPLEMENT_TWO_PLANES（blob70deee6fc130500c9da8787fd37d4ea6ff13f7b2）を全文再確認。OC1/OC2の全係数Ore AS証明、通常合同と反射型の正規化を採用した。対称K=I、detW=-1は直交共役によりW=diag(1,-1)、L=[[l,m],[m,-l]],beta=m,(l,m)nonzero。源は穿孔アフィン二空間で既約。直接の次数付き成分数をindexed側へ移していない。

(l,m)=(0,1)の六関係をOC2の四混合列像と二偶行から作り、全480最高交叉の一次元核をQ上で回収する。verify_external_opposite_symmetry.pyへrelations,tensor,nakayama_exponents=[0,0,2,2],cyclotomic_order=4,root_symbol=a,parameters=[],unit_polynomials=[],klein_cocycle=trueを渡す。Pは文字q→q XOR2の置換行列とし、slot_bases=[I,P,I,P]、opposite_diagonal=[1,-1,1,-1]を使う。全480所属・核次元1・全256巡回式と二反対位置式、総文字1、色階数2211、捻り後の隣接6,6・対向6でPASS。置換なしでは1122なので、本文では既存klein-bisymmetric-irreducible定理にそのまま適用できる2211規約へ移した。元の最高をprime97でverify_external_finite_window.py --ranks-onlyに渡すとSchur191・接上界65・対向下界14・軌道59。肯定的Cminus所属と下界65から滑らかさと一意成分を得る。点台有限性は使わない。

全反射族と通常飽和閉包の全AS境界は、既約性と正則最高射の閉逆像で含める。L=0をOC1源に加えてASと主張してはいない。二対二符号の奇関係次元は交代ブロックから偶数、0と6は指数増大を生むので2か4。既存の二奇全域、両純非零の全分岐、片側純零の全域と合わせて全終端を還元し、到達点35/38となった。固定全AS・源の全分岐は採用入力で、全indexed成分被覆やCP/C5balの同定は残る。

### 四固定点枠の全完成とVeronese縮約
新たな外部係数表は取得せず、既存のP+_(2,3)・釣り合い(2,4,3,5)・公開Walsh接点を用いた。verify_external_four_fixed_completion.pyは48語軌道からD12,C24,E12の全線型枠、差零のC18空間、Eの九強制零成分を生成する。D可逆の全係数域でSchuridealを消去し、C=K0/2+Zの線型核とZの二次単項式へのアフィン線型条件が必要十分となる。対合Z→-Zはdiag(-1,1,1,1)全位置作用と位置0,2の交換であり、添字保持同型とは同一視しない。

再現：同checkerの--walsh --expected-degree 2は外部入力不要。Pと釣り合い型は前記orientation入力（tensor,extensions,slot_bases）を--inputへ渡し、--expected-degreeを4,2とする。Q(i),Q(sqrt39889)上で線型核次元2,1、全Groebner次数(3,4),(2)、商次元4,2と全相異なる同じ個数の解を確認。Walshは核2、次数(2,1)、全被約2点。全解を二つのSchur式へ戻して検証し、中心化座標の符号反転と非零性も確認する。Pの二対は線型独立。これにより正本のideal(st,s²+t²-1),(s²-1),(t,s²-1)を得る。有限体検算はこの完全性証明に使わない。追加二完成の標準AS排除は次段の全有理数検算で行う。周囲成分の同定、基底上の大域既約性は未確認。

### 全AS完成と階数十七開の非零jet
同じP入力へverify_external_four_fixed_completion.py --expected-degree 4 --hilbert-obstructionを適用。全四解を復元し、既知のZと-Z以外の二解で、偶辺または奇辺の22,23,32,33列が全零となる。両者の二周期関係空間は有理数行基底を持ち、全次数3,4,5関係生成行列を省略せず作り、Q上のrank44,221,960を得る。5次の1536行1024列によりh5=64で標準56に反する。保持する二点のAS性は元の全次数定理と反対代数・添字反転による保存から得る。有限次数一致からASを推定しない。

verify_external_completion_rank_open.pyは--walshまたは従来P/釣り合い型のorientation入力を使う。正確な係数体でrankLを16/17と求め、良97の四固定点Jacobi34と単元小行列を確認。核14基底への係数j+1を自由な一次方向とし、自由座標の高次係数は零。三次まで全200 Schur式を照合する。Lの単元16小行列のSchur補で、Pは次数1・成分12・剰余39、Walshは次数3・成分15・剰余28が最初の非零係数。既知の標数零の滑らかな14次元枠と単元Jacobiから全次数形式曲線へ持ち上がるため、非零17小行列が証明される。有限jetの恒等零から全次数消滅を主張せず、三枝の一致も結論しない。rank17核が直線となる開では九条件を平方z²について線型消去できる。基底の既約性・全被覆・境界は残る。

### P通過の明示的基底曲線
verify_four_fixed_p_curve.pyは、普遍48枠と差係数(5,1,1,1,1,5)から核を生成し、公開したHとa(r,s)の全九完成恒等式をQ[r,s]の割り算で確認する。HのQ上の完全因数分解と滑らかなQ点の勾配(10944,-19584)から幾何学的既約性を得る。一般rank17は、全分母を保つ良97の(a,r,s)=(1,39,20)の17小行列で確認。探索時の有限体補間を証明に使わない。
--inputには既存cy_zero_P_orientation相当の固定P入力を与える。既存四固定点枠へ偶位置diag(1/4,-6,-6,-18)、奇位置diag(1/4,6,-6,18)、最高倍率-2/81を作用させると、基点(-26,-1,1)、z=3i/4と全256係数が一致する。非公開係数表・最高テンソルは格納せず、普遍式から得た新しい曲線・行列と派生基底だけを保存する。AS入力は既存P源とCPの全AS開を採用し、境界全点やWalsh所属を推測しない。(1,-1)でのaの留数-136/5も有理数微分で確認する。

### 二平面残余Xの全AS分解極限
固定57f6b7e615d4b97135d688f11752f98841d9eb6fのSEMISIMPLE_FOURTH_ROOT_TWO_PLANES_SINGLE_PURE_COMPLETE.tex、対称形第四行h²=1/2を採用する（源の確認・blob・全次数証明は既存項目を保持）。外部で最高を復元し、元の文字順のtensor:256式をverify_external_split_attraction.py --inputへ与える。Q(i,sqrt2)、h=1/sqrt2の代表を使用する。源の非公開係数表・最高は格納しない。
checkerはU={0,1}重み1、V={2,3}重み0で、全係数の重みが2,4、w2の全辺色階数(1,4,1)、八純行列可逆、四一文字階数4を確認する。交代二切断det=-1、随伴積の特性式と平方自由消去式を厳密計算。原始元sqrt2+iを36 mod97へ送り、i=22,sqrt2=14と全分母を検証し、接上界76と軌道下界60を得る。零点全ASは既存PBW定理による。反転型の二次元対角安定群でその軌道上界59を証明し、零点を反転なしu=1と特定してから唯一成分を導く。Xと共役の同型や全indexed被覆は未証明のまま区別する。

### P完成被覆の幾何学的整性
新たな外部入力はない。verify_four_fixed_p_curve.pyの普遍式から、H上のq=(-1/25,5)でa=-14,b=34/5,detQ=-36を得る。H_s=-598752/625、ds/dr=3125/154、da/dr=125/22、beta=0、d beta/dr=-500/77をQ上で微分する。平方z²の単純極の留数231/500は、代数閉定数体上でも非平方である証明となる。正規化上u=1/zの分岐指数は2。
全位置の文字0をz倍、最高をz^-2倍する正則ブロック表示から、qでの両対称rank6極限を普遍式だけで生成する。二辺の全六関係の3次挿入48x64をQ上で取り、両始点でrank43、h3=21を確認する。これは全次数AS性の否定であり有限次数からの肯定判定ではない。非公開源最高・表を新規保存していない。PのAS開・全像CP所属は既存定理と被覆整性を用い、Walsh接続は未決。

### 釣り合い型とWalshの接点
固定commit57f6b7e615d4b97135d688f11752f98841d9eb6fのMODULI_MIXED_FIVE_THREE_ENTRY.tex（blob73cd558d4898679d78e22d06814b65f2b20f34ea）を全文確認し、prop:moduli-mixed-five-even-zero-cross-confluenceとthm:moduli-mixed-five-three-entry-completeを採用した。前者は四混合対合零・自己対合非零・pq交差対合零の全AS二族の、三対合像閉包への肯定的包含を証明する。後者はその閉包をZ5balへ含める。非公開の変形係数・証明本文は転載しない。
MODULI_MIXED_FIVE_COMPLETE.tex（blob26eeacebe18ab26b5f277ace7b2bc977e14fbd47）、MODULI_MIXED_FIVE_TWO_SQUARES_CLOSURE.tex（blobdb1f436fc5f9c68e9a3dbe488ceb14c82c06c678、1–221）、EVEN_ZERO_SELF.tex（blobb051f21aae393b21b9c70468f169aa28ee1e464e）を選択再照合した。native_tensorの符号・Gram規約は既存code/verify_scalar_minus_zero_rank_five_complement_rank_one.py（blob456f44f13122f391b1a7baf7d5bbe77a3813feed、1–140）で再確認。周辺のCY零交換子CI22とMODULI_CY_ZERO_FOUR_POINTSも既存固定範囲を再照合したが、新定理の直接入力ではない。
新規比較は公開Walsh式だけから構成した。verify_walsh_balanced_contact.pyはQ(sqrt6)上で正巡回、階数6、零交換子、混合階数5、比R=-3、Q6二ブロックdet(-6,1)、(四混合,pq交差,自己)=(0,0,1/8)と全256再構成を検証する。原稿のGram行列はこの公開式から新たに導出したもの。全次数AS性と一意なWalsh通過成分は既存公開接点定理による。通常像次元64と周囲成分75を区別し、CP同定と全indexed被覆は未決。

### 四固定点枠の零完成層と普遍階数上界
新定理に新しい外部入力はない。verify_four_fixed_zero_completion.pyは48語軌道からの普遍交差空間を用い、Qの12係数の線型9式を生成する。全theta(theta²-1)≠0で単元となる8次小行列により零完成基底を4母数で尽くし、Zstarの非零2次小行列bd-c²、全zZstarのSchur式と反対交換した全ブロックをQ上で確認する。有限ファイバーの偶数長とrank17時の被約二点は本文の代数的証明による。全AS性を主張していない。
次手用に固定CY_ZERO_COMMUTATORS_FOUR_SIMPLE_FULL_SHARED_INVERTIBLE_REDUCTION.tex（blob78284d3ff4a4a3d78a84aefc9c8e2621be737258、1–145）とIMAGINARY_BOUNDARY_COMPLETE.tex（blobfc35d01c7a4c022f5fd0950293a484077967394e、1–130）を選択再確認した。全許容P開域と全J_hの通常Aut=Gmを採用する。後者の全次数証明は既存の固定入力。これだけで全四位置群の有限性や全gradedファイバーの一意性は主張しない。

### 零完成基底の全ファイバーと行列Oreへの帰着
新しい外部入力はない。既存の行列Ore全母数定理と全標準ASの純関係不在を用いる。verify_four_fixed_zero_completion.pyを拡張し、b²/d²を因子に持つ17次小行列とb=d=0で単元の16次小行列、例外核二基底、全二次式、二辺関係の一致、Ore六関係の基底変換行列式をQ上で検証した。全AS性は既存OreのPBW・Liu–Wang–Wu入力による。有限次数検査を全AS性へ昇格していない。

### 有界斜軌道による零完成基底のPI排除
新しい外部入力はない。既存CP/Walshのcanonical折り畳みにおけるs32恒等式を用いる。通常Ore部分環への移行は全256係数の負巡回恒等式と四頂点への対角埋込みを明示する。verify_four_fixed_zero_completion.pyはn=1,...,16、0≤i,j<nの全1496円分剰余をQ上で計算し、theta=5に残る16組が全て禁止されたdet=-1であると確認する。位数上界は本文の行列単位による自足的証明であり、PI環の一般定理や近似根には依存しない。

### 共通差係数のWalsh族と六次線型退化成分
新しい外部入力はない。公開の普遍四固定点式とWalsh全点判定を用いる。verify_four_fixed_walsh_diagonal.pyは全theta域の単元16次小行列・全二次ideal・四位置Walshゲージを検算し、theta5だけ有限点・接次元・固定局所長を確認する。verify_four_fixed_linear_hypersurface.pyはSingularをPATHに要求し、三つの18次行列式の因数恒等式またはHでの剰余零を全係数で検算する。Hの絶対既約性はalphaについての一次性と係数gcd=1による。線型基底の成分をAS成分と混同しない。

### P源のWalsh同定と全graded像被覆
`thm:cy-zero-p-in-walsh` は公開の普遍完成式・P完成曲線・theta5 Walsh接点だけを入力とする。新しい外部係数表は用いない。`verify_four_fixed_p_walsh_bridge.py` はQ(a,F)の二次元核、単元16次小行列、(5,6)曲線Hの正確な既約因数分解、全九完成式のH剰余零、P枝とWalsh無限遠枝の先頭係数・全行列比較を検算する。形式枝の全次数存在は単元陰関数微分による。平方根被覆自体の既約性は仮定せず、各成分がPの二符号のいずれかを通り、両符号がCPに属する既存結果を使う。成分所属・全AS性は既存のAS開と一意成分定理による。全38終端像被覆は既採用の固定as4分類と各全域包含の合成で、全target成分被覆や外部分類全証明の再監査ではない。
