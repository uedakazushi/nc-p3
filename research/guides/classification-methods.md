# 分類に再利用する方法・障害・適用範囲

2026-12-15 / 構成第3版。該当する方法を使う際の詳しい参照資料。
通常起動時に全文を読む必要はない。成果の正本はリンク先の定理・ノートと結果レコードである。
ここに示す限定枝の数値制約・途中の絞込みを、全対象の被覆や現在の未解決範囲と読み替えない。
次の作業は課題カードで選び、過去に使われた方法の説明から自動選択しない。
この案内での照合は被覆の入口の仮定と結論に限る。個別証明の監査範囲は検証記録を参照する。

## 共通入力と有限判定

計算と同型判定の基本入力は、連続二窓 `(R0,R1)` とする。三つの一次空間は4次元、二関係空間は6次元、
`U=(R0⊗V2)∩(V0⊗R1)` は4次元である。
`sections/cut_serre_criterion.tex:cor:two-window-extension` により、AS延長があれば一意で、
添字保持同型は三つの基底変更による二窓の同時同値と一致する。四窓・最上テンソルは構造判定へ変換して使う。

二窓からは `U` の基底と双対基底の標準テンソルを四位置の入力とし、二つの隣接切断の像が元の六平面であることも確認する。
全窓の認識には [三検査](../../sections/frobenius_tensor.tex) と [全入力の階数判定](../../sections/positive_rank_recognition.tex) を使える。
四辺有限で軸がなければ[一素数での認証](indexed-comparison.md)を先に試す。不成功なら有理数上で検査する。
有理数入力の書式は [有限四辺の節](../../sections/finite_rank_recognition.tex) 末尾にある。
`python3 computations/finite_rank_recognition.py --as-only INPUT.json` は全窓の判定で、幾何学的な階数低下は代数閉包上で検査する。
同じ入力の `--graph-profile` は左右の評価検査後に [一辺の数値復元](../../sections/edge_syzygy_ranks.tex) で次元、曲面次数または純曲線の次数・算術種数・有限余長を返す。
これは逆Serre反復の具体的な停止回数を求める議論とは別である。

[四枠安定性の一辺判定](../../sections/edge_stability_test.tex)を使えば、四辺有限な未知成分の一般点で局所Hilbert関数が3以上になる場合を、接平面の配置次元を計算せずに除ける。非安定なら既知二成分の和に入るので、未知成分の生成点にはなれない。安定性からAS性を仮定することはできない。

[曲線状の重複点の補完](../../sections/finite_curvilinear_contractions.tex)では印と接方向の相対倍率を含む枠に23変数を使い、二つの切断の四主元から47式を得る。一般被約性を示す前には解集合の射影次元52以上が未知成分の必要条件である。[補完条件の高さ29](../../sections/finite_trace_divisor.tex)は被覆確定後の帰結である。

[長さ三の非例外比](../../sections/finite_generic_reduced.tex)の全域検査では `verify_long_site_uniform.py` が第一段の八次主元式 `-t^3(t+1)`、二段・三段で使う左右の核の自由座標、15列への射影、極化条件の全行を確認する。`verify_long_site_sides.py` と `verify_long_site_corner.py` で頂点の零非零を分ける。比0と正負1の議論は[長い印](../../sections/finite_long_site.tex)を参照。

### 四元群の二重被覆と証明の依存関係

[二点の有理係数と証明の接続](proof-links.md)で全256係数、二次式の符号、階数10から一般点への移行と証明先の抽出を点検する。

### Walsh基底を持つ正則表示

[全通常ファイバー](../../sections/walsh_ordinary_fibers.tex)は有限五層と無限三点。二つの安定な合流点には[列挙](walsh-fiber-check.md)末尾の対応表を使う。

[反対切断の退化域](../../sections/walsh_rank_divisor.tex)と[可逆域](../../sections/walsh_invertible_orbits.tex)を合わせると、正則な全表示で正規化上の同時置換比較が必要十分になる。像の局所環との一致は仮定しない。任意入力からの表示の有無は[特異値による候補と軌道比較](../../sections/walsh_spectral_fibers.tex)へ進む。

### 反対階数15の規格化表示

[六根と混標数の窓](../../sections/rank_fifteen_signed_lines.tex)と[付値域の検証表](rank-fifteen-check.md)を使う。剰余標数3の表示商は尖点の正規化である。添字を固定した移送では符号付きの四座標を使い、全始点の四中心商の上界だけを運ぶ場合は二座標で足りる。

### 五中心を同時に使う場合

[五中心の表示](../../sections/five_central_presentation.tex)では長さ12の商、相補次数差と各剰余の大きさを先に調べる。単に五元商の小さいことだけでAS性を認証しない。一般点から未切断の標準下界を得られる場合は、関係の行列式の非消滅を使える。一般の有限Frobenius候補では矢の作用による閉性と基本関係も必要である。二次像の一隅検査にはAS性と四元での有限商の認証が先に要る。

### 成長と中心有限性

[低次Extと成長](../../sections/depth_growth_recognition.tex)では標準有限Frobenius検査後、成長次元が5未満なら左右の深さ3と2がAS性と同値になる。非中心の反復Ore環で左有限性しかない場合、左の第二Tor消滅に加え右の低次Extを調べる。有限中心商では六組の類による[独立な検算](central-cycle-check.md)を使える。

### 共鳴軌道の特殊化

[二切断の全方程式](../../sections/resonant_complete_scheme.tex)では、四つの[持ち上げ](resonant-artin.md)で高次補正を消す。二切断そのもの、商、商点への全引戻しの冪零指数を区別する。

[被約化前の引戻し](../../sections/resonant_formal_intersections.tex)は四形式枝を同時に斉次化する。二捩れ点付き楕円四次型では一般重複度2の枝と三つの埋込素が切片に現れる。

[共鳴閉包の表](../../sections/resonant_orbit_specializations.tex)ではまず二表示を共通の同変座標に直す。混合層の根には補正後の p+aCY/2 を使う。群(III)では出発点と到着点の両方に同一視を適用し、片端の向きと根比を同時に反転する。群(I)の判別式比が零でも別の行への同一視は増えない。表は指定した商ファイバー内での全軌道閉包を与える。三成分の所属と、所属部分を被約化した後の交叉も同じ節を使う。

### 一般点と全点の移行

[全被覆](../../sections/seventeen_global_cover.tex)と[全次数認識](../../sections/global_as_orbits.tex)の依存を確認するときは以下の順序を使う。

1. [有限段のbar条件](../../sections/constructible_as_recognition.tex)は二次双対の各次数が束となる同じ周囲表示で相対開である。四始点で全ての有限段を通すとAS条件になる。この時点で必要なのは一般化で閉じていることだけで、無限交叉が開であることは用いない。
2. [生成点判定](../../sections/global_component_coverage.tex)によりAS点を含む各周囲成分の生成点はASである。四辺有限性も開なので、有限点を通る場合は[幾何学的一般点の軸の有無](../../sections/finite_two_mark_overlap.tex)により成分を二つに絞れる。特殊点で一般点の軸数を仮定しない。
3. 非有限側のグラフ条件は階数低下の射影的な存在条件の否定である。[正次元認識](../../sections/positive_rank_recognition.tex)でこの条件がAS性を特徴付けるので、有限型のこの部分で既知の閉集合の和を外れる点があれば閉点もある。
4. 両側の全点検査で構成可能性を得てから、構成可能位相で非AS部分を有限段の失敗集合で覆い一様打切りを得る。これを初めから仮定すると生成点を使う段階へ循環を持ち込む。

[曲線状の正次元切断](../../sections/finite_seventeen_site_pencils.tex)では、十四支持以上の統一命題を使う。単純印の両核が同じ長さで固定されることと、有限切断の割線の三角形から、[反対階数12以上](finite-principal-trisecant.md)を得る。十六支持の議論から借りるのは既出の長さ4判定までである。十四支持では外側七支持以上で、埋込み接点だけの場合の上限は五支持。二接点の排除では外側の支持数を使わず、残余長が13以上なのに接点と固定核の計数で10以下となることを使う。

### 固定射影と補完商

[固定射影の線形切断](../../sections/finite_projection_section.tex)では、既知の有限辺の十五個の四次式を基底に取り、単項式座標から十五行のピボットを選ぶ。一印の補完行列で同じ十五行を抜けば一つの行列式で足りる。平方根表示でも、三文字評価が全射なら十乗の行列式を調べる。

### 有限辺の一印検査

[片側の四次行列](../../sections/finite_one_sided_completion.tex)では有限指定辺の後端の支持を調べ、任意の一印で補完核を作る。純関係のない標準窓の候補を全て求めるには本文の片側支持条件の下で核上の十五次式の非消滅を使う。AS候補では核次元1に限り、四次階数15の後に全次数認証を行う。

### 隣接二辺と楕円八次被覆型

[隣接二辺の復元](../../sections/adjacent_pair_reconstruction.tex)は各辺の両側で一、二、三次元に載る関係が高々零、一、三本なら使える。64行48列の階数44で三次核の双対を第四枠にする。三辺なら160行36列の階数35で核直線を使う。AS窓では一辺の二次小行列式の偏極が階数20なら楕円八次被覆型である。一般の入力では有限側の全次数判定が別に要る。[平方根](../../sections/finite_root_completion.tex)から次の辺を作る場合、指定開部分で三文字全射なら三次交叉は自動である。余長一と四では挿入の残りを検査する。

### 有限辺からの全補完

[有限辺の補完](../../sections/finite_completion_fibres.tex)では、二印の一方を固定し、他方を全閉点で動かして最小階数を探す。非空なら最小点は一つである。核の一般元で開条件を検査し、核が二次元以上なら全補完がASから外れる。核直線の場合だけ復元後の全次数判定へ進む。[純関係の枝](../../sections/pure_six_growth.tex)はKoszul性で除けない。

### 二印による四移動

[二印の行列](../../sections/two_point_shift_recovery.tex)は二切断階数6と全辺のグラフ条件下で、一始点の四次値35から固定点を経ずに一辺の同型を延長する。第二の印を任意に固定し、第一の印を最大小行列式で解いて核直線を取る。復元後のAS判定は別途行う。

### 一切断からの復元

[支持条件と自己交叉](../../sections/opposite_support_reconstruction.tex)では、二辺を独立に選んでから完全対合を変数として他切断の七次小行列式を課す。三次交叉の排除は点グラフ上の線織面で行う。片方が有限なら反対辺での両側の三次検査で四辺有限性を確認できる。全次数の有限側検査は残る。

### 忘却ファイバーの次元

[最小母数の公式](../../sections/graded_fibre_dimension.tex)では一移動空間を通常自己同型群の次元で分け、各層の次元から共役軌道の次元を引く。全て空なら周期1の表示はない。最大値が零なら有限、正なら1、2、3のいずれか。中山のJordan型まで指定しても同じ計算を行える。

### 通常表示と中山の特性多項式

[通常代表14以下と45評価](../../sections/graded_sample_projection.tex)では二つの枠に同じ行列を作用させる。[特性多項式付きの商](../../sections/graded_spectral_quotient.tex)では通常閉軌道が有限に決まる。非閉添字類の全通常表示を求める際には単冪部分の共役を残す。循環三平方の例で差を確認できる。

### 全域の代表と47評価

[重み付き射影](../../sections/orbit_weighted_projection.tex)ではそれぞれ一つの二次式を含む32座標と31座標で添字保持と通常の特殊化を分けて判定する。[二つの重複度計算](resonant-schemes.md)を参照。

[次元15の代表と共通射影](../../sections/orbit_sample_projection.tex)では各目標軌道に一つだけ射影で分離される点を確保する。47評価で特殊化と同型を検査できる。全枠付き二点の分離が必要なら従来の62評価を使う。共通の整数評価点には停止する選択法があり、評価値だけを比較するのではなく第一枠を動かした像閉包を比較する。

### 二十印の三経路

[重なりの排除](../../sections/finite_two_mark_overlap.tex)、[二次曲線による二型](../../sections/finite_conic_transport.tex)、[三色を許す四型](../../sections/nine_extension_graphs.tex)は有限非対称の一般点の被覆に至る。最後の経路は九相手を得た後に三色から四色への計算を使わず、代わりに第一拡大の相手数と局所グラフの有限探索を使う。全分類の八起点からの検算計画は第一の経路を保持する。
[有限辺被覆の仮定と四色の加法表示](nine-additive.md)で、局所四型、三部の色、射影配置の八閉路を検算する。
[二窓の延長](two-windows.md)で辺の有限性の組合せと対辺の階数を照合する。
[交叉検算](incidence.md)で全分解と最小所属条件を照合する。
[反転と中心](reflection-center.md)で30節点四次三様体型との交叉の全次数の対角形と中心からの逆判定を調べる。
[四次中心のEuler判定](klein-euler.md)で第二補完の三つの関数体を扱う。
[片側直交](long-contact.md)では六次式の高次消滅で切断を縮約する。
[有限辺の一般被約性](long-small.md)の別証明で比を一括して扱う。
[長い印の六次式](long-sextic.md)で三段目の行列式と四錐を検算する。
[30節点四次三様体型の分岐因子](double-walsh.md)で所属・中心商・十八点を検算する。
[四辺の単純分岐](double-discriminant.md)で長さ二の印の定数項と判別式を検算する。
[平面印の双線型方程式](plane-incidence.md)で非曲線状部分の次元を調べる。
[通常像の閉包](ordinary-boundary.md)で四行の判定と七変形を確認する。
[商点を固定した周期](fiber-period.md)で三成分と一軌道の整除性を調べる。
[六次の直線軌道](sextic-lines.md)で被覆の二経路を照合する。
[周期の特殊化の全組](period-jumps.md)で反転付き重複の十六指標を検算する。
[有限な閉代表と量子商](finite-period.md)で周期が跳ぶ台を検算する。
[通常像の非閉性](ribbon-boundary.md)で混合対合の変形と巡回式を検算する。
[七次の通常成分](septic-images.md)で三十九成分と像の合流を検算する。
[点列中の完備曲線](complete-path-curve.md)で正次元の全点判定を検算する。
[中心の平面と補直線](central-plane-line.md)で方向の選択と量子点の全層を検算する。
[中央対合と中心方向](central-direction.md)で三例の全始点と無限商の次元を検算する。
[周期一と周期二の全接触](walsh-period-incidence.md)で平行移動核と二指標を検算する。
[通常像と反転の交叉](walsh-period-one.md)で二指数の全28組と二反転の五軌道を検算する。
[Walsh単独の最小周期二](walsh-period-two.md)で全交叉表と二法線の指標を検算する。
[楕円八次被覆型と30節点四次三様体型の共通境界](graded-contact.md)で節点四配置の鉛筆と混合指標を検算する。
[通常表示での閉路の障害](graded-cycle.md)で二つの両負の直線への作用を検算する。
[有限安定群の最大値](sharp-stabilizer.md)で二十点の全置換群と通常五類を検算する。
[六次の三次生成と七次検出](sextic-cubics.md)で、行列式の展開、二次曲面、Hilbert分子とChern類を検算する。

### 有限窓での九組の核

[反対同定の二つの十分条件](../../sections/nine_kernel_identification.tex)は七方向または第一拡大の三相手を使う。九相手の存在と評価の条件が共通入力である。[二次曲線による経路](../../sections/finite_conic_transport.tex)との照合では、六方向上界に至る依存と局所グラフの二型を得る依存を分ける。

### 局所平面な純点曲線

[全類の表](../../sections/pure_planar_point_graphs.tex)は次数5、6、7の通過成分と通常表示を判定する。純性と局所平面性の両方を使う。軌跡のAS内での相対閉包と一軌道の特殊化は別に記している。

### 六直線族

[接合の埋込みと交差比](../../sections/sextic_cross_ratios.tex)で、全位置で平面三次を含まない局所平面六次を決定する。接合の被約性は結論であり、入力には課さない。添字保持同型では符号、周期判定では逆数を使う。

### 六次の不変直線

全位置で平面三次がない局所平面六次では、[一次近傍と混合項の比較](../../sections/sextic_invariant_multiplicity.tex)により不変直線が単純である。そこから残余を射影すると一成分を除いて直線に限られる。

### 交換される二直線

[ねじれ二直線からの射影](../../sections/swapped_skew_line_projections.tex)により二直線外の辺条件を二つの二次写像と高さの比で判定する。六次の重複度一の二直線の排除には、別経路の四次残余の分類を使わずに済む。

### 有限非対称の一般点

[二次曲線と二十印](../../sections/finite_conic_transport.tex)では九正則性、全四辺階数一、三割線の存在から、許容辺一本の三割線も許したまま一般点を排除する。二位置の重なりに対する射影階数の評価も使わない。以下は別経路である。

[四位置への延長](../../sections/finite_two_mark_overlap.tex)までを共通に使い、以後は同節の次元評価と[六方向の上界](../../sections/finite_six_directions.tex)の二通りで検査する。後者では三割線を持つ九相手の色付きグラフから完全マッチングを取り出す。

[分離三次式の二平面](../../sections/finite_separator_matching.tex)を使えば、反対二位置からの延長だけで済む。九頂点の組合せの上界には手証明と独立な列挙がある。

### 軸の次元と反転辺

[固定軸](../../sections/finite_axis_size.tex)では四辺有限性を仮定してAS判定の前に一般点の一軸を排除できる。[反標準切断](../../sections/reflection_anticanonical.tex)は楕円八次被覆型上の全AS辺で30節点四次三様体型との交叉を与える。

### 微分成分と双楕円七次曲線型

[微分成分上の全交叉](../../sections/planar_incident_lines.tex)では、発散零表示から六次式を作る。対数型では不変直線の重複を許し、二直線一二次式では特殊留数で消える列の極限を残す。

[一次係数関係の閉部分](../../sections/edge_linear_centers.tex)では核次元1なら両中心の対応を検査する。微分表示は発散零に規格化し、全特殊化を十五次元表現の軌道閉包で比較する。三文字を指定する小解消の正次元ファイバーは三類に限る。

### 二次因子を持つ場合

[全特殊化順序](../../sections/quadric_divisor_order.tex)で交代階数2と4を分ける。二次曲面が点グラフそのものになるのは階数4だけである。[特異な二種の通常表示](../../sections/quadric_graph_shifts.tex)と[滑らかな場合](../../sections/negative_shift_planes.tex)を使う。固定枠での余分な符号を通常表示の数に加算しない。

### 十二次式

[四点十二次式](../../sections/edge_klein_determinant.tex)を一辺から作り、第一位置だけの射影軌道で比較できる。曲面を含む場合は[六点の十二次式](../../sections/edge_surface_twelve.tex)で同型・周期を、[同じ式の軌道閉包](../../sections/edge_twelve_quotient.tex)で全特殊化を判定する。固定枠の二符号も区別する場合には[二十四次式](../../sections/edge_twenty_four.tex)を使える。四点式は三点への制限の階数を仮定しない。

### 一辺の係数計算と二成分の交叉

[印の有限代数](../../sections/edge_mark_algebra.tex)では入力体と出力の係数を区別する。印なしの出力では四次エタール代数が使える。[楕円八次被覆型と30節点四次三様体型の交叉](../../sections/reflection_clean_intersection.tex)の滑らかさは他成分が通る点を含むが、全階数スキームの滑らかさは含意しない。

### 楕円八次被覆型の判定

[二重交代化](../../sections/reflection_edge_rank.tex)はAS辺で階数20または21である。前者の核が両対称窓を復元し、反対階数6なら楕円八次被覆型の特異部分である。任意の六平面から始める場合は核形式の可逆性、評価下界と有限例外の検査を加える。

### 点スキームの切断

[全辺の飽和](../../sections/edge_saturation.tex)で総次数七以上なら純次数では四次小行列式、混合次数では六関係の倍が消滅式の全てである。イデアル層の四正則性だけから元の生成式の倍で足りるとはいえない。AS確認後に四辺があれば、双次数 (4,3) の行列を使って次の判定を行える。

### 恒等四移動と二十点への変形

[全域判定](../../sections/global_identity_shift.tex)では、可換窓を除き、四移動のスキーム上の恒等性が30節点四次三様体型と楕円八次被覆型の和に入る条件になる。一辺からは[固定行列](../../sections/universal_edge_extension.tex)を使う。両軸が存在する場合は[鉛筆の差](../../sections/reflection_period_separation.tex)によって重複を判定する。[量子閉代表](../../sections/quantum_identity_shift.tex)の上では全面値の一致が必要であり、面値1のときは閉軌道だけとなる。

### 二捩れ点付き楕円四次型の固定曲線

[二捩れ点付き楕円四次型全域](../../sections/negative_fixed_curves.tex)では四移動の固定部分に次数3以上の曲線があれば30節点四次三様体型にも入る。切断の余法空間の共通部分に全固定点列のSegre像が入ることを使う。閉代表からの逆向きは動く印と大安定群の全流入表を要する。[節点型](../../sections/nodal_walsh.tex)ではこの判定を純部分に適用し、反転との交叉は別に二軸で検算する。

### 純四次の被覆と固定部分

[低次数補題](../../sections/seventeen_global_cover.tex)の最初の四条件はAS点の被覆で使う。[正次元の認識](../../sections/positive_rank_recognition.tex)で使う直線・滑らかな二次曲線・平面三次・二二次完全交叉という印とは適用段階が違う。前者の四条件を除いた[純四次の埋込み長](../../sections/quartic_embedded_support.tex)は高々二。四移動が純曲線上で恒等である場合に有限固定長の公式を適用しない。[整節点の三母数](../../sections/nodal_quartic_orbits.tex)では三次交叉を有理係数の三つの小行列で検算できる。

### Walshの正則特殊化と中心

[正則特殊化](../../sections/main_regular_specialization.tex)は一般・特殊ともASの仮定で各次数の経路格子が自由になることから出発する。四隅の行列恒等式を特殊化し、[全単純の均衡性](../../sections/four_matrix_balanced_simples.tex)と[頂点への拡張](../../sections/pi_vertex_extension_criterion.tex)で頂点との混在を排除する。非薄単純が混在する場合は高々一つであり、片向きの消滅で完備格子を三角化できてしまう。有限中心化拡大からのNoether降下は付値環上の包含に適用する。剰余の単射性を仮定しない。[四行列の全正則性](../../sections/four_matrix_all_regular.tex)にも中心有限性・合成整域性への別経路がある。

[四次系の自由性](../../sections/main_domain_quartic_parameters.tex)では同節の整曲線次数と可動鉛筆の下界が必要である。ラベル間の明示参照だけでは同節内の依存を拾い切れない。[像の四型](../../sections/quartic_center_image_atlas.tex)の後は[重み付き直線と極因子](../../sections/center_pole_degree.tex)で足りる。自由性を得た後に[横断単純の推移性](../../sections/walsh_transverse_orbits.tex)で局所の印を省略する。移動で変わらないBrauer類と、一移動ごとに変化し得るKummer類を区別する。

### Walshの周期と全通常表示

[射影移動群](../../sections/walsh_divisor_shifts.tex)では移動量を整数で保つ。中心恒等の移動量を q の倍数とすれば、最小周期は q を、偏極自己同型のうちBrauer類を保つ群の中でのKummer類を保つ群の指数で割った数である。移動量1の上では中心作用の共役類を選び、さらに有限群のアフィン作用で割る。移動量零の核は位数16以下。AS窓でこの核は正規四次列のうち中心と残りの各射影直線から一つずつ取り戻せる。量子交点での全個数表は通常表示全体に対する[四面体の例](../../sections/quantum_indexed.tex)を中心作用ごとに分けたものである。

### 四辺有限で両対称化できない場合の認識

[従来の三十五方向](../../sections/finite_rank_recognition.tex)は[固定十八方向または適応的十五方向](central-plane-line.md)に縮められる。[長さ12のソクル](../../sections/normal_socle_cut.tex)の代わりに[長さ6の中央対合](../../sections/middle_relation_test.tex)も選べる。[中央の矢の階数](../../sections/finite_middle_pairing.tex)は後者の未知数を440以下にする。[全矢の像と二本商](middle-arrows.md)で補助探索を許せば平面で164、直線で222以下となる。中央で三文字の評価を点環と同一視する必要はない。三文字評価そのものは[三割平面の因子](../../sections/finite_trisecant_trace.tex)の一般点で一方向だけ階数19に落ちる。

### 四辺有限の窓の同型と周期

点環を得た後、[乗数の判定](../../sections/finite_unlabelled_weights.tex)では点環の同型を変数として三行列の階数を調べる。非被約点でも使える。[五つの線型形式](../../sections/finite_multiplier_forms.tex)は各位置の単元倍を商にする。被約で二印の重みの冪和が点環を生成すれば、点を並べず一つの候補だけで判定できる。生成しないことから非同型は導けない。

台が八点以上なら[台の移送](../../sections/finite_support_transport.tex)を使える。重みが点を分離しない場合や非被約な場合を含む。台上自明な非自明元があれば八点で[両対称](../../sections/finite_eight_involution.tex)となり、[平面の六対](../../sections/finite_eight_plane_data.tex)の一つの置換には零個または二個の射影四位置同型が対応する。移動との比較と通常graded表示の重複除去は別々に行う。

### 定理に基づく現在の被覆

以下の「判定あり」は現行本文に必要十分性の証明があるという意味であり、全依存の独立監査済みを意味しない。

| 対象領域・義務 | 現在使える結果 | 残る義務との境界 |
|---|---|---|
| 重み0123の周期1曲線とその流入 | `simple_weight_finite_windows.tex:prop:simple-weight-curve-all-component-germs`。全b≠0,1,1/2で周囲正則・唯一B。b=1/2は全二枝が既知 | 同節の thm:simple-weight-surface-in-walsh で大きい枝が30節点四次三様体型と一致する。第一族の全許容値は30節点四次三様体型に属する |
| 四辺有限の全AS点 | `finite_two_mark_overlap.tex:cor:all-components-period-one` により30節点四次三様体型と楕円八次被覆型Bだけ | `finite_rank_recognition.tex:thm:finite-rank-recognition` で全次数と両成分への所属を判定 |
| 正次元辺のある標準有限Frobenius候補 | `positive_rank_recognition.tex:thm:positive-rank-recognition` により左右評価階数下界3が必要十分 | 成分所属と軌道比較は別に `global_as_orbits.tex` で扱う |
| 四辺有限な標準AS対象間の同型・最小周期 | `planar_point_flags.tex:thm:finite-all-window-keys`。非被約点も含む | 未認証候補のAS性は判定しない |
| 十五次元成分閉包内の四辺有限候補 | `main_regular_specialization.tex:thm:main-regular-specialization`。経路14・中心剰余13・複体16までの必要十分検査 | 任意の候補がこの閉包に入るとはいわない |
| 反対階数9以下、最大接点、対称・Ore等の個別認識枝 | 各枝の全パラメータ認証を再利用 | これらの和が全体を覆うことは未証明 |
| 四辺有限・単純印・全中央支持4で一つの単独切断が正次元または有限長4 | 反対対称性を得て反対階数9以下と10の全次数判定を適用する。[隣接二母線の排除](../../sections/adjacent_ruling_regularity.tex) | 反対階数11以上では四切断とも有限長3以下。短い切断だけの候補は別途判定する |
| 両対称化できない四辺有限候補 | [有限辺判定](../../sections/finite_rank_recognition.tex)の四次中心と矢作用を検査する。ASならWalshのみ | 両対称化できる場合は二元商の判定を使い、ASなら反転への所属と30節点四次三様体型との交叉を別々に調べる |

四辺有限窓の厳密半安定部分は正則と判定済みである
（`finite_window_semistability.tex:thm:all-finite-windows-semistable`）。
しかし `binary_linear_complex.tex:thm:binary-linear-complex` は、安定・周期4・被約二十点でも非正則な13次元族を与える。
点数、安定性、周期、一般らしい階数を揃えるだけでは認証にならない。

### 族での全次数平坦性と降下

[固定接平面の三次式](fixed-cubics.md)で有限辺の高位数候補を反対階数によらず排除できる。
[任意の接写像](fixed-tangent-monodromy.md)で非有限辺を含む三次核の二分法と純四次への適用を検算する。[共通方向が一つの全表示](single-direction.md)では二切断・第一辺・一移動を再計算する。[同時零二方向](two-base-directions.md)では例外階数と軸の作用、[二方向の指数](cubic-exponents.md)では四表示と十五例を照合する。[相反型の通常表示](coprime-cubics.md)と[二方向型の作用](cubic-direction-action.md)で全ての残る周期を判定する。

[多項式窓の六枝](poisson-etale.md)では一般安定群と、商で局所化する前後の通常成分を比較する。[支配と例外](graded-dominance.md)で母数変更と法接作用を検算する。[中山の共鳴面と方向](spectrum-surfaces.md)では巡回ブロックと指標を照合する。[三つの一母数方向](spectral-pairs.md)では二符号と三次テンソルの43行を検算する。[二平面の全方向](split-spectrum.md)では部分転置と符号の同一視を確認する。[中央二重と定スペクトル](stationary-spectra.md)では八方向の最後の式と一定の場合の候補を検算する。[単純スペクトルと重複固有値](simple-stationary.md)では全51支持の消去と位数16、8の二文字・三文字の検査を行う。[位数12](twelfth-skew.md)では二切断と四極限、鉛筆の行列式を検算する。[対称切断](symmetric-pencil.md)では位数3と6の反対核と正次元辺を検算する。[位数3の全数](third-binary.md)では両切断と単冪極限、三次元数を検算する。[位数6の二曲線](sixth-cross.md)で全点の反転・Walsh交叉を認証する。[二平方の四族](sixth-diagonal.md)では等方族と三つの有限辺を検算する。[位数四の三固有値と三重根](fourth-three-values.md)では群環と奇数切断を検算する。[位数四の二平面](fourth-balanced.md)では交代切断の両階数と変形を検算する。[片側純と三重符号](fourth-single-pure.md)では二鎖と純反転四乗の八類を照合する。[補方向の消去](signed-triples.md)では三つの主小行列と二追加軌道の同型を確かめる。
[二対二符号の単冪](sign-unipotent.md)と[四元群](sign-klein.md)で変形、通常ファイバーと全置換を照合する。
[可逆鉛筆](sign-pencil-fibres.md)で例外曲線、捩れ、Walsh変換を照合する。
[SS1](sign-ss-fibres.md)で二次双対、二切断の共変量、全置換、SI4との合流を照合する。
[TD1](sign-td-fibres.md)で共通双対、全ずらし、原始四乗根、平方因子との合流を照合する。
[一般化Weyl](sign-weyl.md)と[平方因子の割線](sign-square-secant.md)で巡回・逆捻り、交叉と評価の小行列式、共変量と全添字群を照合する。
[接線と成分判定](sign-square-tangent.md)で六関係、逆捻り、二切断のSchur微分と例外曲線上の階数を照合する。
[SI4](sign-si.md)で二切断の共変量、例外曲線での分離、四操作の全係数を照合する。
[SI4通常逆像](sign-si-roots.md)で追加列の作用、巡回倍率、非対角の無限小群の小行列式を検算する。
[SI4のOre因子](sign-si-ore.md)で非対角微分と共鳴表の二つの比を検算する。
[通常成分と周期別の母数](graded-source-totals.md)で固定版の一般族表を再集計する。
[割線と一交換子](graded-chord.md)で次数分割、節点環の置換、三標識の例を検算する。

[量子点の十五枝と二移動](half-quantum.md)で位数4を必要とする台を検査する。

[一移動の線型上界](formal-sixteen.md)と[二移動の五十検査](half-bound.md)は非被約な完備局所基底でも使える。

[四束と直線束の列](../../sections/indexed_family_descent.tex)から全整数位置を復元する。射影表示と通常表示の違い、非被約基底での周期1判定は[再現と仮定](family-descent.md)を参照。

### 全点認識と十七成分被覆の依存関係

[全窓の認識](../../sections/global_as_orbits.tex)は、有限Frobenius条件を確認した入力について、有限辺と正次元辺で別々に必要十分性を示す。その後に構成可能性から開性と一様な有限bar判定の存在を導く。長さ14、16、21等の補助検査の上限から一様なbar打切りの数値は得ていない。

[十七成分の証明](../../sections/seventeen_global_cover.tex)での振り分けは次の順で照合する。正次元側の四条件は平面三次部分曲線、四移動不変直線、四移動が点ごとに固定する滑らかな二次曲線、接次元3の点を指す。四条件は選言である。

| 入力と段階 | 使う含意 | 適用範囲 |
|---|---|---|
| 四辺有限のAS点 | [有限二成分の直接証明](../../sections/finite_two_mark_overlap.tex)で、通過する周囲成分の幾何学的一般点はASかつ四辺有限。反対同定の有無で反転または30節点四次三様体型に限る | 全体でのAS開性も正次元の成分被覆も仮定しない。特殊点の二成分同時所属は可能 |
| 一辺でも正次元の有限Frobenius窓 | [正次元の認識](../../sections/positive_rank_recognition.tex)で片側評価の階数下界3を左右全位置で確認 | 以下のAS点への被覆を正則性の十分条件の代用にしない |
| ASで次元2以上、純次数3以下、または四条件のいずれか | [低次数の直接被覆](../../sections/ternary_direct_cover.tex)の cor:direct-low-degree-three | 四条件は純次数を問わない。以下は全て四条件を除いた一次元の場合 |
| 純四次 | lem:low-degree-seventeen-cover の種数別証明。種数1で純部分上の固定長が有限なら [局所損失公式](../../sections/four_shift_fixed_length.tex) と照合 | 埋込み長と純部分上の固定長の一致は仮定しない。固定長3で接次元2なら埋込み長4の場合を含める |
| 純五次 | [五次の絞込み](../../sections/quintic_septic_connection.tex)の thm:quintic-period-connection が滑らかな二類に限り、[全通過成分](../../sections/quintic_excess_directions.tex)が両方を30節点四次三様体型に入れる | 周期1から所属を推定しない |
| 純六次 | [三部分への還元と三割線の排除](../../sections/quintic_septic_connection.tex)で残余なし | 最後の平面二次曲線が二直線に分かれる場合や交点一致も含む |
| 純七次 | [七次の全表示](../../sections/septic_linear_syzygy.tex)で中心一致なら S(2,3)、異なれば65次元成分 | 滑らかな七次に限らない |

純次数の上限7、既知各成分の相異性・極大性と周期1の証人は別の入力である。被覆後の全所属には [成分別の全点判定](../../sections/global_as_orbits.tex) または [局所判定](../../sections/local_component_test.tex) を使う。

### 個別の十分証明書

有限加群filtrationの十分証明書は、標準可換例と六パラメータ全域の量子多項式枝で実現した。
`research/notes/beilinson_filtration.tex` と `research/notes/quantum_filtration.tex` に、
正規な座標旗の実際の短完全列、Ext消滅、Nakayama捩れをほどく同型を置く。
四加群で全反復が閉じ、共通Cartan行列による必要下限も達成する。
`research/notes/normal_flag_filtration.tex` は Nakayama が正規一次旗を保存する場合と有限巡回する場合へ拡張し、二旗から五固定加群の例を与える。
標準 Cartan 行列の下では、有限固定加群証明書の存在は、次元列 nδ（δ=(1,1,1,1)）の周期加群の存在を必要とする。δ 型の無限軌道点を含む証明書は固定加群を増やしても作れない。
これは選んだ旗の障害と代数自体の認証不能を区別する。実例では別の座標旗は四加群で認証でき、無限軌道の旗も四つの有限型加群族なら記述できる。
主要な未認証領域である四辺有限Frobenius候補では、既存の点解消から全点加群が F 固定となる。`research/notes/point_serre_test.tex` は δ 次元の純粋性を三矢非消滅と同値にし、二十点が全て固定されても非ASとなる既存族を明示する。この枝では周期点の探索を繰り返さない。

`research/notes/filtration_growth_graph.tex` の成長グラフは三次・二次・一次・定数の四層を強制する。四生成元なら終端 nδ は n≤256 で、四次完全交叉の実加群が上限を達成する。生成元数 s を固定すれば、B から到達しない生成元を除いた全次元列は P_F^(s−1) dim B 以下となり、多重度型も有限個に抑えられる。一次・二次成長の加群と実際の旗の構成に利用できる数値制約である。

`research/notes/finite_type_filtration.tex` は有限型族の認証軌跡と固定生成元数の存在軌跡 Σ_s を可構成とする。全幾何学的AS点を Σ_s で覆えれば、可構成位相のコンパクト性から AS=Σ_s0=U_N0 となり、生成元数と有限bar次数に一様上界が従う。普遍空間はQ定義なので複素数上の全存在定理で足りる。この含意は被覆を証明できる有限型部分空間で使う。全標準空間での固定加群証明書の全存在は、下記の楕円商の反例により偽である。

`research/notes/derived_koszul_certificate.tex` は G0=B からの四段cone梯子を具体的な十分証明書にする。端点の純粋性が中間反復を自動的に純粋にし、三つの加群coneと最後の同型から高々4r個が得られる。固定rの次元列は既知で、存在軌跡 Λ_r は通常加群のExtと実完全列で可構成。自然変換や高次可換性を主条件に課さず、実際の射を直接探せる。

`research/notes/central_parameter_filtration.tex` は既知graded AS代数の高次正規旗から梯子を構成する。中心正則列を共通次数4rへ揃える場合は高々4r個、四つの次数二の中心元上自由なClifford型は四加群で足りる。既知AS性を使う構成と未認証二窓の有限認証を区別する。`sections/finite_koszul_return_certificate.tex` は Π4(B) の戻り次数と導来テンソル積を比較し、既存のindexed四次中心正則列にも四加群の証明書を与える。


可換四元による有限形式では、F^(4r)B の純粋性と、j=1,2,3,4 の Koszul 複体の次数 jr 切片の正ホモロジー消滅が全AS性を認証する。各 K_r は可構成で K_r⊂K_mr が成立するが、その存在は Π4(B) のPI性を強制する。量子Calabi–Yau一母数族では Λ_1 は全体で、⋃K_r は一の冪根の集合に一致し非可構成である。この形式を全分類の必要条件にはしない。有限型の対象族で全AS点を覆える場合だけ、コンパクト性と最小公倍数により単一 R へまとめられる。任意のPI点集合への制限を有限型と見なさない。

`sections/skew_koszul_return_certificate.tex` は非零スカラー倍の交換関係を許す。存在軌跡 Q_r は可構成で、z_i^m と α_ji^(m²) への置換により Q_r⊂Q_mr。K_r⊂Q_r⊂Λ_r であり、全六パラメータ量子枝は Q_1 に入る。認証後の Π は四変数量子多項式部分代数上有限左加群なので左Noetherとなり、Π がPIであることは六交換係数が全て一の冪根であることと同値である。従って ⋃K_r は ⋃Q_r のPI部分に一致する。この事実を通常graded環のPI性へ移さず、全標準空間でのこの証明書の全存在は下記の反例により否定される。一般Λ_rの倍数閉性は未証明である。

`sections/moving_filtration_growth.tex` は四成長型・型数による次元上界を移動族にも拡張する。四型では M が可逆なので全ファイバーの多重度 A=M⁻¹PM は一意となり、終端 nδ は n≤256。最小定数型は同型類の集合として前方不変だが、対象の周期性は要求しない。`research/notes/moving_family_certificates.tex` は枠束の像により任意の有限型族を表現スキームの可構成な台に置き換える。型数と台の式の個数・次数を固定した存在軌跡 Θ_N は可構成で、全幾何学的AS点の移動族被覆と AS=Θ_N0=U_m0 は同値。全被覆の存在は残る証明義務であり、型数だけで式の次数が有界になるとはしない。 同ノートの固有対応の命題は、実filtration対応の始点射影が固有なら、閉集合の減少列の有限停止で前方閉な最大台を構成する。これは指定対応についての最大性であり、未収録のfiltrationを用いる証明書は排除しない。穿孔した乗法群の例は、低次数の遷移と有限型性だけでは可構成な不変台が得られないことを示すが、AS反例ではない。 既知の楕円四型では、重複込みの順序付き零因子を用いる閉入射空間により、固有かつ全射な実filtration対応を構成した。四型全体が第一段から残るが、この構成は既知AS例の線束・随伴式・二切断に依存する。

### 固定加群証明書の全域被覆を妨げる楕円商

`sections/elliptic_quotient_filtration_obstruction.tex` は、無限位数の楕円移動を持つ通常の四次元Sklyanin例が、全ての Σ_s、Λ_r、Q_r、K_r の外にあることを証明する。任意の固定加群証明書に対し、標準Cartan行列の多項式成長は多重度グラフの巡回成分を単純閉路に限る。楕円商への導来制限と F に対応する次数移動を使うと、これらの閉路の像は周期対象となる。正階数は次数増加、零次元は非捩れ移動に反するため、全像が零になり、B の非零像と矛盾する。単に選んだ四元や旗が失敗するという障害ではない。

この結論に合わせ、固定加群の個数や四段の反復数を増やせば全標準AS対象を覆える、という目標は採用しない。可構成性・コンパクト性の条件付き命題は、被覆可能な有限型部分領域で保持する。一般の有限次数認識の不存在は導かれない。反例は点対応が正次元の既知枝に属し、主要残余である四辺有限領域に同じ障害があるとはしていない。

有限型の移動する加群族では、F が母数を動かしても同じ族に戻れるため、固定対象の周期性を結論する議論は使えない。次元型の数値グラフは使うことができる。同じ楕円例で実際に、三固定加群 B,G1,N と E 上の点加群族 P_p が証明書をなす。FB は B,G1、FG1 は G1,N×16,点×224、FN は N,点×16 の実filtrationを持ち、F は点族を σ⁴ で移動する。母数空間 E と三点の和で足り、既知AS性に基づく具体的な認証実現である。既知の幾何学的認識、四辺有限残余での固定証明書、有限型族による構造伝播を別の役割として用いる。`research/notes/elliptic_skew_certificate_obstruction.tex` の半線形行列補題は、楕円移動上の全行列スカラー交換代数の次数別次元を一様に抑える、独立に再利用できる障害である。

既知認識枝の外にある安定四辺有限窓の代表構成には、次の方法を用いる。`sections/finite_edge_completion_moment.tex` は scalar-centralizer 開集合で K_{F,Q} を二つの16平面 E_F,E_Q の交叉へ縮約し、48行16列の ψ に対する rank ψ≤15 を非零補完の必要十分条件とする。有限二十点かつ両三組が既約でも K=0 となるため、この階数降下条件を満たす入力を構成する。具体的には既約Fを固定し、`research/notes/finite_edge_completion_search.tex` の56本の双線形方程式をQ,Pの48係数について解き、P≠0の射影チャートからGを線形再構成する。 十六巡回方向と6×6・2×2小行列により、単純スペクトルを仮定しない56式を実装できる。有限辺の必要条件rank R≥4を先に課す。P先置きは転置された同じ補完核であり、固定Fでも一般Pには補完がない。具体的な固定FではrankT=2の十二変数表示とrankT=1の長さ1・2のファイバーへ分けるが、非有限な真交叉例があるため固定F全体を排除しない。一辺の有限性だけでは中心化環はスカラーと限らず、中心化環核だけに由来する補完を除く。標準Frobenius四窓の単純印点では既存の四三組既約性がこの除外を保証する。構造付き行列に一般行列の期待余次元を流用しない。有限Frobenius性・四辺有限性・安定性・既知枝外をそれぞれ確認する。

印付き正規形では `sections/marked_completion_frobenius.tex` を先に使う。交換子補完式だけから各三次交叉は `4+c_Q`、巡回的に `4+c_F,4+c_P,4+c_G` となり、四中心化環がスカラーであることと標準有限Frobenius性が同値である。一般の補完解で `dim A₀₄=34+dim K`、標準有限Frobenius上では四次の非対角Torの次元が `dim K−1`。候補は四切断の核次元一を通過させてから扱う。 既存五次障害標本の印付き表示は全四核一次元を通過してもA5=(63,56,56,56)となる。正次元の辺を持つ負校正であり、四辺有限残余の否定ではない。固定した非有限境界の直線変形と明示した五係数疎行列族の全域には構造的な障害があるが、一般の固定Fや非線形変形の排除ではない。未処理枝または別のFで有限解を構成する。

各候補では `sections/head_linear_resolutions.tex` のhead前処理を最初に行う。一般の四頂点有向basic代数で第一Serre純粋性は単射加群のhead線形最小分解を強制するため、head条件の失敗はAS障害である。成功時は任意の右加群に縮約Ext表示を使えるが、成功自体は第一反復の純粋性を保証せず、Boolean例のExt²=7が反例となる。二進型校正では m*=2、内部次数の最小障害は7、dim Tor^E_{6,7}(S₂,DS₁)=1を確定した。元入力からの一括検証は `scripts/check_binary_first_failure.py` に置く。第二反復の残り全成分表や後続反復を増やさず、未知候補の認証・排除にこの方法を使う。

### graded分類の利用範囲と退化の制限

研究ノート `sec:period-one-atlas-transfer` に、有限な全ファイバー正則graded被覆が与えられた場合の
1周期indexed部分への移植を記す。通常の自己同型twistは付随Z代数では消え、
二窓 `(R,R)` の `GL4^3` 軌道飽和で正則な1周期部分を覆える。
外部分類の具体的な許容係数と証明の採用は、BASELINEの依存・確認・共有範囲に従う。
最小周期2・4の対象はこの移植の外に残る。

`regular_orbit_valuations.tex:thm:regular-orbit-valuations` により、多重安定な正則窓の
軌道閉包に別の正則同型類は現れない。従って全対象を一つの基底フィルトレーションで
1周期の正則対象へ落とす方針は採用しない。係数を動かす族の特殊化とは区別する。
すべての成分が1周期部分に交わるかという問いも、全被覆の前提にしない。

### 次数17解析の共通命題と適用範囲

具体的な継続点は選んだ課題カードを正本とする。以下は再利用する方法と障害である。
種数2の正規三次核では、弱五次面の円錐曲線鉛筆と
長さ4の導手代数内の長さ2部分代数への降下条件を用いた共通の判定道具を得た。
研究ノート `sec:genus-two-relative-plane-bundle` の相対切断束の補題から、
四入力が張る平面族の次数は1から5、評価の退化長は `5-e` となる。
`research/notes/genus_two_finite_conditions.tex` では一般入力切断上の三入力を
行次数 `(1,4)` または `(2,3)` の二行三列行列へ還元した。
正確な導手は `dim Q=4, dim A=2` の部分代数・階数条件で五型を一様に扱い、
線束の降下単元と `ω=P²/H` の整合性も保持する。
導手と線束関係だけでは `e=1` が残る明示反例があるため、これらの条件だけで低次数を排除しない。

`sections/sectional_seventeen_genus_two_common_criterion.tex` に、曲線上の十二行乗法の可逆性と
対称四行二次表示の同値を証明した。さらに正規化の逆像長は `4-rank N(x)+δ_x` 以下である。
実際の窓では `N(x)≠0` と種数差2により `e=1` を全導手型共通に排除でき、`2≤e≤5` となる。
`e=2` の鉛筆は、軸が階数一直線の枝と、一般階数2で全欠損が軸点に集中する枝へ分かれる。
後者では逆像因子は導手 `D` で、`H_C=ω_C²(D)`、`P_C=ω_C(D)⊗Θ`、`Θ²=ω_C` が必要。
`sections/sectional_seventeen_pencil_multiplication.tex` は階数2の等号枝の乗法を2×2まで還元する。
`research/notes/genus_two_pencil_examples.tex` は曲線・束・奇theta特性を固定した一族で、
可逆性が第三入力に依存することを厳密な行列式で示す。
縮約隣根付きA3/A4では、`sections/sectional_seventeen_common_plane_degree.tex` が
相対完全二次曲線と面上のCohen–Macaulay比較を与える。
二重直線も含め、導手・退化入力直線・垂直縮約値を除く逆像長はe以下。
垂直縮約値は四つ以下、e=2では二十印の上界が非鉛筆17・鉛筆19となり排除される。
`sections/sectional_seventeen_degree_three_fibres.tex` は残る別繊維・滑らかな中心で導手外の垂直値を二つ以下に抑え、
e=3の相対像を (3,1),(2,2) と表示する。三二次式の外部印は曲線成分を含め八以下なので、全印十九以下の矛盾を得る。
水平多重切断の正次数により全鉛筆も排除された。次数五は法一次係数で排除され、次数四は外部に必要な十二印が残余錐の上限十を超える。`sections/sectional_seventeen_normal_cubic_no_two.tex` と合わせ、**この窓の正規三次核は全て切断の正規化種数二を排除した**。

種数四・二重中心のDu Val核で得た両軸・中心分割・導手の議論は、`sections/sectional_seventeen_no_normal_cubic_kernel.tex:thm:sectional-seventeen-no-normal-cubic-kernel` に統合され、この限定窓の正規三次核は全て排除済みである。三・四特異点の旧課題へ戻らない。現在は非錐三次核の三数値行と二次核を区別し、具体的な局所継続点は選んだ課題カードを正本とする。
`sections/sectional_seventeen_plane_degree_coefficients.tex` の三次式 D と二つの五次式の共通因子による次数判定は計算道具として保持する。消えた種数二チャートの閉部分を再探索しない。
`sections/sectional_seventeen_kernel_block_lift.tex` は整八次入力像・非零行列式から二次行関係空間の次元四を必要条件とし、係数階数十なら対称表示の射影的一意性と十定数の対称化判定を与える。
別母数チャートの自由核関係行列 H により引戻しは H B H^t と一意に書け、B は三行対称六次式行列。基点外の階数・飽和小行列式を B で扱う。六次式係数は168個なので、未知数個数の削減と称さず、先に四次元行関係、次に対称化、最後に印条件を課す。
階数一軌跡を二十印そのものと同一視しない。
零接触の垂直根を圧縮するときも、同一繊維内の連結性を残す。

残る非錐の二次母線は平面次数3〜5である。一般母線が平面三次なら種数二で平面次数2〜3、種数三で2に限られる。空間三次では基点因子を除いた行列式と原積の飽和を用いる。 [相対分解と退化](../../sections/trigonal_relative_hilbert_burch.tex) [三次母線の判定](../../sections/trigonal_plane_singular_values.tex)
より広い構造課題は、小さい均衡表現による一隅の分離を証明して既存の一隅PI認識へ接続すること。
中心有限性や小さいPI指数を全対象に仮定せず、有限個の点加群があることからも推論しない。

## 研究の主経路

1. **全体のAS条件を認識する**：二窓の全反復条件を構造枝ごとに実効化し、既知の
   Frobenius有限条件、有限次数の排除、全次数のKoszul認証を区別する。
   構造定理を優先し、巨大な消去計算を最初から全空間へかけない。
2. **構造的な分類木を作る**：添字保持同型で不変なrank、テンソル分解、
   双対の中心・Nakayamaデータ、点/線スキームなどから枝を選ぶ。
   それぞれの切断条件と親枝の被覆（枝の和が親に等しいこと）を証明する。
   point scheme等は非完全不変量になり得るので同型の十分判定には使わない。
3. **枝ごとに正規形を与える**：有限型パラメータ空間、分母が非零という条件、
   特殊値、正則性、同型の残余群作用を明記する。
   一般パラメータの計算で零となった判別式の枝を捨てず、例外枝として記録する。
4. **同型を安く検査する**：計算の軽いGL不変量で候補を絞り、
   正規形の安定化群と許容変数変換を調べる。最後にだけ一般の
   二窓の同時基底変更を解く。既存の212未知数388式の四窓判定は補助として保持する。
   特徴量の不一致は除外証明となり得るが、一致だけで同型とはしない。
5. **特殊化を接合する**：パラメータの例外境界、他の正規形への基底変換、
   軌道閉包の包含、全正則locusにおける成分性を別々に証明する。
   ある族が別族の閉包に入っても、一般ファイバーの同型や成分一致を推論しない。
6. **証明されたデータから分類表を生成する**：本文の表を手入力の正本にしない。
   数学的証明がある枝だけ確定分類として表示し、未解決枝を明示する。

## 分類木と成果の最小単位

「1例」や「既知族」ではなく、**条件を持つ分類枝**を単位にする。
各枝に安定したIDを与える。少なくとも次の情報を管理する。

- 親枝と所属述語：親領域のどの部分を扱うか、選んだ不変量の同型不変性
- covering claim：親を子が覆うという主張、証明箇所、未証明ならその旨
- 正規形と基底：四窓の全関係式、パラメータ条件、分母、特殊値、入力源
- 正則性：全パラメータかgenericのみか、左右Koszul/AS証明、未解決除外領域
- 同型条件：必要条件と十分条件を分離し、許容変換と残余安定化群を記録
- 周期：最小周期1/2/4の証明された領域と判定不能領域を分離
- 交差と退化：他の枝への同型・包含・特殊化、正則性維持の条件と証明
- 検証：論文の定理ラベル、再現用入力・コード・証明書、文献と新規性の状態

状態は一つの「完了フラグ」にせず、
**構成、AS正則、被覆、同型必要十分、境界接合、周期、文献照合**
を独立の証明義務とする。ある族の全ファイバー正則性や一般周期を証明しても、
その族による親領域の被覆や成分最大性は別に確認する。
判定済みの対象領域と、完全な成分・特殊化の記述を混同しない。

親枝の被覆は機械的な件数合計ではなく、数学的に
（親の各点はいずれかの子に属する）と証明する。
兄弟枝は重なってもよい。その場合は交差と同型条件を記載する。
分類木は包含・特殊化の有向グラフとは別に管理する。

## 各幾何的制約の参照

以下は各定理を発見するための索引である。強い後続定理がある場合は、
結果IDまたは正本の定理ラベルから現在の仮定・結論を確認する。
新しい成果紹介をここへ順次追記せず、該当レコードと本文を更新する。


被約四辺有限標準正則窓・整反対八次・余因子横断次数十七で、三次核は非錐に限られる。母線入力次数と正規化種数の必要数値候補は (2,2), (3,2), (3,3) の三行である。各行の実現性は未決である。 [両行の排除](../../sections/genus_three_conic_pencil.tex)

固定三組で非巡回方向を小行列式スキームとして計算できる。古典的な長さ評価の適用、単一印からの反対対称性、反対階数別の全次数認識との接続条件は [方向スキーム](../../sections/finite_noncyclic_direction_scheme.tex) にまとめた。

空間三次母線の全Smith型を含む次数包絡と、平面三次像に退化する場合の二十印計数は [相対分解](../../sections/trigonal_relative_hilbert_burch.tex) と [二十印の制約](../../sections/trigonal_quadratic_mark_conditions.tex) にある。

任意の三組の有限階数一切断から、四辺有限補完の隣の切断に生じ得る非巡回方向を、接触因子の長さとスカラー点の線型包で制約できる。入力切断が空となる非空開集合も含む。 [一般三組の接触因子](../../sections/finite_adjacent_rank_one_sections.tex)

種数三で全退化像が余階数一の平面三次なら、次数二の固定二次曲面鉛筆は基底上の十一印と両立せず、三式の次数は (3,3,5) または (3,4,4) に限られる。[固定サイクルによる排除](../../sections/trigonal_quadratic_mark_conditions.tex)

平面二次像と階数二評価での比較余核は一本の直線に支えられ、その捩れと階数を決定した。行列式の台が一点なら階数二評価は不可能である。

被約四辺有限で一般可逆な全二次反対根を持てば、次数四以下の被約曲線上の印は次数の三倍以下である。十印を含む二次式のベクトル次元は二以下で、種数三の混合退化での次数制約にも適用できる。[低次数曲線と十印](../../sections/finite_ten_mark_quadrics.tex)

九印を含む三次元の二次式空間は固定三次曲線を基底とする。種数三・一般空間三次で退化による除外上界が五なら、(2,3,5),(2,4,4),(3,3,4) のみが残る。

種数三の一般空間三次母線では水平縮約印と旧比較直線で全評価退化の候補を七組へ絞った。[七組への帰着](../../sections/trigonal_horizontal_mark_exclusion.tex)

反対階数十一以上・全中央支持四では単純印がなくても局所 Hilbert 関数の最大値で重み付けした点間 Ext 次数は三以下となる。[局所点環の上界](../../sections/finite_marked_hilbert_contact.tex) · [有限接触の行列式](../../sections/finite_slice_contact_compatibility.tex)

種数三の一般空間三次母線で二本の次数二式を固定割線上の印数により排除した。残る六組と七損失時の鎖を [水平縮約と固定割線](../../sections/trigonal_horizontal_mark_exclusion.tex) に記す。

種数三の三つの平面二次退化では、[シジジーの母線模型](../../sections/trigonal_binary_norm.tex) が三つの固有二重点を指定する。一般の四辺有限・全中央支持四では、[接平面の八点](../../sections/finite_marked_hilbert_contact.tex) が点対応の射影線型性を検査し、[点加群の直交補](../notes/point_serre_test.tex) は全次数認識に残る対象を与える。

標準有限 Frobenius 四窓の全次数認識は[全経路写像の四錐](../../sections/complete_arrow_return_test.tex)で必要十分となる。有限点枝の九成分への削減と有理数例は[点加群の左右解消](../notes/point_serre_test.tex)にある。種数三の鎖では[有理五次鉛筆の平面三次模型](../../sections/trigonal_horizontal_mark_exclusion.tex)、三つの二次退化では[三中心の共線条件](../../sections/trigonal_binary_norm.tex)まで検証した。

同じ中間直線で旧核成分の有限直像と照合して (2,3,4) を排除した。種数三・一般空間三次の必要次数は全退化を通じて五組、次数二は三つの単純平面二次像の場合に限る。

全窓に対する[先頭二辺の必要十分条件](../../sections/complete_arrow_return_test.tex)は左右正則性を二対象の全反復に帰着する。種数三の次数二関係に対する[直像と三つの二重直線](../../sections/trigonal_binary_norm.tex)は、三つとも非被約の場合に非平衡模型を排除する。

同じ印と七中心の照合で (2,3,3) の平衡模型全体を排除した。次数二の残りは非平衡分裂 (3,5) かつ少なくとも一つの被約特殊二次像がある場合に限る。

種数三の一般空間三次で e=9 全体が消えた。一般の階数一二割線に五次鉛筆の議論を拡張し、非平衡模型を排除した結果、残る母数次数は四組である。[証明と四組の表](../../sections/trigonal_binary_norm.tex)

残る (3,3,3) へ進み、e=7 の[一点の生成不足とシジジー分裂 (4,5)](../../sections/trigonal_three_cubic_relations.tex)を証明した。

七退化上界の[特殊平面三次の直線鉛筆](../../sections/trigonal_three_cubic_relations.tex)で、直線因子の重複度から固有母線上の底点列を決定した。三因子なら長さ三の指定印は八個以上である。

七退化上界の[二十印の等号と共通割線](../../sections/trigonal_three_cubic_relations.tex)で、二つの水平縮約と階数二の割線を強制した。一般認識では[全量子多項式窓の二錐の実濾過](../../sections/complete_arrow_return_test.tex)を構成した。

種数三・一般空間三次で[三本の母数三次関係を全排除](../../sections/trigonal_equal_cubics_exclusion.tex)した。残る三組の各評価像とシジジー次数を同節末の系に記す。一般認識の[正規旗上の二錐実濾過](../../sections/complete_arrow_return_test.tex)は四つの有限型加群族による。

三組の[入力一次行列と特殊平面因子](../../sections/trigonal_linear_fibre_detector.tex)で全ての有限母数繊維長を検出できる。補正前の六行四列と実窓の六関係の一致は未決である。

三組の[有限直像と Fitting イデアル](../../sections/trigonal_intrinsic_fitting.tex)を全有限入力で決定した。原像と実窓の比較自体が失敗する例外台での差は未決である。

残る三組の[有限繊維長の比較](../../sections/trigonal_conic_fibre_orders.tex)と[八次式を除いた余因子のスキーム](../../sections/trigonal_octic_residual_jets.tex)。旧導手・縮約値の外では特別な母数の点ジェットは互いに交わらず、入力へ閉埋め込みされる。

四辺有限の[二次双対による全次数認証と Ext による限界](../../sections/dual_plane_colon_certificate.tex)。種数三の三組には[正方表示](../../sections/trigonal_octic_dual_square.tex)と[旧導手・分裂・逆母線模型](../../sections/trigonal_old_conductor_and_splitting.tex)を適用する。

種数三・一般空間三次の $(3,3,5)$ は実窓の二十印に反するため排除した。現行の必要次数は $(3,3,4),(3,4,4)$。

四辺有限窓の[通常の双対 Koszul フィルトレーションの存在判定](../../sections/dual_koszul_filtration_decision.tex)は正次元方向を許す。否定時の全次数 AS 認識は別課題である。残る二つの種数三模型には[固定列の零集合と六印条件](../../sections/ternary_symmetric_kernel_columns.tex)を使う。
三変数の場合の六印条件と反対側の三次補間を合わせると、実窓の固定列は全て四変数を必要とする。
この認証領域は四辺有限 Frobenius 窓の有限型族内で特殊化に閉じ、安定化は族全体で有限回である。

残る二組の[旧偏極関係鉛筆の一般階数と零化点の曲線](../../sections/trigonal_old_relation_pencil_rank.tex)。退化の総重複度が三なら、固有直線外の少なくとも二印を退化元の入力核が担う。
固定列の写像の次数は $4-d$ で、一般の逆像は二元形式の根と線型方程式から復元できる。

退化総長三で残る[二つの Smith 型と両側の指定印](../../sections/trigonal_paired_mark_axes.tex)、[固定列の明示逆](../../sections/trigonal_fixed_column_inverse.tex)。一般窓では[点主商の直交圏と二位置加群による各段の判定](../../sections/dual_point_perpendicular.tex)。

[旧スクロールの三残余単位](../../sections/trigonal_no_gap_scroll_contacts.tex)、[六印の直線対応とモノドロミー](../../sections/trigonal_six_matched_and_branch.tex)、[三核点を占める印](../../sections/trigonal_three_distinct_kernels.tex)、[一般の短い加群による濾過の障害](../../sections/dual_short_syzygy_restriction.tex)。

残存三行の[正規化環の最小自由分解と導手の次数・種数](../../sections/trigonal_old_normalization_presentation.tex)、[乗法・正規性による有限検査](../../sections/octic_normalization_algebra_recognition.tex)、[三つの単純不一致印と一意な縮約母線](../../sections/trigonal_three_simple_conductor_fibre.tex)。

残存三行の[導手五次式による復元、残余三次曲線と種数三の一般入力の全中心排除](../../sections/octic_quintic_adjoint_reconstruction.tex)。

種数三の[必須の第一近接中心と長さ二の旧繊維](../../sections/octic_dual_cubic_cluster.tex)、[全固有八点の排除](../../sections/octic_eight_proper_double_fibre.tex)、[制約前の二十八成分](../../sections/octic_eight_conductor_grassmannian.tex)、[種数二の随伴鉛筆の全特殊値](../../sections/octic_genus_two_multiplication_pencil.tex)、[非点四位置加群による有限行列旗](../../sections/dual_balanced_four_site_flags.tex)。

残余二点は旧特異直線上の固定列の点の完全繊維で、三単純不一致配置は排除された。一般窓では[四元群の捻りによる直既約な非点型行列旗](../../sections/dual_klein_matrix_flags.tex)を得た。

種数三の[固定入力あたり高々八行列、残余二行評価・共通割線と二十印検査](../../sections/octic_old_centre_linking_pairing.tex)、種数二 $(r,g)=(3,2)$ の[全固有中心の排除](../../sections/octic_genus_two_cubic_ruling_proper_centres.tex)。

[種数二の両行における必須近接・追加縮約および旧繊維制約](../../sections/octic_genus_two_distinguished_proximities.tex)。一般有限窓の[両側乗法によるシジジー曲線の自己同型と全次数例外集合](../../sections/dual_balanced_syzygy_parameter_curves.tex)。

[固定可換二次完全交叉上の全平衡線型階数二加群とその特殊化](../../sections/dual_complete_intersection_balanced_classification.tex)。[一辺から全対称 Clifford 枝を検出する線型延長](../../sections/dual_one_ci_edge_prolongation.tex)。[種数二全固有配置の複数縮約](../../sections/octic_genus_two_distinguished_proximities.tex)。

[固有六中心での旧中心の逆算と二重ジェット](../../sections/octic_genus_two_proper_inverse_centres.tex)、[入力八次からの模型復元・逆行列の個数上界](../../sections/octic_genus_two_intrinsic_proper_models.tex)。

[二重退化母線から自己双対層を復元する四行一次鉛筆、対称二次表示の四次例外式と有理標本](../../sections/octic_double_defect_symmetric_pencil.tex)。

[種数二の二重退化八次の固定印による全母数排除](../../sections/octic_double_defect_fixed_marks.tex)。[三層加群による有限 Frobenius 判定と座標平方零の符号次数障害](../../sections/dual_one_ci_residual_module_converse.tex)。

[固有二重退化族の排除](../../sections/octic_proper_double_defect_input_exclusion.tex)、[種数二の六固有中心全体で高々二十四旧行列](../../sections/octic_mixed_residual_plane_pencil.tex)、[残余窓の最小周期](../../sections/dual_one_ci_residual_period.tex)、[残余加群の全次数線型判定](../../sections/dual_one_ci_residual_clifford_linearity.tex)。

[指定辺が可換完全交叉の残余窓の全次数判定](../../sections/dual_one_ci_residual_period.tex)。対称な隣接二位置を交換すれば反対階数は六で、四辺有限なら有限 Frobenius 条件だけで全次数正則である。

[接平面の四次式検査と十五次元成分の指定一辺への双有理写像](../../sections/finite_edge_contact_quartic.tex)、[一般の可換完全交叉辺と五標例の正則延長](../../sections/dual_one_ci_generic_clifford_rigidity.tex)、[四平方辺の唯一の正則延長](../../sections/dual_one_ci_boolean_as_rigidity.tex)。

[十九点補間による接四次式の一意性](../../sections/single_edge_marked_cubic_interpolation.tex)、[一辺の正則延長を判定する余次元十五の局所方程式](../../sections/single_edge_contact_local_equations.tex)、[次数二十の曲線による反転までの復元](../../sections/single_edge_subcanonical_curve.tex)、[非被約完全交叉辺の二つの境界](../../sections/nonreduced_ci_boundary_contact.tex)。

[行列式を指定した一辺の特殊化と Clifford 枝の除外](../../sections/single_edge_quot_specialization.tex)、[射影枠を用いる族の復元と階数十への特殊化](../../sections/single_edge_relative_frames.tex)。

[指定 Clifford 点の完備変形環、十四次元成分と近傍全点の正則性](../../sections/clifford_complete_deformation.tex)、[二通りの graded 表示とその変形](../../sections/clifford_period_roots.tex)、[五標辺での正則延長の必要十分条件と三次接触障害](../../sections/five_frame_contact_obstructions.tex)。

[四辺有限な最小次元成分の一意性](../../sections/clifford_complete_deformation.tex)、[一辺の接触条件の微分による全成分の選別と四次式鉛筆の個数上界](../../sections/finite_edge_contact_tangent_bound.tex)。

[量子点への特殊化、四次巡回商による全接次元と二成分が交わる局所環](../../sections/four_cycle_quantum_component_germs.tex)。

[可換窓の六つの形式枝と可変族の量子極限二類](../../sections/polynomial_window_poisson_components.tex)、[階数二曲線からの四次式の復元と反転窓の有理五次曲線判定](../../sections/submaximal_curve_double_quartics.tex)。

[楕円反転枝の全四次鉛筆・四分岐と九十例外値](../../sections/elliptic_octic_curve_determinant_pencil.tex)、[多項式微分 Ore 拡大の全係数での添字保持同型](../../sections/polynomial_pullback_component.tex)、[可換窓を通る六成分の正確な次元](../../sections/polynomial_window_poisson_components.tex)。

[可換窓近傍の六成分全体での全次数正則性と量子商像の正規化](../../sections/polynomial_all_degree_open.tex)、[楕円鉛筆の二十印のモノドロミーと曲線の射影自己同型](../../sections/elliptic_octic_curve_determinant_pencil.tex)。
