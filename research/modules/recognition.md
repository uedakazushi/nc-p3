# 全次数AS認識と証明書

2026-12-15 / v42。閲覧案内。既存認証への外部一般定理の適用は下記ノートに区別する。

## 全点判定

[全次数の認識](../../sections/global_as_orbits.tex) では正次元の有限アトラスと、有限辺の二検査の和を接続した。全体の一様bar打切りの存在と探索法を得た。以下の個別認証の適用範囲はそのまま区別する。

## 扱う問い

与えた二窓・有限Frobenius候補が全次数で正則となる条件と、その条件を実際に証明する方法を扱う。有限次数の計算、全反復への帰着、全次数の認証を区別する。

| 入口となる結果 | 正本 |
|---|---|
| 全四窓の隣接条件 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.76。後続作用の階数は8以上かつ非全射、幅五で第三段か第四段の微分が必要 |
| 中心元と非周期認証 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.74、v0.75。標準AS四窓 $S(1,2,3)[z]$ で三文字に制限した中心元の冪を固定次数に戻す。各冪の線型系の不整合と幅 $3mP$ での安定核の二種類の点列が必要 |
| 四窓の余核の次元と係数の捩れ | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.88。二つのHilbert上界で初回幅と初めて非線型になる段を区別する。一般点が標準ASの被約曲線と曲面でそれぞれ一因子、二因子の係数の捩れを使える。 |
| 片側の第三段とBetti数 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.92。片側相対完全性の下では、閉点の片側の第三段のホモロジーの合計有限次元性で標準AS性を判定できる。曲線では零化イデアルの第一Torだけで足りる。標準AS点の閉包では持上げ条件の下で非標準ASなら単純のBetti数が少なくとも四次増大。 |
| 全幅の平坦性と非正則点 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.91。四窓の標準AS性は片側相対完全性と係数の関係加群の片側有限表示に同値。滑らかな曲線では一様化元の零化イデアルを調べる。相対完全性の下、非標準AS点の左右各側に失敗が残り、曲線なら初回幅に四を加えた長さの連続消滅はない。 |
| 閉路からの開性条件 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.72。相対両側次数付き coherent 性の下で、幅 $4a$ の閉路の $3a$ 次元部分空間を使う開性の十分条件。必要な無限個の幅での検証は未完。 |
| 有限表示と周期解の反例 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.71。四窓の初回障害を61生成元の加群で検出する。正則な S(1,2,3)[z] は全周期・全有限補助次元の三文字解を持たない。位置ごとの階数上界を指定した認証は有限判定できる。 |
| 三文字の縮約 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.69。内部次数四まで検査済みの安定な二次14641型四窓で、非零スカラーによる全次数認証の有無は初期30変数と20次逆行列の八段の計算で判定できる。全AS窓での成功は未証明。 |
| 四窓の初回障害 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.66。滑らかな二次14641型の族で初回失敗成分の余次元が三以上なら、生成点での右Koszul障害は第二段から連続する。通常の相対両側Noether性があれば基底次元任意で開性と一様有限検査次数の存在を得る。 |
| 一辺のトレース三次式 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.65。安定化群の第一位置の跡零リー代数で三乗の跡が恒等的に零でなければ、全標準AS延長の軌道閉包が最小周期一に会う。 |
| 一辺から二重みを検出 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.64。一つの六関係空間での線型条件と二次式から二重み定理へ帰着。1+3なら全標準AS延長が最小周期一。 |
| 軌道閉包と非安定な全四窓の認識 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.63。標準ASのアフィン軌道閉包は全て標準AS。非安定域では二次性と切断階数、純関係の不在、点対応の両射影でAS性と成分の交叉の非空性を有限判定。正次元の点対応も含む。安定点と W/B 被覆は別に検査する。 |
| 二位置の同時半安定性と行列環による延長判定 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.62。標準ASでは片側二平面への交わりは高々一次元でアフィン軌道閉包の全切断階数が保たれる。直交性と部分トレースの条件下で、六平面から標準ASへの延長を16次元の積と中心で判定し、最小周期も一辺で検査する。 |
| 量子三表と周期1非交叉成分の一辺での検査 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.59。全標準AS窓で量子点への退化は第一辺の軌道閉包で判定できる。周期1非交叉成分なら第一辺の像の閉包は量子型に会わない。点対応に平面を含む一辺は仮定の下で三次の階数だけで判定できる。 |
| 各辺の片側安定性と二窓同型 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.57。全標準AS窓で各辺の片側安定性を得る。二平面での上界は上段の結果が強める。中央の射影行列一つで二つの60行16列行列の階数を検査し、両端を復元する。ASの全対象認識は別に残る。 |
| 一辺からの復元と周期表示の特殊化 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.55。全標準AS窓を含む開部分で、一位置の射影基底を固定した商を構成。二位置指定なら一辺への射は準有限不分岐。単純点なしでも次元差30。安定点では移動同型が元の格子に延びる。多安定点と指定根には格子の選択に注意。 |
| 量子に流入する三表の閉包での一括判定 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.47。一般点が周期二の表示を持たない候補成分と三表閉包とのAS交叉は、Walsh成分内の原始四乗根の一軌道への所属で決まる。共通の有限検査が存在し探索可能。閉包外の交叉は残る。 |
| 多項式窓の六成分の交叉と孤立例の変形 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.45。中心二文字と二変数の二次式による交換子で、六成分に共通する非可換な二同型類を認証。孤立splitの一つの通常表示には内部次数 −1 の二次変形がある。 |
| 最大階数と二平面分解 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.44と内部の全標準AS窓の辺の定理。有限Frobenius候補の射影安定化群が階数三なら、AS iff 各辺に非零の純テンソル関係なし iff 量子点。二平面分解は恒等成分の共役を除いて順序付き六通り、順序なし三通り以下。 |
| 量子点を通る成分の周期 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.42。一般最小周期四の成分が会える量子点は全て同じ原始四乗根の面値を持つ一軌道のみ。相異なる・単一対・三面一致では全候補内の一周期かつKoszulな開近傍がある。孤立split成分の閉包には量子点がない。 |
| AS成分の連結分割 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.40。既存の孤立五成分と四つの接続点から、全AS部分は少なくとも六連結成分。既知十七成分のAS部分の和は六〜八で、残りの交叉は三ブロック間のみ。全被覆は未解決。 |
| 四超平面と一周期化 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.38。四次形式の零制限と左右乗法の幅一単射を満たす H では K∩H=U₇∩H、全正例は最小周期一。U₆ まで残る負例は A⁵/μ₃。最初の一本からの有限探索で H を扱える。 |
| 四交換子の周期一表示と有限入射 | [外部認識ノート](../notes/as-decidability-recognition.md)の固定v0.36。四周期の境界を自己同型で閉じて同じ六関係に移せ、独立な交換子関係が四本以上なら、14641完全対合の下でAS iff dim A₄=35。入射像内の最適bar次数四。一般のindexed表示は別途扱う |
| 四直線cycleへの全通常graded持上げ | [as-decidability認識ノート](../notes/as-decidability-recognition.md)の固定v0.35。S□=k[x₁,x₂,x₃,x₄]/(x₁x₂,x₃x₄)への全六関係候補は、双対の四次14641と全最高対合でAS iffを認識する。中心rank2層も正則正規二切断が強制される。全indexedへの一般化ではない |
| 任意可換(2,2)CIの中心交叉層 | 同ノート、`cfr-ci-central-intersection-recognition`。双対の切断平面Fが標準二次中心と交わるなら、四次Frobeniusから第二切断のnormal/regular性を回復する。Clifford形式の全正階数に適用でき、中心rank2の一般pencilでは四次元数条件も使う |
| 相対Noether性からのKoszul開性 | 同ノート、`thm:sno-koszul-open`。相対双対が基底上strongly right Noetherianなら有限flat層別化から開性・一様cutoffを得る。曲線基底では通常の相対right Noether性で足りる。fiber・stalk・実際の開近傍を区別し、全対象への仮定の追加はしない |
| 切断代数とSerre反復の基準 | [cut_serre_criterion.tex](../../sections/cut_serre_criterion.tex)、`thm:cut-serre` |
| 全矢の二錐を使う認証 | [complete_arrow_return_test.tex](../../sections/complete_arrow_return_test.tex)、`thm:two-full-arrow-cones-all-windows` |
| 入力のhead前処理 | [head_linear_resolutions.tex](../../sections/head_linear_resolutions.tex) |
| 任意次元の逐次正規認識と純平方窓への適用 | [as-decidability認識ノート](../notes/as-decidability-recognition.md)。全二項係数型Frobenius双対、各途中商の幅1正規性、独立な最終Koszul商と標準級数から、全段のKoszul性・正則性とambientのAS性を得る。非被約CIの次数保存は自動、被約枝には平方判定を使う。純平方の既存適用を保持し、新しい全成分被覆とはしない |
| 四重直線商の全六関係候補の有限認識 | 同ノート。Rᵢ⊂Qᵢを満たす全候補で、146410型Frobenius双対と、PBW・左右Koszul性を伴うAS4性が同値。核の正規性・横断性・周期性は不要。全AS持上げの存在域はδ一定で、固定有限周期の入力には幅5の有効な有限判定を与える |
| 四重直線の全Ore表示と全indexed同型 | 同ノートの外部v0.31入力。`flclass-complete-indexed-classification` は量子、対称、二導分、一導分の値域階数2・1、残る中心曲率二類の六行を非交和として与える。一導分の曲率軌道と無標識同型、全枝間分離、Jordan・中心平方曲率の重複除去を含む。導分単独の一覧はCLOR14の既知分類。対称族のindexed類A¹⊔4点と選んだgraded模型の類A¹⊔6点は区別する |
| 一導分模型の有限同型判定 | 同ノート、外部 `fri-indexed-graded-rigidity`、`fri-effective-isomorphism-test`。可換導分対階数0・1の全族では、任意indexed同型は位置別スカラーを除いて通常graded同型となる。平方値域条件を保持し、可換超平面の保存を仮定せずEuler補正と別基底の例外を処理する。同型の存在は(Sym²G)Δ=aΔ′Gの18等式とa det G≠0に同値 |
| 二重二次曲線の任意束列と標準六関係の認識 | 同ノートの固定外部v0.32入力。`rdp-section-presentation`、`rdp-dual-pbw` は任意の両側束列に八関係と双対のPBW基底を与える。`rdp-canonical-lift` は指定六関係A(d)のAS性をd一定・全三次元数20と同値にし、不一致位置では16とする。任意の六次元関係空間の認識ではない |
| 全一定差分の二重二次曲線への通常graded持上げの四次認識 | 同ノートの固定外部v0.34。`rnc-all-stationary-lifts-recognition`は全dでE=A!の次数0–4の14641と全最高次数対合をAS4の必要十分条件とする。E₅=0・正規性・Koszul性は結論。`rnc-locally-closed-as-locus`はA¹×Gr(2,8)上の有効局所閉性、`recognize_commutative_ribbon_lift.py --difference d`は有理入力の厳密判定器 |
| 全定常ribbonでh=Y²を殺す二切断 | 外部 `rcc-complete-h-cut`。第二切断W²+uW+vのAS条件はdu=0、u∧v=0。非零dの他の中心方向は`rnc-central-line-recognition`で認識し、純P₂型と混合型を尽くす。任意indexed・非定常持上げは未決 |
| 二重二次曲線双対の正規零化子法の障害 | 同ノート、外部 `rdo-prime-normal-obstruction`、`rdo-exact-center`。一定差分双対D_dは全中心k[Y²,W²]上自由階数16の素環で、通常の非零正規冪零元は全次数で存在しない。差分零ではindexed平方零正規一次族もない。二切断後の有限Frobenius商には新しい正規元が生じ得る |

被約三成分を巡回する例は、exact graphと両射影の速いminor条件19/20を満たしてもH₃,₅≠0となる。一般dの認識では幅1単射性は三次の商次元から自動で、双対の逆順正規列と全Hilbert等式がKoszul持上げを支える。双対の次数四以下だけを入力する旧弱形式は、単独では一般dのAS性を結論しない。

四重直線では有限Frobenius対合が二変数関係の階数と非退化性を強制し、三次剛性と四つのPBW重なりから全次数のAS性を得る。高い二変数関係階数や一次零因子を持つ層は、この商クラスの未解決残余ではない。交代する係数表示も一周期化できる。商自身の二移動条件P₊∪P₋よりAS持上げの対角条件は厳しく、対角外は正規核を指定しない候補そのものから排除できる。全持上げの逐次Ore表示が得られ、各模型のstrongly noetherian・Auslander regular・Cohen–Macaulay・domain性も従う。一般AS4の仮定へこれらを追加しない。外部分類は、ある四重直線商を持つ対象の、指定商・核・二変数部分を忘れたindexed同型類の集合を尽くす。一般AS4の全被覆、各nc-p3成分への所属・交叉、各同型類に対する指定商写像の存在・分類、モジュライのスキーム構造・退化を完成したとはしない。

分類本体の `sections/global_component_coverage.tex` にある `thm:fourfold-line-cubic-recognition`、`thm:fourfold-line-all-as-lifts-period-one`、`thm:fourfold-nonsymmetric-quantum-stratum` を保持する。幅3認識、非可換非対称の六母数・κ_bin分類、量子成分への所属は内部の現行成果であり、外部の曲率軌道・indexed剛性・全枝間分離を追加の入力とする。κ_bin=ab/g²（非可換非対称枝）とκ（可換階数2の曲率）を混同しない。後者は選んだ正規化表示の商でκ=−δとなる。既知十七成分被覆は固定graded分類を追加したnc-p3側の結論として保持する。全分類表の内部本文・成果台帳への組込証明は未完であり、この外部入力欄の更新を内部分類の完了として扱わない。一般定理の正本・厳密計算はas-decidability側に置き、数学的証明、独立点検、計算、未実施の形式証明、新規性の未確認をノートで区別する。

二重二次曲線では、内部 `sections/ribbon_and_graph_recognition.tex:thm:conic-ribbon-as` の分裂・Picard群・交互二束のKoszul認証と基点自由鉛筆のAS構成を保持する。外部v0.32は任意束列の明示双対と特定の六関係持上げの三次障害、普遍双対上での正規零化子法の限界を追加する。定常標準模型はd=0なら多項式環、d≠0なら既知のhomogenized U(sl₂)であり、新しいAS族とはしない。外部v0.34は全一定差分の通常graded持上げで、四次までの14641と全対合から正則正規列・Koszul性を回復する。非零dの混合型はκ≠d²/4でAS正例となり、d=1では次数一中心零なので斉次化U(sl₂)とgraded同型でない。任意indexed・非定常持上げ、全graded/indexed同型、既知成分との全照合、任意の位置依存高次正規族は未完である。内部鉛筆構成とA→Sの持上げでは双対化の向きも異なる。

定理の仮定・結論と、使用する計算の入力条件を正本で確認する。有限型性や4周期性だけから、一様な有限判定次数を仮定しない。

## 現在の仕事の選び方

現行STATEの対象から一つの候補または一つの認証原理を選ぶ。通常の双対線型イデアル濾過が使えない対象では、同じ失敗を繰り返す前に、現行ノートの障害と課題レコードを確認する。失敗が構成法だけの失敗か、対象そのものの排除かを区別する。

結果は「全次数を証明して認証」「有限障害で排除」「未決定」を保つ。必要な入力・証明書と実行範囲を同じ成果に結び付け、全ての検算を毎回走らせない。候補が属する領域の確認は[被覆と有限辺](coverage.md)へ進む。

分類本体の `sections/global_component_coverage.tex:thm:fourfold-line-cubic-recognition` は指定S(δ)の全候補に対する幅3の必要十分条件を与える。純二変数関係が一本で非退化、各三次元数20を課す。外部Frobenius零化子商が必要性を与え、PBW変形で完全対合を回復して十分性を証明する。固定周期のAS軌跡はこの開領域内の64×48挿入行列の全45次小行列式で閉となる。`verify_fourfold_line_cubic_recognition.py` はQQ候補の包含・全位相・三条件を厳密に判定する。外部v0.30の `fcf-cubic-as-recognition` と `fcf-locally-closed-as-locus` は全Ore表示を使う独立の証明であり、既存の内部定理と併せて保持する。外部の幅5認識を保持しつつ、この商クラスでは双対四次・五次・対合を入力から除ける。他の商や一般Frobenius候補へは適用しない。
