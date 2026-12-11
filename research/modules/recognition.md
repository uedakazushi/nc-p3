# 全次数AS認識と証明書

2026-12-11 / v8。閲覧案内。既存認証への外部一般定理の適用は下記ノートに区別する。

## 扱う問い

与えた二窓・有限Frobenius候補が全次数で正則となる条件と、その条件を実際に証明する方法を扱う。有限次数の計算、全反復への帰着、全次数の認証を区別する。

| 入口となる結果 | 正本 |
|---|---|
| 切断代数とSerre反復の基準 | [cut_serre_criterion.tex](../../sections/cut_serre_criterion.tex)、`thm:cut-serre` |
| 全矢の二錐を使う認証 | [complete_arrow_return_test.tex](../../sections/complete_arrow_return_test.tex)、`thm:two-full-arrow-cones-all-windows` |
| 入力のhead前処理 | [head_linear_resolutions.tex](../../sections/head_linear_resolutions.tex) |
| 任意次元の逐次正規認識と純平方窓への適用 | [as-decidability認識ノート](../notes/as-decidability-recognition.md)。全二項係数型Frobenius双対、各途中商の幅1正規性、独立な最終Koszul商と標準級数から、全段のKoszul性・正則性とambientのAS性を得る。非被約CIの次数保存は自動、被約枝には平方判定を使う。純平方の既存適用を保持し、新しい全成分被覆とはしない |
| 四重直線商の全六関係候補の有限認識 | 同ノートv7。Rᵢ⊂Qᵢを満たす全候補で、146410型Frobenius双対と、PBW・左右Koszul性を伴うAS4性が同値。核の正規性・横断性・周期性は不要。全AS持上げの存在域はδ一定で、固定有限周期の入力には幅5の有効な有限判定を与える |
| 四重直線の全Ore表示と枝内同型 | 同ノートv7。全持上げを量子/Jordan積、対称三係数族、可換導分階数0・1・2の表示で尽くす。対称族のindexed類A¹⊔4点と選んだgraded模型の類A¹⊔6点、可換階数0の三類・階数2のκ²分類を与える。階数1と全枝間の同型は未完。非可換非対称のδ=0・六母数表示・κ_bin分類は内部の既存定理と重なる独立証明として扱う |

被約三成分を巡回する例は、exact graphと両射影の速いminor条件19/20を満たしてもH₃,₅≠0となる。一般dの認識では幅1単射性は三次の商次元から自動で、双対の逆順正規列と全Hilbert等式がKoszul持上げを支える。双対の次数四以下だけを入力する旧弱形式は、単独では一般dのAS性を結論しない。

四重直線では有限Frobenius対合が二変数関係の階数と非退化性を強制し、三次剛性と四つのPBW重なりから全次数のAS性を得る。高い二変数関係階数や一次零因子を持つ層は、この商クラスの未解決残余ではない。交代する係数表示も一周期化できる。商自身の二移動条件P₊∪P₋よりAS持上げの対角条件は厳しく、対角外は正規核を指定しない候補そのものから排除できる。全持上げの逐次Ore表示が得られ、各模型のstrongly noetherian・Auslander regular・Cohen–Macaulay・domain性も従う。一般AS4の仮定へこれらを追加しない。全AS4被覆、可換階数1の同型と枝間の全重複、各成分への所属・交叉は未完である。Jordan積が可換階数1表示も持つ実際の重複を保持する。

分類本体の `sections/global_component_coverage.tex` にある `thm:fourfold-line-cubic-recognition`、`thm:fourfold-line-all-as-lifts-period-one`、`thm:fourfold-nonsymmetric-quantum-stratum` を保持する。幅3認識と量子成分への所属は内部の現行成果であり、外部の全Ore標準形・対称枝・可換階数0/2分類を追加の入力とする。κ_bin=ab/g²（非可換非対称枝）とκ（可換階数2の曲率）を混同しない。後者は選んだ正規化表示の商でκ=−δとなる。既知十七成分被覆は固定graded分類を追加したnc-p3側の結論として保持する。一般定理の正本・厳密計算はas-decidability側に置き、数学的証明、独立点検、計算、未実施の形式証明をノートで区別する。

定理の仮定・結論と、使用する計算の入力条件を正本で確認する。有限型性や4周期性だけから、一様な有限判定次数を仮定しない。

## 現在の仕事の選び方

現行STATEの対象から一つの候補または一つの認証原理を選ぶ。通常の双対線型イデアル濾過が使えない対象では、同じ失敗を繰り返す前に、現行ノートの障害と課題レコードを確認する。失敗が構成法だけの失敗か、対象そのものの排除かを区別する。

結果は「全次数を証明して認証」「有限障害で排除」「未決定」を保つ。必要な入力・証明書と実行範囲を同じ成果に結び付け、全ての検算を毎回走らせない。候補が属する領域の確認は[被覆と有限辺](coverage.md)へ進む。

分類本体の `sections/global_component_coverage.tex:thm:fourfold-line-cubic-recognition` は指定S(δ)の全候補に対する幅3の必要十分条件を与える。純二変数関係が一本で非退化、各三次元数20を課す。外部Frobenius零化子商が必要性を与え、PBW変形で完全対合を回復して十分性を証明する。固定周期のAS軌跡はこの開領域内の64×48挿入行列の全45次小行列式で閉となる。`verify_fourfold_line_cubic_recognition.py` はQQ候補の包含・全位相・三条件を厳密に判定する。外部v0.30の `fcf-cubic-as-recognition` と `fcf-locally-closed-as-locus` は全Ore表示を使う独立の証明であり、既存の内部定理と併せて保持する。外部の幅5認識を保持しつつ、この商クラスでは双対四次・五次・対合を入力から除ける。他の商や一般Frobenius候補へは適用しない。
