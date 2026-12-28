# 主原稿と証明の構成

[主稿](nc-p3.tex) 第1節の[十七成分の名称と記号](../sections/component_names.tex)に各名称、別称と由来をまとめた。[倍率と係数の照合](../sections/ternary_direct_cover.tex)も参照。ファイル名・定理ラベルは引用のため維持する。

2026-12-28 / 数学版3745・命名第1版。本文のある正本は [nc-p3.tex](nc-p3.tex)。完全分類は未完成。

[方針](../research/plan_ja.tex) → [graded比較](parts/graded-comparison.tex) → 対応する定理・直接依存を読む。[技術的概観](parts/technical-synthesis.tex) は局所的な適用範囲の要約であり、最新全残余の一覧ではない。

| 部 | 証明の入口 | 既存の直接入力節数 |
| --- | --- | ---: |
| 有限表示・基本族・全次数正則性の認識 | [foundations-recognition](parts/foundations-recognition.tex) | 34 |
| 被覆原理・有限辺・曲線グラフと補完 | [coverage-finite-windows](parts/coverage-finite-windows.tex) | 248 |
| 曲線グラフの特殊化・split族・周期と閉包 | [split-graded-boundaries](parts/split-graded-boundaries.tex) | 22 |
| 有限印・反対核・断面曲線と曲面への還元 | [finite-marked-sectional](parts/finite-marked-sectional.tex) | 212 |
| 余因子横断次数十七：五次核 | [sectional-quintic](parts/sectional-quintic.tex) | 17 |
| 余因子横断次数十七：四次・六次核と母線 | [sectional-quartic-six](parts/sectional-quartic-six.tex) | 317 |
| 余因子横断次数十七：七次・種数二・三と非正規三次曲面 | [sectional-genus-three-two](parts/sectional-genus-three-two.tex) | 352 |
| 三次錐・導手・三重被覆・双対加群・有限辺 | [conductor-and-dual](parts/conductor-and-dual.tex) | 213 |
| 局所変形・全次数認識と大域成分被覆 | [local-deformations](parts/local-deformations.tex) | 14 |
| 残余中心・導手と補完の追加認識 | [residual-completions](parts/residual-completions.tex) | 53 |
| companion・Klein・中心・高階数窓の幾何 | [companions-and-high-rank](parts/companions-and-high-rank.tex) | 198 |
| 対称認識・具体的代数族と同型・境界 | [explicit-families](parts/explicit-families.tex) | 11 |

既存の1690直接入力を一度ずつ元の順で保持し、全次数認識の直後に大域被覆の有限還元を加える。定理ラベル、相対パス、既存証明・計算資産を維持する。部は独立した公表論文ではない。今後は既存節で一般化・統合し、独立原稿化は交差依存・引用・組版を確認して行う。

graded再構成と全一移動構造の軌道表示は `sections/four_window.tex` の `prop:graded-period`、矢スカラーの除去は同節の `lem:one-shift-scalar-gauge` を正本とする。多項式窓・指定Clifford点はこの共通入力を参照し、各例に固有の安定群・変形・CYの証明を保持する。全根の有限窓比較は同節の `thm:finite-projective-graded-fiber` で証明されている。各対象の全安定群と捩れた共役の計算は別であり、有限化だけで全ファイバーを分類したとはしない。

組版はリポジトリ直下で `latexmk papers/nc-p3.tex`。主要結果を詳細な証明より前に置き、目次は部単位とする。全証明を組版するため、今回の変更で全PDFの頁数が大きく減ったとは扱わない。
