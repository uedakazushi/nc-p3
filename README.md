# nc-p3 — 非可換射影三空間の完全分類

**共同研究：** 本リポジトリは大川新之介・植田一石の共同研究プロジェクトです。この表示は個々の論文の著者を確定するものではありません。

2026-12-24 / 数学版2765・構成第6版。正本は GitHub `main`。**完全分類は未完成です。通常分類の尽性を使わず[全17成分を決定](sections/seventeen_global_cover.tex)し、[通常支配表](sections/graded_source_totals.tex)・[SI4全逆像](sections/graded_sign_si_ore.tex)・[Ore交叉の正規化](sections/graded_sign_ore_normalization.tex)と[全交叉](sections/higher_incidence.tex)、[全入力判定](computations/finite_rank_recognition.py)と[同型比較](research/guides/indexed-comparison.md)を得ました。**[Walsh表示全根](sections/walsh_ordinary_fibers.tex)・[証明の接続](research/guides/proof-links.md)。Cloud Codex[単独担当](AGENTS.md)。[状態](research/STATE.json)・[再開手順](START_CODEX_ja.md)。

## 最初に読む

[研究方針](research/plan_ja.tex) → [実行規則](AGENTS.md) → 状態表示。

```sh
python3 scripts/research_context.py status
python3 scripts/research_context.py tasks
```

```sh
python3 scripts/research_context.py task GLOBAL-005
python3 scripts/research_context.py task as4-component-complement
```

[STATE](research/STATE.json) と課題カードで依存を確認します。[四窓の射影周期性と Lean 証明](lean/README.md)。

## 研究対象と完成条件

標数零の代数閉体上の、標準14641型の四次元 quadratic Koszul 左右AS正則 indexed \(\mathbb Z\)-代数を、**添字保持同型**で完全分類します。一般対象に domain・noetherian・PBW・CY を追加仮定しません。

全点のAS判定・被覆・同型・周期・成分・交叉・特殊化を検証します。[論証と無消去判定例](research/guides/core-routes.md)、[成分群](sections/component_group_classes.tex)、[反対階数6](sections/minimal_opposite_stratum.tex)、[階数7](sections/minimal_rank_normal.tex)、[全類の座標](sections/class_coordinates.tex)、[Walshの移動](sections/walsh_divisor_shifts.tex)、[最小階数の枝](sections/two_block_germs.tex)。[六割線](sections/finite_short_pure.tex)にAS点なし。

完全分類まで途中公表は行いません。

[Sklyanin](sections/sklyanin_four_inputs.tex)・[二束](research/pencil.tex)・[純平方と負](papers/elliptic-equivalences.tex)・[退化](research/elliptic.md)・[導来](papers/walsh-equivalences.tex)・[Walsh逆構成](papers/walsh-geometry.tex)・[ノート](research/walsh-equivalences.md)・[出典](research/notes/graded_image_fibers.tex)・[as4](research/BASELINE.md)。

## 現在の大域結果と残る問題

- **被覆の証明書** 有限Frobenius表示で全次数AS軌跡を \(\mathcal K=\bigcap_N U_N\) とすると、構成可能な領域 \(D\) について \(\mathcal K\subset D\) と、ある有限段階での \(U_N\subset D\) は同値です。この[大域被覆節](sections/global_component_coverage.tex)の同値は構成可能性を仮定しません。
- **[正次元かつ最小周期1の九点で全17成分を検出](sections/nine_component_points.tex)。** [直線を要求すると十点](sections/line_component_points.tex)。[正次元の判定](sections/graph_cubic_automatic.tex)は二切断と片側評価だけで済みます。[二次因子](sections/quadric_divisor_order.tex)・[微分](sections/planar_incident_lines.tex)・[反標準因子](sections/reflection_anticanonical.tex)。[量子窓と不変直線](sections/quantum_all_incident.tex)を処理し、[七次成分の全AS点](sections/septic_complete_chart.tex)を八係数で分類しました。
- **Walsh成分の接続。** 射影表示75次元・一般商15次元の成分は、一般に安定な周期4のAS窓を持ち、周期1のAS量子窓も含みます。[全AS点で四次中心系は自由、指数4](sections/walsh_all_centers.tex)で、点の四移動は恒等、[点曲線は6次以下](sections/walsh_point_curve.tex)です。
- **純平方のgraded比較。** 二つの17次元graded関係成分の像を四位置基底群で飽和した閉包は、同じ62次元indexed成分になります。[安定商と全通常表示](sections/sklyanin_four_boundary.tex)は楕円曲線と非零点で決まり、通常表示は16、8、14、13類です。証明・計算と点検状態は [中央PBW成分節](sections/central_pbw_components.tex) と [validation](research/validation.json) を参照します。

**全標準AS窓の半安定性を証明し、純平方成分の全indexed分類へ接続しました。** [半安定性節](sections/all_as_semistability.tex) は、既存の分岐排除・曲面被覆とClifford計算・重み評価をつなぎます。純平方成分の全AS域は階数4閉窓の商ファイバーを除く半安定開部分で、全点が最小周期1です。非可換量子閉窓ごとの非閉4類と可換窓上の17類を含みます。[Ore商と三曲線](sections/ore_projective_quotient.tex)も参照。

共鳴 \(a^4=-1\) の全量子商ファイバーの所属・交叉・周期・同型は [共鳴全同型](sections/resonant_fiber_classification.tex) を参照します。[大域成分節](sections/global_component_coverage.tex)で相異なる十七成分を認証しました。[固定as4の38終端](sections/terminal_image_reductions.tex)の全像を被覆しました。全通常CY像は十一既知成分に入ります。一般周期1,2,4は12,4,1個です。[全多重交叉の非空条件](sections/component_nerve.tex)を得ました。[二十点の群](sections/elliptic_mark_groups.tex)も検証。周期1の[最小中山位数8の全類は一族と三類](sections/eighth_pencil_fibers.tex)です。一般周期1の十二成分で最小位数1,2,4は順に9,1,2個です。

[課題別入口](research/modules/coverage.md)に有限域の被覆と残件をまとめています。FSC系・FDC全許容域の滑らかさと、有限点への四次評価核・巡回型を認証済みです。

局所的な分類資産も保持します。支持数0では全初期イデアル、15形式枝・五大域成分とその交叉、実冪零根基の指数3・12生成元・全生成元積を決定済みです。**実socleは8次元、実付随素は22個**であり、その消滅や長さは未解決課題ではありません。残る全加群関係は必要時に扱います。

## 課題別の入口

[主題別の入口](research/modules/README.md)で対象を選びます。

| 主題 | 入口 |
| --- | --- |
| 共通の定義・四窓・二窓 | [foundations](research/modules/foundations.md) |
| 全次数AS認識と有限証明書 | [recognition](research/modules/recognition.md) |
| 全体被覆・有限辺・残余枝 | [coverage](research/modules/coverage.md) |
| 曲線・曲面・導手による残余解析 | [residual geometry](research/modules/residual-geometry.md) |
| 認証済みの族・局所成分 | [families](research/modules/families.md) |
| 同型・周期・成分の接合 | [equivalence](research/modules/equivalence.md) |

主原稿は本文を持つ [papers/nc-p3.tex](papers/nc-p3.tex) です。[graded比較](papers/parts/graded-comparison.tex) と [部の構成](papers/README.md) から必要な証明へ進みます。既存証明は `sections/` に保持します。[全通常表示と濃度](sections/graded_fiber_torsion.tex)と[通常twistの反復](sections/ordinary_twist_graph.tex)も参照。研究ノートは [research/notes_ja.tex](research/notes_ja.tex) とその分割ファイルです。通常の起動では原稿・ノート・全節を一括で読みません。

| 確認したいこと | 正本・手段 |
| --- | --- |
| 現在の実行状態・課題選択 | [STATE](research/STATE.json)、`research_context.py status / tasks / task` |
| 主張の状態・証明位置 | `research_context.py claim <主張ID>`、`search <語句>` |
| 分類枝と被覆義務 | `research_context.py branches / branch <ID>`、[分類枝の索引](research/classification_branches.json) |
| 知識の配置と依存の扱い | [構成の設計](research/classification_architecture.md) |
| 仮定・同型・検証状態の区別 | [主張の規約](research/guides/claim-conventions.md) |
| 再利用する方法・障害 | [方法上の注意](research/guides/research-methods.md) |
| 出典 | [台帳](research/BASELINE.md)・[検算](research/guides/as4-primitive-replay.md) |
| 実際に実施した検証の範囲 | [validation](research/validation.json) |

本文の証明・自己点検・厳密計算・組版・独立監査を区別します。直接証明と固定出典の検証範囲は [validation](research/validation.json) が正本です。[参照系](sections/optimal_spectra.tex)は周期1像で13、最小位数で14が最適。[Stafford表示のAS性と一様開](sections/stafford_elliptic_marks.tex)は内部証明済みです。原典Theorem 0.4の一次照合、全証明の監査・形式化、新規性確定は未了です。

## 再現

射影四周期性の[Lean検証](lean/README.md)。以下はリポジトリ直下で実行します。Pythonの依存は [requirements-symbolic.txt](requirements-symbolic.txt)、環境の説明は [Cloud環境](docs/cloud_codex_ja.md) にあります。

```sh
python3 -m pip install -r requirements-symbolic.txt
bash scripts/cloud_preflight.sh
python3 scripts/check_project.py
python3 scripts/check_research_structure.py
python3 -m unittest discover -s tests
```

[最大960](research/guides/sharp-stabilizer.md)・[六次](research/guides/sextic-cubics.md)・[接写像](research/guides/fixed-tangent-monodromy.md)。

[構成検査](scripts/check_research_structure.py)は入口容量・重複登録・参照・課題カード・出力量を調べます。[容量の基準](research/context_policy.json)は入口専用です。成果は本文・台帳・課題に反映します。

```sh
python3 scripts/research_context.py commands "one_return"
```

個別の再現コマンドとオプションは [コマンド索引](research/guides/commands.json)、重い検算・証明書の比較・検査範囲の注意は [再現ガイド](research/guides/reproduction.md) にあります。コマンド一覧の存在は、全件実行の指示や検証済みの意味ではありません。

日本語LuaLaTeX・latexmk・LuaTeX-ja・Harano Ajiフォントを用い、設定は `.latexmkrc` と `.vscode/` に置きます。

```sh
latexmk research/plan_ja.tex
latexmk papers/nc-p3.tex
latexmk research/notes_ja.tex
```

PDFとSyncTeXの出力先は `build/`。生成PDF・組版中間物・キャッシュはGitで追跡しません。主原稿・全ノートの組版や全数学計算を毎回の起動条件にしません。

## 保存と共同研究

現在の資料だけで再開できる構成を保ち、過去の会話・旧bundle・未commitの作業を前提にしません。通常コミットと `main` へのfast-forward pushは既存の保存許可に従い、他者の変更を保持します。force push、PR、GitHub Actionsの追加・起動は行いません。

GitHub保存成功時にLibraryへ定常的な二重保存やZIP作成はしません。push失敗時の緊急保存、または別途指示時に利用します。

研究の区切りでは対象repoを先に保存し、その確認内容に基づき [共同研究hub](https://github.com/uedakazushi/research-hub-okawa) を更新します。植田個人の環境では共有済みの情報を [research-hub](https://github.com/uedakazushi/research-hub) に反映します。各保存の成否は別に確認します。

Cloud Codexでの起動は [START_CODEX_ja.md](START_CODEX_ja.md)。研究の再開・停止はユーザーの現在の指示に従い、実行枠・権限・別タスクの稼働を文書だけから推定しません。
