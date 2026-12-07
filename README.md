# nc-p3 — 非可換射影三空間の完全分類

**共同研究：** 本リポジトリは大川新之介・植田一石の共同研究プロジェクトです。この表示は個々の論文の著者を確定するものではありません。

2026-12-07 / 数学版1648・構成第5版。正本は GitHub `main`。**完全分類は未完成です。支持数1境界で、五つの既知形式枝以外の枝の次元を2以下へ制限しました。同時に、全体の形式横断が非被約であることを証明し、その冪零部分の支持次元を正確に3と決定しました。Ore側三平面の一般点では、二つの平方零元A,Bと消えない積ABによる全Rees完成を記述できます。基点で滑らかな相異なる二つの62次元成分とStafford比較・境界ASの結果を保持し、次は残る小次元の境界と全局所環を扱います。一様AS開の原典入力は未確認です。Cloud Codexは停止中です。** 現在の状態は [STATE](research/STATE.json)、再開指示は [START_CODEX_ja.md](START_CODEX_ja.md) です。

## 最初に読む

[研究方針](research/plan_ja.tex) → [実行規則](AGENTS.md) → 次の状態表示、の順に確認します。

```sh
python3 scripts/research_context.py status
python3 scripts/research_context.py tasks
```

研究再開の指示後に、一つの課題を選んで必要な正本だけを開きます。

```sh
python3 scripts/research_context.py task AS4-COMPONENTS-014
python3 scripts/research_context.py task as4-component-incidence
python3 scripts/research_context.py task as4-image-atlas
```

`task` の候補・到達点は研究の入力です。古い候補の全件読込や一括実行を求めるものではありません。具体的な次の一手と実行状態は [STATE](research/STATE.json) とそこから指す課題レコードを正本とし、READMEや方針へ詳しく複写しません。

## 研究対象と完成条件

標数零の代数閉体上の、標準14641型の四次元 quadratic Koszul 左右AS正則 indexed \(\mathbb Z\)-代数を、**添字保持同型**で完全分類します。一般対象に domain・noetherian・PBW・CY を追加仮定しません。

完成には、全対象の被覆、各枝の全パラメータに対するAS正則性の必要十分条件、特殊値を含む枝内外の同型、周期層、既約成分・次元・特殊化の記述と証明が必要です。未判定のAS条件を残した普遍方程式や有限次数の候補一覧は完成ではありません。

最上位目標は完全分類です。完全分類前の途中公表を工程にしません。変更するのは手法・中間課題・優先順位であり、有効な部分結果と完全な証明は分類の資産として保持します。

当面は \(A\mapsto\check A\) の像と全ファイバーを並行して調べ、像の特殊点を含む全既約成分へ進みます。全ファイバーの完成を成分研究の開始条件にはしません。既存の知識と出典は [研究ノートの該当節](research/notes/graded_image_fibers.tex)、外部入力は [BASELINE](research/BASELINE.md) にまとめています。従来の残余解析は成果・証明・計算資産を保持し、新路線への寄与に応じて利用します。

## 必要な内容への入口

[主題別の入口](research/modules/README.md)で対象を選びます。これは全節の必読リストではありません。

| 主題 | 入口 |
| --- | --- |
| 共通の定義・四窓・二窓 | [foundations](research/modules/foundations.md) |
| 全次数AS認識と有限証明書 | [recognition](research/modules/recognition.md) |
| 全体被覆・有限辺・残余枝 | [coverage](research/modules/coverage.md) |
| 曲線・曲面・導手による残余解析 | [residual geometry](research/modules/residual-geometry.md) |
| 認証済みの族・局所成分 | [families](research/modules/families.md) |
| 同型・周期・成分の接合 | [equivalence](research/modules/equivalence.md) |

主原稿は本文を持つ [papers/nc-p3.tex](papers/nc-p3.tex) です。[graded比較](papers/parts/graded-comparison.tex) と [部の構成](papers/README.md) から必要な証明へ進みます。既存証明は `sections/` に保持し、`papers/parts/` から主題別に読み込みます。周期構造の共通証明と、二・三中心の格子配置列挙を集約しました。研究ノートは [research/notes_ja.tex](research/notes_ja.tex) とその分割ファイルです。通常の起動では原稿・ノート・全節を一括で読みません。

| 確認したいこと | 正本・手段 |
| --- | --- |
| 現在の実行状態・課題選択 | [STATE](research/STATE.json)、`research_context.py status / tasks / task` |
| 主張の状態・証明位置 | `research_context.py claim <主張ID>`、`search <語句>` |
| 分類枝と被覆義務 | `research_context.py branches / branch <ID>`、[分類枝の索引](research/classification_branches.json) |
| 知識の配置と依存の扱い | [構成の設計](research/classification_architecture.md) |
| 仮定・同型・検証状態の区別 | [主張の規約](research/guides/claim-conventions.md) |
| 再利用する方法・障害 | [方法上の注意](research/guides/research-methods.md) |
| 文献・as4の限定した依存 | [BASELINE](research/BASELINE.md) の対象項目 |
| 実際に実施した検証の範囲 | [validation](research/validation.json) |

本文の証明、今回の論理点検、厳密計算、形式証明、査読、新規性確認を区別します。今回は同変最小表示、二つの接触三平面のRees解析、実際の冪零族から一般Ore接触の全完成を決める証明、元の形式環の非被約性と支持次元3を点検しました。重み±2の相対Jacobian、混合項の全200式、五つの微分を厳密計算し、独立実行と照合しました。h=0族の回転固定性も検算しました。全ambient環、残る次元2以下の枝、特殊な冪零構造、支持数0・全被覆は未決です。Stafford原典Theorem0.4に依存する一様AS開は条件付きのままです。実施範囲は [validation](research/validation.json)。全原稿の独立監査・形式証明・新規性確定は行っていません。

## 再現

すべてリポジトリのルートで実行します。Pythonの依存は [requirements-symbolic.txt](requirements-symbolic.txt)、環境の説明は [Cloud環境](docs/cloud_codex_ja.md) にあります。

```sh
python3 -m pip install -r requirements-symbolic.txt
bash scripts/cloud_preflight.sh
python3 scripts/check_project.py
python3 scripts/check_research_structure.py
python3 -m unittest discover -s tests
```

構造検査はパス・入力・JSON等の検査であり、数学的証明ではありません。対象の計算は、主張・入力・検証範囲を確認して選びます。

入口の容量、主張の二重登録、参照、課題カードと問い合わせの出力量は [構成検査](scripts/check_research_structure.py) が検査します。[入口の予算](research/context_policy.json)は入口の役割を保つための基準で、証明・ノート・計算資産の容量を制限しません。新しい成果を入口へ追記せず、該当する本文・成果レコードと現在の課題を更新します。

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
