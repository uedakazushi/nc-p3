# nc-p3：Codexへの研究再開指示

2026-12-12 / 数学版2524・構成第6版。

## 目的と最初の作業

標準14641型 quadratic Koszul 左右AS正則 indexed Z-代数を、添字保持同型で完全分類する。
主優先は **十七成分の全点AS判定・同型・周期・交叉** である。

1. 最新mainと作業差分を確認し、他者の変更を保持する。
2. `research/plan_ja.tex`、`AGENTS.md` を読み、下記で現在の課題を確認する。
3. STATEを `active` とし、研究を進める。

```sh
python3 scripts/research_context.py status
python3 scripts/research_context.py task GLOBAL-005
python3 scripts/research_context.py task as4-component-complement
```

AS軌跡の構成可能性を仮定しない被覆証明書・一般点・周期1被覆は `sections/global_component_coverage.tex`。
Walshを含む射影75次元成分は一般周期4で、周期1のAS量子窓へ成分内で接続する。同成分の全AS点は指数4、四次中心系は自由、点曲線は6次以下。
二成分被覆は sections/finite_two_mark_overlap.tex、標識群は sections/elliptic_mark_groups.tex。

正則性は regularity_inputs.tex、商は ore_projective_quotient.tex。四重直線商は fourfold_line_classes。

**全17成分の直接証明は sections/seventeen_global_cover.tex。**
転置は transpose_patterns、階数6,7は minimal_opposite_stratum, minimal_rank_normal, two_block_germs、負因子はnegative_ordinary_divisors、通常最大は minus_proportional_exclusion。
十七AS成分と各周期1点を認証済み。CP=Walshを階数16の完成曲線で証明し、固定as4の38/38終端の全indexed像を十七成分で被覆した。全通常CY像は十一既知成分で被覆する。
全点判定は global_as_orbits、positive_rank_recognition、edge_twelve_quotient。所属は nine_finite_sections、旗は finite_intrinsic_stability_test、flag_period_planes。通常表示は shift_tori。最小中山位数8の全類は sections/eighth_pencil_fibers.tex。交叉は higher_incidence。階数15は rank-fifteen-check.md。被約有限で一次Ext次元2なら反転。共鳴は resonant_orbit_specializations。
Cloud Codexが研究・原稿・保存を単独で担う。
AGENTS.mdの「関連研究からの成果受け入れ」に従い、通常の保存・再開時に最新mainの外部入力を確認。検査 research/guides/proof-links.md、正規元は negative_normal_degrees。

## 大域課題に必要な入力の選択

- `as4-image-atlas`：BASELINEの固定出典から必要な係数域・被覆・AS性を確認する。
  純平方の二つの17次元graded成分が同じ62次元indexed成分へ写る比較を基準例にする。
- `as4-component-incidence`：周期1点に沿う全変形から成分の最大性・同定・交差・一般周期を決める。
  像と交わらない成分の有無と、既知成分内の未分類点を区別する。
- ファイバー・局所問題は上の被覆に必要なものを選ぶ。支持数0の実socleは8次元、実付随素は22個と確定済み。
  残る全冪零加群関係は二次優先とし、既知の全ファイバーを未解決へ戻さない。

自己同型twistのみで全根を尽くすとは仮定しない。
任意に指定した四周期の四乗根を要求して根を落とさない。
知識は `research/notes/graded_image_fibers.tex`、具体的操作・入力・完了条件は課題カードを正本とする。
従来の有限辺・残余幾何の成果と再点検を要する箇所を保持し、全被覆への寄与に応じて利用する。

## 入力・検証・保存

as4は `research/BASELINE.md` の固定commit・path・labelから選択的に取得する。
全repo・全履歴の読込み、全件同期、as4への書込みを行わない。
非公開の係数表・証明本文を転載しない。アクセス不能な入力は未確認と記し、内部の成分課題を進める。

計画更新だけで止めず、証明・反証・必要な厳密計算を進め、結果と残る義務を現行資料へ統合する。
成分定理と周期1接点を選択的に照合し、既存検算の一括再実行をしない。
旧計算の一括再実行・主原稿全体組版を起動条件とせず、変更節と研究方針を組版対象にする。
証明記載・点検・計算・形式証明・組版・保存を区別し、実施結果をvalidationへ記録する。
Stafford原典Theorem 0.4の未確認入力を既知扱いしない。

停止指示と実際の実行枠・アクセス制約を尊重し、完了後は次の具体的命題へ進む。
15〜30分を目安に必要な検査を行い、通常コミットでmainへ保存する。
対象repoの保存を確認してから共有hub、植田側では個人hubを更新し、各反映を読み戻す。
force push・PR・GitHub Actionsの追加や起動は行わない。詳細な保存規則はAGENTSに従う。
