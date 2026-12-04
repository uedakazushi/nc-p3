# nc-p3 の起動入口

2026-12-04 / 構成第2版。

現在は研究を一時停止し、整理・再現性・肥大化防止を行っている。
研究継続の新しい指示がない場合、未解決問題の研究を自動開始しない。

1. 最新mainと共同作業者の変更を確認する。
2. `research/plan_ja.tex` と `AGENTS.md` を読む。
3. `python scripts/research_context.py status` で状態を確認する。
4. 研究再開の指示があれば `tasks` → `task <id>` で一つの具体的課題を選ぶ。
5. `claim <id>` と正本の定理ラベルから、必要な仮定・結論・証明だけを開く。

`research/results/` や全背景資料、主稿の全inputを一括で読まない。
必要な結果が見つからなければ `python scripts/research_context.py search <語句>`、
数学的な所在を探すなら `research/modules/README.md` を使う。
一覧の省略表示は未取得であり、確認済みとは扱わない。必要な部分は明示的に取り出す。

環境作成・変更時だけ `docs/cloud_codex_ja.md` を参照する。
軽量な環境確認は `bash scripts/cloud_preflight.sh`、組版確認を含める場合は `--tex`。
運用設計は `docs/autonomous_research_ja.md`、資料の役割は
`research/classification_architecture.md`。通常はこの起動経路を巡回しない。

研究対象・完成条件・保存規則は `AGENTS.md` と研究方針が正本。
数式・証明・計算を保持し、成果の更新は該当正本と短い課題カードに反映する。
共同研究者の変更を保持し、通常main保存、共有hub、必要なら個人hubの順に反映する。
