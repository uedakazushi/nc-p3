# nc-p3：Codexへの研究再開指示

2026-12-07 / 構成第5版。この指示を受け取ったCodexは、以下の方針で数学研究を再開する。
このファイルを準備・保存しただけでは研究は起動しない。
`papers/README.md` と `papers/parts/graded-comparison.tex` から既存結果を選び、全技術部の通読を再開条件にしない。

## 目的と最初の作業

標準14641型 quadratic Koszul 左右AS正則 indexed Z-代数の、添字保持同型による完全分類を進める。
当面は **as4から来る像、全ファイバー、像の点を含む全既約成分** を優先する。
完全分類前の途中公表へ目標を変更しない。

1. 最新mainと作業差分を確認し、他者の変更を保持する。
2. `research/plan_ja.tex`、`AGENTS.md` を読み、下記を実行する。
3. この再開指示の受領により、STATEの実行状態を `active` に更新し、具体的な数学の作業に入る。

```sh
python3 scripts/research_context.py status
python3 scripts/research_context.py task AS4-COMPONENTS-014
python3 scripts/research_context.py task as4-image-atlas
python3 scripts/research_context.py task as4-component-incidence
```

最初は `sklyanin-pbw-component-boundary` でT_v一般点の全冪零厚化を扱う。
`sections/central_pbw_components.tex` の `prop:central-pbw-support-one-vzero-reduced-arrangement` が入口。
支持数1は形式五枝16/9/9/4/4、大域表示四成分74/67/62/62で尽きる。
残余M5=Nil(R),M_red=0。
四実枝と交叉を同時に直し、T_v一般点の全被約Rees環は
(rD_i,tC_j,rA,rB,tA,tB)と決定した。uとOre上の三共鳴座標を保つ。
六非零Ore重みの一次法加群はr,t、重み±2ではさらにκの巡回加群の直和である。
hv非零とh=0,v非零の全冪零模型、元Nil(R)の接錐T30・次元3を保持する。
次は被約配置を保ち、(3r-t)A,(3r-t)B,rA²,rB²の実高次持上げと全nil積を求める。
残るh=v=0線、全19変数の非被約環・AS開、支持数0・全target被覆は未解決。
Nの形式・一般点AS、二境界AS、一般Stafford同型は確定。
一様AS開はStafford原典Theorem0.4の未確認入力付きとして保持する。

## 並行する研究と次の段階

- `as4-image-atlas`：BASELINEの固定出典から必要な係数域・被覆・全次数AS性を確認し、
  既存の移植補題に接続する。異なる終端や係数族のindexed像の重複、特殊値を処理する。
- `as4-component-incidence`：像の特殊点に沿う全変形を調べ、成分の最大性・同定・交差・一般周期を決める。
  全ファイバーの完成待ちにせず、独立に進められる局所問題に着手する。
- `as4-component-complement`：像と交わらない成分の有無、および既知成分内の未分類点を区別して残す。
  「全成分が周期1点を含む」は未解決問題として扱う。

像の閉包と像に交わる全成分、sourceの関係閉包とtargetの成分、幾何学的同型類のファイバーと
群oid・粗商・GITのファイバーを混同しない。固定terminalの通常の自己同型twistだけで全根を尽くすとは仮定せず、
一般のtwisting systemとの比較を証明する。任意に指定した四周期の四乗根を要求して根を落とさない。

研究上の知識は `research/notes/graded_image_fibers.tex`、具体的操作・入力・完了条件は課題カードを正本とする。
既存の有限辺・残余幾何の成果と証明再点検を要する箇所を保持し、新路線への具体的寄与に応じて利用する。
旧課題の末尾の進捗から優先順位を復元しない。

## 入力・保存・継続

as4は `research/BASELINE.md` の固定commit・path・labelから必要な箇所だけ取得する。
全repo・全履歴の読込み、全件同期、as4への書込みを行わない。
非公開の係数表・証明本文を公開repoへ転載しない。入力へのアクセスがなければ未確認と記し、
nc-p3内部のファイバー・既知例・成分課題を進める。

計画・索引の更新だけで止めず、証明・反証・必要な厳密計算を進め、有効な結果と残る義務を現行資料へ統合する。
完了した一課題の次には、新方針の次の具体的命題へ進む。停止指示・実際の実行枠やアクセス制約を尊重する。
証明記載、今回の点検、計算、形式証明、組版、保存を区別する。
15〜30分を目安に意味のある区切りで必要な検査を行い、通常コミットでmainへ保存する。
対象repoの保存を確認してから共有hub、植田側では個人hubも更新し、各反映を読み戻す。
force push・PR・GitHub Actionsの追加や起動は行わない。詳細な保存規則はAGENTSに従う。
