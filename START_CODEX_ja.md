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

最初は `as4-component-incidence` で、中心PBWの位数12の点の全変形を扱う。
`sections/plane_cubic_point_graphs.tex` の `thm:sklyanin-central-pbw-full-fiber` と
`prop:central-pbw-finite-root-enumeration` に、滑らかな商の全中心持上げの全係数ファイバー判定がある。
一般非分裂点では根は一類、`ex:central-pbw-twelve-sharp` では六類である。
7母数のPBW像と9次元Clifford像はこの点で会い、正規一次直線の外への平坦曲線もある。
`prop:sharp-pbw-finite-tangent` は隣接二階数候補の軌道法接次元16、既知方向の和13を厳密計算する。
Schur補行列による二次以降の障害と全次数AS性を調べ、有限候補の接方向を実成分と扱わない。
第三階数も固定する既存の三階数切断は別の空間であり、そちらは対称CI上で滑らかである。
決定済みの分裂・量子・孤立splitファイバーは保持する。
像の全被覆、退化境界、像を通る全target成分は別の未解決義務である。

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
