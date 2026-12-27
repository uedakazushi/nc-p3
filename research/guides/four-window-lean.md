# 四窓の改稿・Lean 形式化・有限辺と交叉の証明

[AGENTS.md](../../AGENTS.md) の4段階に対応する。ファイル名とラベルは `78f6a293` を基準とし、パスはリポジトリ直下、ファイル名だけの TeX は `sections/` にある。移動や改稿があれば現行の証明を照合する。各段階の達成済みの部分は再検証し、未完了の部分を進める。

## 改稿前と総合検証時の比較

改稿前に、対象コミットと既存差分の有無を記録する。[本文の参照網](manuscript-links.md) と同じ集計方法で、次の4件から到達する参照先を変更前後で比較する。

- `lem:finite-pair-direct`
- `thm:global-as-recognition`
- `thm:seventeen-global-cover`
- `thm:class-coordinates`

最後の定理から `thm:finite-nineteen-excluded` への経路も調べる。参照数は診断にのみ使う。引用を変える際は適用先の仮定、証明中の暗黙の入力、台帳の依存先を照合し、元の量化と結論を保つ。

## 第1段階　四窓から同型・最小周期・通常の graded 表示まで

`sections/four_window.tex`、`sections/frobenius_tensor.tex`、`sections/indexed_family_duality.tex` を中心に、体上の次の議論を既存の本文に統合する。標数0の代数閉体上の標準 (1,4,6,4,1) 型 quadratic Koszul 左右 AS 正則 ℤ 代数を添字保持同型で分類する。

- 右線型解消と AS 双対性から二次双対の相補積の完全性を導く。`prop:indexed-chain-pairing` で双対微分の始域と終域を示し、`Q_j⊗E_{ij}` から `Q_{j+1}⊗E_{i,j+1}` なら `V_j` の基底を使うことを確認する。W の第2添字が長さか終点かを明示す。
- 終点表記 `W_{ij}=(C^!_{ij})*` で `V_i=C_{i,i+1}`、`K_i=W_{i,i+4}`、`F_i=W_{i+1,i+4}` とする。`F_i*⊗K_i≃V_i` と `F_i*⊗K_{i+1}≃V_{i+4}` から自然な射影4移動を導く。trace による構成との一致、標準四窓への移行、選択独立性を証明する。族に残る直線束と基底変更の議論を維持する。
- `lem:all-isom-projective-four` では `f:B→D(p)` が最上直線を移すことを示す。標準化後に巡回に適合する生成元を選び、`(f_i⊗…⊗f_{i+3})w_i=c_i w'_{i+p}` と隣の式を巡回して戻したものを比較する。残り3因子の双対による縮約の全射性から `c_i f_{i+4}=c_{i+1}f_i` を導く。逆に各辺の二次関係空間を対応する関係空間に移す4つの射影線型同型から、代表元を選んで添字保持同型を構成し、最小周期の判定を得る。
- `prop:graded-period`、`lem:one-shift-scalar-gauge`、`thm:finite-projective-graded-fiber` をつなぎ、`Φ([A])=[\check A]` の全ファイバー `Φ⁻¹([B])≃T_B(k)/H_B(k)` を導く。作用 `(g·s)_i=g_{i+1}s_i g_i⁻¹` の全軌道を取り、矢スカラー補正に4周期性を課さず、一移動の4乗も指定しない。可換多項式環で `PGL₄(k)` の全共役類を得る例を示す。
- 以上を17成分被覆と一辺からの同型延長を使わずに読めるようにする。最後にだけ `cor:universal-edge-fibers` と `thm:edge-eleven` への接続を述べる。有限 Frobenius 検査と全次数の AS 判定を区別する。
- `papers/nc-p3.tex` と `papers/parts/graded-comparison.tex` を照合する。`thm:seventeen-global-cover` と `thm:global-component-parameters` の仮定と証明状況を確認し、全17成分に周期1点があることと、周期1像が稠密な成分が12個であることを区別して、古い未解決事項の記述を直す。研究全体の完了宣言はしない。

写像の向き、逆構成、選択への依存を本文だけで検証できるか点検し、既存のラベルと参照を整えたら、第2段階に進む。

## 第2段階　射影4周期性の Lean 4 形式化

既存環境を確認し、必要なら独立した `lean/` に Lean と mathlib の版を固定して再現可能なプロジェクトを作る。GitHub Actions は変更しない。

第1因子を `V,V'`、残る3因子のテンソル積を `U,U'` とする。縮約 `F:U*→V`、`F':(U')*→V'`、残り3因子の線型同型のテンソル積の双対 `B:(U')*≃U*`、線型写像 `A,A':V→V'` を取る。F が全射で、非零な c,d に対し `A∘F∘B=c•F'`、`A'∘F∘B=d•F'` なら `c•A'=d•A` を証明する。次に隣り合う2つの最上直線の保存から非零な c,d の存在を導き、テンソルの巡回と縮約によりこの2式を導出し、最上直線の保存から `f_{i+4}` と `f_i` の比例までを一つの主定理につなぐ。固定基底の4添字の係数表示でもよい。その場合は全射性に対応する行列条件を示す。

最上直線の構成、巡回に適合する生成元、縮約の全射性のうち未形式化の入力は明示的な仮定に残す。消去補題だけでは完了としない。`sorry`、`admit`、独自公理を使わず、`lake build`、主定理の `#print axioms`、TeX の主張との対応を確認する。環境上の制約があれば、利用可能なツールとキャッシュ、許可された導入方法を調べ、実行不能な範囲を記録して第3段階へ進む。

## 第3段階　四辺有限の場合の2成分被覆

`sections/finite_two_mark_overlap.tex` の `lem:finite-pair-direct` を対象とし、四辺有限な AS 点を通る周囲既約成分が 30節点四次三様体型と楕円八次被覆型に限られるという量化を保つ。`research/guides/finite-tangent-pencil.md`、`research/guides/finite-principal-trisecant.md` の順に、各置換を実際の証明にできるか検証する。

- `prop:as-components-generic-points` と四辺有限性の開性から幾何学的一般点へ移り、反対位置の同定の有無で分ける。`59+15<75` と `16+9<26` で、固定する枠、動かす対象、有限な選択、上下界が測る空間を明示す。
- `thm:finite-noncurvilinear-bound` などへの `thm:finite-tangent-edge-direct` と `cor:finite-tangent-direct` の適用を検証する。接次元2、二次初期式の消滅、四次経路次元35を確認し、一辺の上界43から射影四枠で73以下を導く。次元下界75だけを使う箇所も分離する。
- 非同定の反対2位置について、両位置での像がそれぞれ直線に入る同一の長さ3の部分スキームが存在しない、という条件を切り出す。`finite_curvilinear_contractions.tex`、`finite_long_site.tex`、`finite_two_mark_trisecant.tex` の各使用箇所と `thm:principal-trisecant` の仮定を照合する。幾何学的一般点で全局所環が曲線状なら、各支持点でその切断イデアルが主となることを示して適用する。非被約部分も扱い、指定した1点の曲線状性から全支持点での局所主性を推論しない。
- `prop:ambient-generic-curvilinear` や `cor:principal-finite-route` 経由の循環を検査する。被約20点を得る前に被約性を仮定しない。正次元側の被覆、大域 AS 開性、通常 graded 分類の尽性から独立した証明を保つ。

## 第4段階　30節点四次三様体型との交叉

`sections/negative_walsh.tex` の `lem:negative-character-determinants` の必要性で、`thm:finite-generic-edge-stabilizer` に代えて、`twenty_conormal_component.tex` の `thm:full-fifteen-component` と `walsh_full_component.tex` の `thm:walsh-full-component` から必要な安定群の自明性を直接得られるか検証する。

- Walsh 3次元族を含む成分を同定し、有理商次元15の成分の幾何学的一般点について四位置の射影安定群を調べる。特殊点 t、3次元族の一般点、成分の一般点を区別する。
- ν=2,3 について、軌道写像の微分 `O_ν` の単射性と階数条件の微分 `E_ν` の全射性から負の接方向が軌道接に入ることを示す。不変な横断面で余接上自明な対合 σ が局所環上自明になることを検証する。差のイデアル `J=(x−σx)` について `J=mJ` を示し、中山の補題を使う方法を試す。作用写像の滑らかさ、基底変更、開写像性を確認し、近傍から幾何学的一般点への移行を証明する。
- `thm:full-fifteen-component` の「前節」を明示的な引用に直す。t での商接空間の文字別次元 `(5,2,4,4)`、`cor:klein-four-configurations`、番号付けによる置換の特殊化、特異行列の排除、枠からの復元と微分を追う。標本での検算と一般点の証明を区別する。置換できても元の一般安定群定理は保持する。

## 全段階を通した検証

各段階で必要な厳密計算、変更節の組版・表示確認、構造検査と保存を [AGENTS.md](../../AGENTS.md) に従って行う。保存上の制約があっても独立した作業を続ける。
第4段階後に、今回の未解決箇所を別の方法や後段の成果で解消できるか再検討する。冒頭の比較と総合検証を行い、実際に検証した範囲を報告する。研究全体の完了基準は変更しない。
