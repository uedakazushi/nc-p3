# 被覆の構造と有限辺の補完

2026-12-04 / v1。閲覧案内。分類枝の被覆をこの案内で証明してはいない。

## 扱う問い

未処理の候補がどの領域にあるか、既知の辺・点スキーム・階数からどこまで復元できるかを調べる。枝の所属条件、親からの被覆、候補の全次数AS性、同型の必要十分性はそれぞれ別の義務である。

| 入口となる結果 | 正本 |
|---|---|
| 正次元射影を持つ窓に関する判定 | [unrestricted_corridor_exclusion.tex](../../sections/unrestricted_corridor_exclusion.tex)、`cor:all-positive-dimensional-window-decision` |
| 被約有限辺の非零Gramに関する条件 | [submaximal_curve_double_quartics.tex](../../sections/submaximal_curve_double_quartics.tex)、`thm:reduced-finite-edge-invertible-gram` |
| 補完の行列式表示と例外因子 | [finite_edge_contact_quartic.tex](../../sections/finite_edge_contact_quartic.tex)、`thm:contact-quartic-exceptional-divisor-rigidity` |

## 現行課題を小さく始める例

非零Gramを持つ非両対称有限辺について、既知表示以外の補完が存在するかを一問にする。まず上のGramの定理と、同じ節の `cor:edge-double-curve-quartic-pencil`、補完表示の定理を読む。仮定が一致することを確認してから、自分が証明する残りの部分を定める。

楕円曲線の例外パラメータを具体的に扱う段階で、[elliptic_octic_curve_determinant_pencil.tex](../../sections/elliptic_octic_curve_determinant_pencil.tex)を追加する。曲線の復元や既知鉛筆の認証を使う場合は、それぞれの正本へ進む。この例は読込の開始範囲であり、完全な依存閉包ではない。

全体の枝の現状は機械可読の枝レコードを検索する。ファイル名によるモジュール分けを、数学的な分類木と混同しない。
