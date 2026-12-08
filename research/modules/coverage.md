# 被覆の構造と有限辺の補完

2026-12-08 / 数学版1756。閲覧案内。分類枝の被覆をこの案内で証明してはいない。

## 扱う問い

未処理の候補がどの領域にあるか、既知の辺・点スキーム・階数からどこまで復元できるかを調べる。枝の所属条件、親からの被覆、候補の全次数AS性、同型の必要十分性はそれぞれ別の義務である。

| 入口となる結果 | 正本 |
|---|---|
| 構成可能な全被覆候補の有限bar証明書 | [global_component_coverage.tex](../../sections/global_component_coverage.tex)、`thm:constructible-cover-finite-certificate`、`prop:bar-minor-cover-certificate` |
| AS成分の生成点と周期1 incidence | 同節、`prop:as-components-generic-points`、`cor:period-one-component-finite-certificate` |
| 一般周期4の75次元成分と周期1量子点の接続 | 同節、`thm:walsh-component-period-one-anchor` |
| 純平方成分の不安定AS候補を階数4境界へ還元 | 同節、`prop:proper-polystable-as-boundary-reduction` |
| 正次元射影を持つ窓に関する判定 | [unrestricted_corridor_exclusion.tex](../../sections/unrestricted_corridor_exclusion.tex)、`cor:all-positive-dimensional-window-decision` |
| 被約有限辺の非零Gramに関する条件 | [submaximal_curve_double_quartics.tex](../../sections/submaximal_curve_double_quartics.tex)、`thm:reduced-finite-edge-invertible-gram` |
| 補完の行列式表示と例外因子 | [finite_edge_contact_quartic.tex](../../sections/finite_edge_contact_quartic.tex)、`thm:contact-quartic-exceptional-divisor-rigidity` |

## 現行課題を小さく始める例

主課題は `GLOBAL-005` の `as4-component-complement`。まず上の固有代表族の還元を読み、純平方の階数4境界で正付値の原始化による極限を一領域選ぶ。半安定GITファイバーの排除と不安定極限の排除は別である。全成分の周期1接続と、既知成分全体の同型分類も別の証明義務である。

非零Gramを持つ非両対称有限辺について、既知表示以外の補完が存在するかを一問にする。まず上のGramの定理と、同じ節の `cor:edge-double-curve-quartic-pencil`、補完表示の定理を読む。仮定が一致することを確認してから、自分が証明する残りの部分を定める。

楕円曲線の例外パラメータを具体的に扱う段階で、[elliptic_octic_curve_determinant_pencil.tex](../../sections/elliptic_octic_curve_determinant_pencil.tex)を追加する。曲線の復元や既知鉛筆の認証を使う場合は、それぞれの正本へ進む。この例は読込の開始範囲であり、完全な依存閉包ではない。

全体の枝の現状は機械可読の枝レコードを検索する。ファイル名によるモジュール分けを、数学的な分類木と混同しない。
