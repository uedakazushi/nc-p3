# 全次数AS認識と証明書

2026-12-04 / v1。閲覧案内。新たな全次数認証は行っていない。

## 扱う問い

与えた二窓・有限Frobenius候補が全次数で正則となる条件と、その条件を実際に証明する方法を扱う。有限次数の計算、全反復への帰着、全次数の認証を区別する。

| 入口となる結果 | 正本 |
|---|---|
| 切断代数とSerre反復の基準 | [cut_serre_criterion.tex](../../sections/cut_serre_criterion.tex)、`thm:cut-serre` |
| 全矢の二錐を使う認証 | [complete_arrow_return_test.tex](../../sections/complete_arrow_return_test.tex)、`thm:two-full-arrow-cones-all-windows` |
| 入力のhead前処理 | [head_linear_resolutions.tex](../../sections/head_linear_resolutions.tex) |

定理の仮定・結論と、使用する計算の入力条件を正本で確認する。有限型性や4周期性だけから、一様な有限判定次数を仮定しない。

## 現在の仕事の選び方

現行STATEの対象から一つの候補または一つの認証原理を選ぶ。通常の双対線型イデアル濾過が使えない対象では、同じ失敗を繰り返す前に、現行ノートの障害と課題レコードを確認する。失敗が構成法だけの失敗か、対象そのものの排除かを区別する。

結果は「全次数を証明して認証」「有限障害で排除」「未決定」を保つ。必要な入力・証明書と実行範囲を同じ成果に結び付け、全ての検算を毎回走らせない。候補が属する領域の確認は[被覆と有限辺](coverage.md)へ進む。
