# 対象・有限表示・共通の定義

2026-12-04 / v1。閲覧案内。証明の確認状態は成果レコードに従う。

## 対象と共通の入力

標準14641型のquadratic Koszul左右AS正則 `Z`-代数と添字保持同型が研究対象である。domain、noetherian、PBW、CYを一般対象へ追加しない。今回使う四窓・二窓の表示と、同型・周期構造の意味を最初に固定する。

| 入力 | 正本 |
|---|---|
| 標準四周期表示とtraceの選択 | [four_window.tex](../../sections/four_window.tex)、`thm:canonical-four` |
| 有限Frobeniusテンソルからの復元 | [frobenius_tensor.tex](../../sections/frobenius_tensor.tex)、`thm:frobenius-tensor-reconstruction` |

上表は仮定や結論の代用ではない。使用する定理環境を正本から取り出し、対象・基礎体・追加仮定を確認する。

## この入口から先へ進むとき

有限表示を得たことと、一般の候補が全次数でAS正則であることは別の義務である。後者は[全次数AS認識](recognition.md)、表示間の比較は[同型・周期](equivalence.md)へ進む。個別の族の記法だけ必要なら、その族の節にある定義を読む。

主原稿の全 `input` 列や全計算を定義の確認に読み込まない。既存の記法を変えるときは、それを使用する主張を検索して影響範囲を確認する。
