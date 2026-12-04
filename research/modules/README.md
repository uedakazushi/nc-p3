# 研究内容への入口

2026-12-04 / v1。完全な証明・計算は既存の正本に保持する。この案内の整備による数学的な再検証・新しい認証はない。

現在の一問と着手順は [STATE](../STATE.json) から確認する。ここは課題の選択後に使う閲覧案内であり、六入口を順に全読する必要はない。

| 入口 | 選ぶとき |
|---|---|
| [対象・有限表示](foundations.md) | 対象、四窓・二窓、同値関係、共通の記法を確認する |
| [全次数AS認識](recognition.md) | 全次数の条件、障害、有限証明書の適用範囲を調べる |
| [被覆と有限辺](coverage.md) | 未処理領域の場所、有限辺の復元や補完を調べる |
| [残余候補の幾何](residual-geometry.md) | 曲線・曲面、導手、母線、特殊値を扱う |
| [具体的な族](families.md) | 量子・Clifford・Ore・楕円・Walsh等の既知表示を使う |
| [同型・周期・接合](equivalence.md) | 同型、最小周期、成分・交差・特殊化を比較する |

## 一つの仕事を始める読み方

1. 現在の課題から、仮定と結論を持つ一問を選ぶ。
2. 関係する入口を一つ選び、使用する定理の正確な主張を正本で確認する。
3. 今回証明する部分と、適用の確認が必要な入力の証明を読む。追加の依存は必要になった時にたどる。
4. 得た結果は既存の成果・枝レコードと正本本文へ戻す。課題束や入口へ証明を複製しない。

例えば現在の「非零Gramを持つ非両対称有限辺の補完」を扱うなら、[被覆と有限辺](coverage.md)の3定理から始める。楕円例外値の具体式が必要になったときに[楕円鉛筆](../../sections/elliptic_octic_curve_determinant_pencil.tex)を追加する。これは入口の例であり、全依存を検証済みとするものではない。

## 正本の主張を取り出す

`scripts/research_context.py` が検索の入口である。モジュール、成果ID、path、TeXラベルから範囲を絞る。ラベル検索では元TeXの仮定・結論をそのまま返し、同名ラベルが複数ならpathも指定する。出力上限に達したら、対象を絞るか明示的に次の範囲を読む。

```sh
python scripts/research_context.py module coverage
python scripts/research_context.py sources submaximal
python scripts/research_context.py label thm:reduced-finite-edge-invertible-gram --expand
python scripts/research_context.py sources --module unassigned
```

`sources` はpath、`search` は成果の文章を検索する。ラベルの既定表示は所在のみ、`--expand` は選んだ主張の有界な正本抜粋である。

全成果・全ファイルの一覧を起動時に読まない。短い索引を毎回増築せず、詳しい命題は成果レコード、証明は本文、未収載の知識はノートに置く。

## この分類が意味すること

[manifest.json](manifest.json)の分類規則は、既存のファイル名から閲覧場所を選ぶための便宜である。一つのファイルが複数の主題に関わることがあり、分類枝の数学的な完全被覆・排他性・定理の依存を表さない。規則に合わない資産は `unassigned` と表示し、検索対象から落とさない。

主張の `status`、仮定、検証範囲は既存の成果レコードが正本である。参照ラベルの存在は証明の正しさを保証しない。全文参照グラフは論理的依存グラフの代わりにならない。

`python scripts/build_research_navigation.py --check` は入口のpathとラベルの実在、現在のソース件数を確認する。原稿・ノート・計算をオンデマンドで走査し、巨大なファイル一覧の複製は保存しない。
