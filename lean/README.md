# 最上直線から射影四周期性へ

[四窓の本文](../sections/four_window.tex)の補題 `lem:all-isom-projective-four` のうち、
二つの最上直線の保存から一次写像の比例までを、体上のテンソル積で扱う。
整数 i と移動量 p を一つずつ固定し、移動先の i+p を対応する第一位置と読む。

## 再現

[Lean 4.24.0](https://github.com/leanprover/lean4/releases/tag/v4.24.0) と
[mathlib](https://github.com/leanprover-community/mathlib4/tree/f897ebcf72cd16f89ab4577d0c826cd14afaafc7)
を使用する。Lean は `lean-toolchain`、mathlib のコミットは `lakefile.toml`、
推移的な依存は `lake-manifest.json` で固定する。elan またはこの版の Lean と Lake を使い、
リポジトリのルートで次を実行する。

```sh
cd lean
lean --version
lake build
lake env lean Audit.lean
lake env lean -t0 Audit.lean
```

最後の二つは通常設定と信頼レベル 0 での `#print axioms` の照合である。
六宣言で用いた公理の和集合は `propext`、`Classical.choice`、`Quot.sound`。
個々の持ち上げや基底の選択は命題の明示的な入力と区別する。

初回は依存の取得に GitHub へのアクセスが必要である。任意のバイナリキャッシュを使わず
ソースからビルドする場合は、事前に `export MATHLIB_NO_CACHE_ON_UPDATE=1` とする。
`lake update` による版の更新は検証には不要である。生成物と依存の作業コピーは
`.lake/` に入り、追跡しない。

## 読む順序と入力

1. [Proportionality.lean](FourWindow/Proportionality.lean) の `CarriesLine` は、
   線型同型による生成部分空間の像が指定された生成部分空間に等しいという条件。
   `multiplier` が生成元の非零性から非零倍率を取り出す。`contract` は
   純テンソル v ⊗ u と汎関数 ξ に対して ξ(u)v を返す線型写像である。
2. `projectiveFour` は V と残る三因子の積 U をまとめて扱う。
   A と A' はそれぞれ fᵢ と fᵢ₊₄、P は共有する三つの写像のテンソル積である。
   巡回は先頭の因子と残りのブロックを符号なしで交換する。
   非零の w、両窓での巡回に適合した生成元、縮約の全射性、二つの直線の保存を入力とする。
   `rotate_congr` で第二式を戻し、`contract_congr` で二つの縮約式を得る。
   共通の引戻しは P の双対であり、`cancel_contraction` がその全射性と縮約の全射性を使う。
   結論には二つの倍率 c,d とそれぞれのテンソル等式、および c A' = d A が同時に入る。
3. [FourWindow.lean](FourWindow.lean) の `topRotation` は共通の三次交叉 F の有限基底と
   二つの完全な縮約 L,R を入力とし、R ∘ L⁻¹ で第一因子を運んだ後の巡回等式
   `eq:top-four-rotation` を示す。`expand_contract` は双対基底でテンソルを復元する。
   `fullContraction` は F から U への単射に沿って汎関数を延長し、F の双対上の
   全射性から U の双対上の全射性を導く。
4. `fourFactors` では U を X ⊗ (Y ⊗ Z) とし、五つの矢を個別に与える。
   `StandardPair` に入れるのは F の四元基底・埋込みと、V ⊗ F および F ⊗ V の二元、
   その二つの縮約が同じ線型同型 L になるという標準座標の条件である。
   `ofPerfect` は最初の位置と第五位置が異なる空間でも、二つの完全な縮約があれば
   第五位置を L ∘ R⁻¹ で戻してこのデータを構成する。
   `rotation` と `onto` を導き、F の第零座標汎関数から第一生成元の非零性も得る。
   二つの直線を移せば fᵢ₊₄ は fᵢ の非零スカラー倍になる。

右解消・AS双対性からの完全対合、三次交叉と最上直線の構成、標準座標を全整数で
選ぶ操作、関係空間からの直線の保存、逆向きの代数の構成、周期判定と忘却ファイバーは
本文の証明に委ねる。ここでの確認は `Audit.lean` に列挙した定理の範囲に限る。
