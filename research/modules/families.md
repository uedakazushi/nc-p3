# 具体的な族・局所成分と境界

2026-12-04 / v1。閲覧案内。原稿にある主張と今回の検証を区別する。

## 扱う問い

量子、Clifford、Ore、楕円、Walsh等の表示と、その族内の正則性・変形・境界を利用する。研究全体をこれらの既知族に限定しない。

| 入口となる結果 | 正本 |
|---|---|
| 多項式窓の横断変形と六枝 | [polynomial_window_poisson_components.tex](../../sections/polynomial_window_poisson_components.tex)、`thm:polynomial-poisson-slice` |
| 多項式窓近傍の全次数正則性 | [polynomial_all_degree_open.tex](../../sections/polynomial_all_degree_open.tex)、`thm:unrestricted-polynomial-neighbourhood-as` |
| 楕円鉛筆の認証済み表示 | [elliptic_reversible_pencil.tex](../../sections/elliptic_reversible_pencil.tex)、`thm:elliptic-pencil-all-as` |

使用前に正確な定理環境を確認する。近傍、一般点、全パラメータ、全対象のいずれを扱う主張かを保つ。六枝に関する結果から、全indexed対象の成分が六つだけとは結論しない。

## 研究への戻し方

現在の再開点は、多項式窓や元のClifford点を通らない領域も対象とする。既知族の成果は、必要な入力、反例、比較、回帰検算として呼び出す。局所問題を全て仕上げることを、未知の枝を調べる前提にしない。

同型・周期・成分への結論は[同型・周期・接合](equivalence.md)、未知補完は[被覆と有限辺](coverage.md)へつなぐ。同じ定理の証明を双方の入口に複製しない。

指定四重直線商の非対称・非可換二変数層は `global_component_coverage.tex:thm:fourfold-nonsymmetric-quantum-stratum`。g≠0,(a,b)≠0,ab+g²≠0で全持上げはδ0となり、四内導分の係数を固定せん断で消して二変数量子/Jordan平面×k[w,z]へ移る。全indexed同型はκ=ab/g²∈k\{-1}、κ0がJordan。全点が四面体型Lに属し、Jordanへの正の所属も全次数平坦AS族で証明。別の商表示ではJordanを可換二変数層へ移せるため、表示層の区別を同型類の非交叉としない。残る全gradedファイバーと他成分への重複所属は未決。

曲線状Nの実AS入力は `four_cycle_quantum_component_germs.tex:prop:cyclic-five-double-point-as`。反交換子六関係のA_sはs≠0,1で四二次正則列の双対となり、全点が安定・周期1で楕円八次被覆型Bに属する。全点対は階数2二次式の順序付き因子分解から復元し、階数2模型はs³w⁵+1=s³h²−4sh−1=0。s=-4で十個の二重点、他では二十被約点となる。全次数平坦AS族と実法微分階数1を認証。`verify_cyclic_five_double_point_as.py` がQQ(s)の全式とQQ実点代数を検算する。新成分・全通過成分・全群/同型の分類ではない。
