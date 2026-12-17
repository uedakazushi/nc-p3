# 同型・周期・成分の接合

2026-12-15 / 数学版2332。閲覧案内。分類の完全性をここで認定しない。

## 扱う問い

添字保持同型、最小周期、枝間の重複、成分・交差・特殊化を扱う。通常のgraded同型、Zhang twist、周期構造を指定した同型、qgr同値、導来同値とは区別する。

| 入口となる結果 | 正本 |
|---|---|
| 純平方の全16根・4/12軌道・二graded成分の合流 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:pure-square-graded-root-components` |
| 成分の周期1接続を調べる有限incidence | [global_component_coverage.tex](../../sections/global_component_coverage.tex)、`cor:period-one-component-finite-certificate`、`thm:walsh-component-period-one-anchor` |
| 有限四辺に関する比較のデータ | [planar_point_flags.tex](../../sections/planar_point_flags.tex)、`thm:finite-all-window-keys` |
| 被約有限ASの一辺置換・全gradedファイバー・周期の特殊化 | [four_cycle_quantum_component_germs.tex](../../sections/four_cycle_quantum_component_germs.tex)、`thm:finite-as-permutation-transporters`、`cor:finite-as-graded-fiber-specialization` |
| 対称二十点の全七graded表示 | 同節 `ex:symmetric-twenty-seven-graded-fiber`、[QQ再現](../../computations/verify_finite_edge_permutation_fibers.py) |
| 全gradedファイバーの有限軌道模型 | [four_window.tex](../../sections/four_window.tex)、`thm:finite-projective-graded-fiber`、`cor:torus-graded-fiber` |
| 非零六係数の量子由来の全graded表示 | [quantum_indexed.tex](../../sections/quantum_indexed.tex)、`thm:quantum-full-graded-fibers` |
| 滑らかなSklyanin分裂中心拡大の像・全graded表示 | [plane_cubic_point_graphs.tex](../../sections/plane_cubic_point_graphs.tex)、`cor:sklyanin-split-weighted-image`、`thm:sklyanin-split-graded-fibers` |
| 非分裂中心PBWの全根・7母数像・Clifford脱出 | [plane_cubic_point_graphs.tex](../../sections/plane_cubic_point_graphs.tex)、`thm:sklyanin-central-pbw-full-fiber`、`cor:central-pbw-seven-parameters`、`prop:sharp-clifford-explicit-escape` |
| sharp PBW点の全形式環・二成分・AS開近傍 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:sharp-full-formal-gluing-model`、`cor:sharp-pbw-global-component-as-open` |
| 三角商境界の四型・全根・支持数3の全形式環 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:central-pbw-zero-s-graded-fibers`、`thm:triangle-pbw-full-formal-model` |
| 支持数2境界のH同変全形式環・特異集合 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:central-pbw-support-two-equivariant-formal-model`、`cor:central-pbw-support-two-singular-locus` |
| 支持数0の全接環・22付随素・全15形式枝 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:central-pbw-support-zero-full-initial`、`cor:central-pbw-support-zero-full-tangent-nil`、`thm:central-pbw-support-zero-all-reduced-branches` |
| 支持数1の全5形式枝・4大域成分と四枝被約配置 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:central-pbw-support-one-all-reduced-branches`、`prop:central-pbw-support-one-vzero-reduced-arrangement` |
| 支持数1のh=0成分・Stafford比較と残余三平面 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:central-pbw-support-one-hzero-smooth-component`、`cor:central-pbw-support-one-residual-three-support`、[四捩れ移動と一様開](../../sections/stafford_elliptic_marks.tex) |
| 支持数1のOre成分・四次障害と残余接錐 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:central-pbw-support-one-ore-global-component`、`prop:central-pbw-support-one-quartic-cone-cut` |
| 支持数1境界の中央PBW成分の二局所枝 | [central_pbw_components.tex](../../sections/central_pbw_components.tex)、`thm:central-pbw-support-one-pbw-self-intersection`、`prop:central-pbw-support-one-small-residual` |
| 孤立split点の全graded表示 | [isolated_split_component.tex](../../sections/isolated_split_component.tex)、`thm:isolated-split-graded-fiber` |
| 標準四窓の有限周期判定 | [four_window.tex](../../sections/four_window.tex)、`thm:finite-period-test` |
| 楕円鉛筆内の周期 | [elliptic_reversible_pencil.tex](../../sections/elliptic_reversible_pencil.tex)、`cor:elliptic-pencil-period` |

各結果の正確な対象・仮定・結論を正本から確認する。正則対象間の同型判定が可能なことと、未認証候補のAS性を判定できることは別である。

## 一つの比較を選ぶ

比較する二対象、その基底変更群、同型の意味、保たれる追加構造を固定する。不変量の一致が必要条件だけなら、十分性や復元定理を別に確認する。表示パラメータ数、同型類像の次元、接空間、成分の次元を混同しない。

具体的な族の同型定理は、その族の原稿に置かれているため[具体的な族](families.md)からも探す。モジュールをまたぐ成果があることは正常であり、閲覧区分を排他的な数学的分類とみなさない。

支持数0の五大域成分と枝の所属：`CENTRAL-PBW-SUPPORT-ZERO-GLOBAL-COMPONENTS`。純平方三枝は既存の成分Nに属し、量子成分Tは60次元。

曲線状有限ASの全gradedファイバーは `curvilinear_window_orbits.tex:thm:curvilinear-stabilizer-graded-fiber`。支持固定核Kは単冪正規形の整数重みのSmith因子、全安定群HはKと長さを保つ支持置換の拡大で、分裂は仮定しない。全一移動を復元してHの捩れ共役を取る。単純点なしも含む。一点支持では三次指標の七候補を[隣接指標と局所式](../../sections/local_curvilinear_symmetry.tex)で群位数eが1または2の場合に絞れる、周期1ならe=1で通常表示は一意、graded自己同型群は次数スカラー。ただし各位数のAS実現性と成分所属は未決。検算コード `computations/verify_curvilinear_stabilizer_lattice.py` はQQで支持核を計算し、任意の非被約窓の全群表やAS性までは認証しない。
