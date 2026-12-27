# 双楕円七次曲線型の全係数への逆変換

[復元と降下、特殊化の証明](../../sections/septic_inverse.tex)。
[八係数の変換群](../../sections/septic_complete_chart.tex)の全域を扱う。
中心が一致する七次の微分Ore表示については[二表示の定理](../../sections/septic_linear_syzygy.tex)を参照。
入力は有理数で、同型と特殊化の基準は代数閉包上の添字保持同型である。
[開部分の五座標](septic-rational.md)に入る場合は、有理数上の同型と最小周期も調べられる。

## 六関係と同型類の往復

[計算環境](../../requirements-symbolic.txt)でリポジトリ直下から実行する。

~~~sh
d=$(mktemp -d)
python3 computations/septic_rational.py --minus 0 1 2 0 --kappa 3 --export edge > "$d/a.json"
python3 computations/septic_inverse.py "$d/a.json" --frames > "$d/class.json"
python3 computations/septic_inverse.py "$d/class.json" --representative > "$d/b.json"
python3 computations/septic_inverse.py "$d/a.json" "$d/b.json"
~~~

一辺のJSONは16行6列を行順に並べた長さ96の配列とする。各成分は整数または有理数の文字列にする。
各列が関係であり、左右の文字の番号を0から始めて $4i+j$ 行に語 $ij$ の係数を置く。
初めから標準形やAS性を仮定する必要はない。`septic_AS` が偽なら双楕円七次曲線型のAS部分には入らない。
他の成分でのAS性はこの否定からは分からない。

- `ordered` は復元された $(f,p,g,q,d,e,t,\lambda)$、`eigenvalue` は $\mu$。
  `--frames` を付けると左右の変換行列を4行4列の行順で出す。
  各列が元の枠で書いた新しい文字であり、二行列のKronecker積で標準六列を入力の張る空間に送る。
  二次拡大の元は式の表示用文字列である。
- `geometric_key` は台と整数核の単項式から作った値の列である。非零の位置の符号を
  $1,2,4,8,16,32,64,128$ の順に足し、二つの向きの小さい方を使う。
  整数核の基底は列Hermite標準形にする。交換不変な台では和と差の積を記録する。
  `--representative` の入力にはこの二要素の配列だけでも一回目の結果全体でもよい。
  出力は幾何学的な同型類の有理代表であり、有理数上の類は変わり得る。
- `geometric_period` は最小周期、`twist_cliques` は通常表示の右twistグラフの連結成分の大きさである。
  空なら最小周期2。`inf` は代数閉体の濃度を表す。`bell_intersection` で他成分との交叉を判定する。
- `proper_limits` はその一類を固定した真のAS特殊化を重複なく列挙する。
  表示は代数閉包上の八係数である。`rational` は $pq\lambda\ne0$ なら出力する。
  上の例では幾何学的な最小周期1、有理数上の最小周期2、通常表示は幾何学的に二つある。
- 二入力の比較では `geometric_isomorphism` と、一番目から二番目に同じ軌道も含めて特殊化できるかを示す
  `specializes_to` を返す。両入力が開部分にあれば `rational_isomorphism` も返す。

## 境界での周期低下

~~~sh
python3 - "$d" <<'PY'
from pathlib import Path
import json, sys
sys.path.insert(0, 'computations')
from septic_inverse import ordered_edge
for name, values in [('start', (1,0,1,0,1,2,1,1)), ('end', (0,0,0,0,0,0,1,0))]:
    (Path(sys.argv[1])/(name+'.json')).write_text(json.dumps(list(map(str, ordered_edge(values)))))
PY
python3 computations/septic_inverse.py "$d/start.json"
python3 computations/septic_inverse.py "$d/start.json" "$d/end.json"
python3 computations/septic_inverse.py "$d/end.json" "$d/start.json"
~~~

出発点の最小周期は2で、中間類と終点の最小周期は1。
終点だけが調和六直線型との交叉である。二方向の比較で特殊化の向きを確かめられる。

## 計算の範囲

~~~sh
python3 computations/verify_septic_inverse.py
python3 -m unittest discover -s tests -p test_septic_inverse.py
~~~

台の判定は行列式の単項式と全ての面を切り出す整数ベクトルによる。
192台を交換で割ると106通り。非閉で対角型一移動を持たない四つの台で
交換型の条件を記号的に確かめる。この集計とは別に、
各許容台で位置 $i$ の非零係数を $i+1$ とした例に、左右の枠と関係の基底の変更を施す。
行列式の非消滅、逆変換、値からの再構成、同型類、通常表示の分割と特殊化を照合する。
交換不変な20台はまた二次拡大で係数を選び、非分裂の14例を含む全例で降下を検算する。
テストは非分裂の境界、純関係、共通中心、補正項の不整合、周期の変化、不正な座標を含む。
