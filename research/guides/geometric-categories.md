# 無標識のアーベル圏と幾何データ

[最重要課題 GEOM-015](../results/tasks.json) は複素数上の共変線型同値を扱う。
導来同値、添字を指定した同型、一移動まで許す同型は区別する。
分類を用いるときは特に [課題の適用域](../plan_ja.tex) と [検証範囲](../validation.json) を確認する。

[17成分の評価と独立稿の適用範囲](seventeen-geometries.md) を併用する。

## 共通の復元

[標準対象の内在的な判定](../../sections/intrinsic_category.tex) で、右Noetherianな標準AS整域の圏から
標準対象の全順序と合成を復元する。数値的な階数一と自己Euler数だけでは判定を終えない。
第一Extと第二Extの次元が対応する列の全てで消滅を課し、モナドの議論に必要な
第一コホモロジーの有限性を得る。これは表示を指定しない条件であり、有限列だけを使う算法ではない。
双対性、モナド、全同値の移送は [別稿の第2節](../../papers/elliptic-equivalences.tex) による。

## 七次成分

[二頂点中心・標準曲線・全同値](../../sections/septic_category.tex) を
[成分の全域](../../sections/septic_complete_chart.tex) と [八係数の証明](../../sections/septic_linear_syzygy.tex) と合わせて読む。

* 三つの二次中心元と補正を加えた四次中心元により、二頂点にまとめた環は階数64で自由となる。両側Noether性と整域性は全ての許容パラメータで従う。
* データは標準曲線と順序なしの二点である。条件は結合線、二つの極写像、極平面への制限で検査できる。曲線全体の滑らかさや被約性は課さない。
* 二点に仮の順序を入れると、同値関手は二点を移す同型とその置換に応じた偶奇の整数で決まる。二点の交換で新しい同一視が生じる。共通のBell点では両順序が既に同型である。
* 既存の [七次の一辺の逆](../../sections/septic_inverse.tex) を用いる。二点で消える各四空間から積の核を取る。三交換子の一意性により、六関係を戻したとき二つの枠を五空間に貼り合わせられる。

## 有理係数入力の再現

```sh
python3 computations/verify_septic_category.py
```

両始点で全三文字重複と四次の中心元の交換、局所化での補正、可約二次式とノルム条件を記号計算で調べる。
五つの表示で、標準埋込みの座標と三式の基底を替え、二点を入れ替えて再判定する。

```sh
PYTHONPATH=computations python3 - <<'PY'
from septic_category import category, project
for z, n in [((0,0,0,0,0,0,1,0), 1), ((1,1,2,3,5,7,11,13), 2)]:
    quadrics, points = project(z)
    a = category(quadrics, points)
    assert len(a) == n and a == category(quadrics, points[::-1])
    print('ordered lifts', len(a))
PY
```

[実装](../../computations/septic_category.py) は三つの有理対称行列と二つの有理列を受け取り、
始点を替えて得られる添字保持類の不変量を集合で返す。等号は複素数上の圏同値を判定する。
他の成分の圏、係数体上での降下や一般の導来同値の判定には用いない。

## 二色の整域性とBell片側反転

[飽和と両側Noether性](../../sections/split_noetherian.tex) は、各色が二文字で、色をどちらの順にまとめても積が同型になるときに使える。
一色の個数を固定した飽和イデアルは、他方の二変数上で自由になる。階数の差は最初に非零になると1に固定され、
基底の次数の総和もやがて一次式になる。生成次数の一様な上界を証明してから、逆に最初のイデアルに戻す。
特に [可逆二平面分解](../../sections/split_inverse_windows.tex) と [重み付きの持上げ](../../sections/invariant_line_filtered_lifts.tex) に適用できる。
これは全次数の証明である。

[片側反転の圏](../../sections/mixed_category.tex) では、六直線の被約グラフに順序付きの二線束が付く。
二つの三重点を結ぶ枝の輸送を `d`、各三重点から中心の直線上の点へ至る枝の輸送を
`c,-c,e,-e` と書く。いずれも二線束の比で測る。
`s=c/(d e)` の符号と逆数が選択に依存し、`m=s²+s⁻²` が完全不変量になる。

| 値 | 自己同型の成分群 | 点対応 | 通る他成分 |
|---|---|---|---|
| −2 | 四次巡回群 | 二重の直線を含む | 七次成分 |
| 2 | クラインの四元群 | 被約 | Bell追加単純 |
| 他 | 二次巡回群 | 被約 | なし |

```sh
python3 computations/verify_mixed_category.py
```

四近傍のイデアルを非零母数上と五つの特殊値で確かめ、制限の十次小行列式が母数の単元倍になることを調べる。
[実装](../../computations/mixed_category.py) の入力はガウス有理数の五つの輸送である。
双一次式の核は左右の基底を独立に取って返す。
次の例は [一辺の判定](../../sections/split_inverse.tex) でも読み戻せる有理係数を持つ。

```sh
PYTHONPATH=computations python3 - <<'PY'
from sympy import I, Rational
from mixed_category import category, kernel
from split_inverse import key, recover
d = (2, -1, 1, -I, I)
m, group, thick = category(d)
assert m == Rational(-17,4) and group == 'C2' and not thick
assert recover(kernel(d)) == key('mixed', m)
print(m, group, thick)
PY
```
