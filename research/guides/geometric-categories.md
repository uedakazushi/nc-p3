# 無標識のアーベル圏と幾何データ

[最重要課題 GEOM-015](../results/tasks.json) は複素数上の共変線型同値を扱う。
導来同値、添字を指定した同型、一移動まで許す同型は区別する。
分類を用いるときは特に [課題の適用域](../plan_ja.tex) と [検証範囲](../validation.json) を確認する。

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
