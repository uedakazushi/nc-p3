# 無標識のアーベル圏と幾何データ

[最重要課題 GEOM-015](../results/tasks.json) は複素数上の共変線型同値を扱う。
導来同値、添字を指定した同型、一移動まで許す同型は区別する。
分類を用いるときは特に [課題の適用域](../plan_ja.tex) と [検証範囲](../validation.json) を確認する。

[17成分の評価と独立稿の適用範囲](seventeen-geometries.md) と [主稿の成分表](../../sections/geometric_dictionary.tex) を併用する。

* [成分ごとの全単射と交叉の同一視](../../sections/geometric_classification.tex) から各行の証明へ進む。
* [全成分に共通する射影三空間の安定束](geometric-categories.md#全成分に共通する射影三空間の安定束) から [K3 と種数十一の曲線](geometric-categories.md#k3と種数十一の曲線で任意の二つの圏を比較する) へ進む。
* [部分族と閉包](../../sections/geometric_dictionary_subsets.tex) では起点を付けた族の成分ごとに、一般型曲面と種数 181 の曲線の軌跡を一つずつ取る。どちらの包含からも、圏の空間での閉包を復元できる。
* [導来同値からの復元](geometric-categories.md#導来同値から標準列を得る) と [標準 AS 族の同値関手](../../sections/affine_equivalence.tex) では、同値の種類と底の条件を確認する。

## 共通の復元

[標準対象の内在的な判定](../../sections/intrinsic_category.tex) で、右Noetherianな標準AS整域の圏から
標準対象の全順序と合成を復元する。数値的な階数一と自己Euler数だけでは判定を終えない。
第一Extと第二Extの次元が対応する列の全てで消滅を課し、モナドの議論に必要な
第一コホモロジーの有限性を得る。これは表示を指定しない条件であり、有限列だけを使う算法ではない。
双対性、モナド、全同値の移送は [別稿の第2節](../../papers/elliptic-equivalences.tex) による。

[全成分での適用](../../sections/category_domains.tex) により、全ての対象の両側Noether性と整域性が従う。
一辺と相手の連続する四辺のいずれかとの同型が、圏同値の必要十分条件である。
この判定は異なる成分の表示同士でも使える。各成分の所属は起点の移動で変わらない。

### 局所環上の標準対象と全同値

[高い切断と平坦性](../../sections/relative_category.tex)、
[標準列の持上げ](../../sections/relative_category_lift.tex)、
[同値関手](../../sections/relative_category_functors.tex) を参照。

```sh
python3 computations/relative_category.py
python3 -m unittest discover -s tests -p test_relative_category.py
PYTHONPATH=computations python3 - <<'PY'
from relative_category import check
print(check(-2, 2))
PY
```

可換点から変わる量子多項式環で、次数 1 以上の切断からの Hom を計算する。
底を有理数上の一変数の 1, 2, 3 乗による商とし、各結果は有理数上の次元である。
乗法の単射性、像が全ての射を尽くすこと、第一 Ext の消滅を調べる。
一般の局所環での証明には有限自由複体の分裂を使う。

### 表示を与えないアーベル圏の微小変形

[消去条件と持上げ](../../sections/relative_deformation.tex)、
[第二拡大と経路の復元](../../sections/relative_deformation_sequence.tex)、
[アーベル圏同値の証明](../../sections/relative_deformation_equivalence.tex) を参照。

```sh
python3 computations/relative_deformation.py
python3 -m unittest discover -s tests -p test_relative_deformation.py
PYTHONPATH=computations python3 - <<'PY'
from sympy import zeros, eye
from relative_deformation import analyze
print(analyze(eye(2), zeros(2, 2), eye(2)))
PY
```

二重数上の箙の関係で、自己 Ext の 0, 1, 2 次の次元と持上げの可否を調べる。
第一自己拡大の消滅だけでは存在は従わない。第二拡大が零でない場合にも
障害類自体は零になり得る。一般の証明では、第二拡大の消滅は一段小さい底に戻して得る。

### アフィン底への帰着

[整な底の主開集合からの復帰](../../sections/affine_spread.tex)、
[正規列と重み濾過](../../sections/affine_spread_normal.tex)、
[相対切断環の両側 Noether 性](../../sections/affine_spread_curves.tex) を使う。
局所化する元は有限個の生成元ごとに取り替えられるが、その生成元を固定した後は全次数で共通に取る。
曲線では重複成分の長さも数えるため、既約成分の正規化だけで消滅を推測する必要がない。

[反転の相対評価核](../../sections/affine_reflection.tex) により、二中心元の共通商での有限行列を曲線上の一つの写像に移す。
[核の傾きと二中心元の復帰](../../sections/affine_reflection_kernels.tex) では、核を傾き −1/2 で二分する。
境界を含む側への射は零、他方への射の次元は Euler 数であり、全ての高い次数を同じ開集合で扱える。
[反転独立稿](../../papers/reflection.tex) の傾けた心の記述を幾何ファイバーで用いる。

[二色の飽和の族](../../sections/affine_split.tex) では、生成点で飽和した右イデアルの最小の Y 次数を使う。
この次数の一つの元が消えなければ、どのファイバーでもその右倍が、純 X 環上で必要な階数を全て与える。
生成元の個数は有限本の帯に沿う可換環の一般自由性で保てるため、高い次数で初めて関係が生じることがない。
[体上の二色の議論](../../sections/split_noetherian.tex) の自由性と階数の凸性が両方必要になる。

[表示の延長](../../sections/affine_marks.tex) では直線束の捻りを除き、標準四移動で有限個の同型を全位置に広げる。
[一次直線列と曲面](../../sections/affine_marks_linear.tex) では、平面三次の重複や、二次錐の頂点も除外しない。
[四次の印](../../sections/affine_marks_quartic.tex) では、四移動で不変な完全交叉の部分スキームと正規方向があればよい。
四移動の合成は非自明でもよく、印の外にも曲線があってよい。

[有限な三種類の表示](../../sections/affine_noetherian.tex) と印の議論を合わせると、
[全十七成分の標準 AS 族の両側 Noether 性](../../sections/affine_noetherian_all.tex) を得る。
底は任意の可換 Noether 複素代数でよい。各素イデアルの上で使う表示や主開集合は異なってよい。
反転の二束の多重次数は被約各成分を同時に延ばして保つ。
二捩れ点付き楕円四次型の付値曲線は幾何生成点で印と正規方向を得るためだけに用いる。

[圏の中心と開集合](../../sections/affine_category.tex) により底の環も圏から取り出せる。
[底上の標準対象](../../sections/affine_category_lines.tex) は平坦で全閉点の圏で標準となる対象である。
連結なアフィン底 S ではその同型類を整数と Pic(S) の元が決める。
剰余体の代数閉性は不要で、標準列の起点も事前に固定しない。

[全ての同値と自然同型](../../sections/affine_equivalence.tex) は整数移動と、各位置の直線束の比を伴う経路の同型で記述される。
[幾何的同型への射影](../../sections/affine_equivalence_frames.tex) は全射で、各ファイバーで Pic(S) が単純推移的に作用する。
対象の側では [安定束と整数移動の商](../../sections/geometric_stack.tex) に起点を取れ、四位置の射影枠が線型に持ち上がることが必要十分である。

[一つの射影三空間と二つの普遍束](../../sections/affine_brauer.tex) で四枠の持上げ条件を表せる。
[三つの障害の独立性](../../sections/affine_brauer_independence.tex) は可換点の安定群と 30節点四次三様体型の [二枠の定理](../../sections/walsh_frame_indices.tex) から従う。
隣接相手は粗モジュライの点としては一意でも、実際の安定束としては片方だけを取れることがある。

[尾部の fppf 降下](../../sections/affine_gerbe.tex) は、有限個の等式を高い切断で同時に実現して行う。
[起点を選んだ普遍圏](../../sections/affine_gerbe_origin.tex) は普遍束がなくても存在する。標準対象が存在する障害の隣接差は各矢の射影枠の Brauer 類である。
[幾何を固定した形式](../../sections/affine_gerbe_twists.tex) は位置 0 の標準対象の乗法群 gerbe によって分類される。
ここで扱う形式は局所表示付きの圏のスタックである。

[起点を忘れた圏の形式](../../sections/affine_shift.tex) は、整数の主束の上の標準対象の gerbe の変化が射影枠の類と合うとき、かつそのときに存在する。
[普遍圏が降りる最小の移動](../../sections/affine_shift_universal.tex) は四段である。
起点を四を法として残す被覆と、移動群そのものを四次巡回群に変える操作は区別する。

[節点曲線と二次元トーラス](../../sections/affine_nodal_family.tex) の積に、各幾何点で同じ可換窓となる族を置く。
節点を一周する移動量が四の倍数のときだけ圏の形式を持つ。
[直線の両端での gerbe の比較](../../sections/affine_nodal.tex) により、共通の捻りでもこの条件は緩まない。

[標準対象の有限直和による表示](../../sections/affine_matrix.tex) は、
各位置で標準対象の存在を妨げる gerbe が Azumaya 代数で表されるときに使える。
有限直和の自己準同型を対角に置き、異なる位置の間の射を経路にすると、圏の形式に大域表示ができる。
局所的な通常の行列環の森田同値が、起点を取った形式をこの表示へ結び付ける。

[大域切断からの制限](../../sections/affine_forms.tex) で主開集合と有限代数への制限を圏だけから作る。
[大域切断の圏からの復元](../../sections/affine_forms_recovery.tex) は、起点を取れ、標準対象の障害を Azumaya 代数で表せる形式に適用できる。
幾何と一つの Brauer 類を取り、起点の移動と同時に最初の射影枠の類を引く。これで全ての同値類が得られる。
特に体上では全ての形式に適用できる。

[連続四対象の有限直和](../../sections/affine_tilting.tex) を使うと、
三角同値で移した四項が分裂体でも導来圏を生成することを示せる。
[分裂した四項の復元](../../sections/affine_tilting_split.tex) は、
有限個の複体と生成を示す射を定義体に移し、複素数上での二重双対の定理を適用する。
与えられた三角同値をそのまま別の体へ移す仮定はない。

[行列表示での二重双対](../../sections/affine_derived.tex) で
元の体上で四対象に戻り、合成を保つ射の同型を得る。
対角で標準対象の gerbe の類が、隣接位置で射影枠の同型が戻る。
従って [体上の全形式の導来分類](../../sections/affine_derived_forms.tex) では
安定束の幾何と捻りを同時に移して比較する。
個々の三角同値の分類は含まない。

### 残余線型系を捨てた一次変形の復元

[可換点の圏の接空間](../../sections/relative_periods.tex)、
[反不変部分への射影](../../sections/relative_periods_sign.tex)、
[五枚の K3 または三本の曲線での復元](../../sections/relative_periods_inverse.tex) を参照。

```sh
python3 computations/relative_periods.py
python3 -m unittest discover -s tests -p test_relative_periods.py
PYTHONPATH=computations python3 - <<'PY'
from relative_periods import matrix
for dims in ([4]*5, [5]*3):
    f = matrix(dims)
    print(f.nrows(), f.rank())
PY
```

特殊ファイバーとの同定を保つ一次変形を考える。各切断の変形は抽象多様体として比較する。
有理数上の行列式の非消滅を有限体上で証明し、一般の切断の組では同時制限が同型と分かる。
行列式の証人自体の滑らかさを使わない。高次では [切断の同時復元](../../sections/relative_formal_inverse.tex) を使う。

### 十直線の持上げと二重ベクトル場

[十個の楕円束](../../sections/relative_lines.tex)、
[九つの独立な周期](../../sections/relative_lines_periods.tex)、
[全直線の上での表示](../../sections/relative_lines_field.tex) を参照。

```sh
python3 computations/relative_lines.py
python3 -m unittest discover -s tests -p test_relative_lines.py
PYTHONPATH=computations python3 - <<'PY'
from relative_lines import gram
print(sum(map(sum, gram())))
PY
```

十個の楕円束の交点行列と、五つの線型形式の平方差を使った検算である。
各組の階数、総和による関係と五組での階数を調べる。
検算の特殊な四式は線型条件を調べるために使い、K3 の滑らかさは一般の組に対して証明する。

### 半標準曲線と二次までの延長

[切断の一意性](../../sections/relative_spin.tex)、
[種数 21 の偏極曲線からの復元](../../sections/relative_spin_inverse.tex)、
[可積分な場との違い](../../sections/relative_spin_obstruction.tex) を参照。

```sh
python3 computations/relative_spin.py
python3 -m unittest discover -s tests -p test_relative_spin.py
PYTHONPATH=computations python3 - <<'PY'
from relative_spin import bounds
print(bounds("E'"))
PY
```

Koszul 解消の三項のコホモロジー下界と特性類を検算する。None は全消滅を表す。
双対な二つの平面族を交換した後には、同じ曲線を消す切断がない。
滑らかな曲線による分類では剰余との同定を忘れ、一次母数の非零定数倍を許す。

### 純平方の滑らかな鉛筆での極限

[割線曲面](../../sections/relative_secants.tex)、
[法空間と完全線型系](../../sections/relative_secants_system.tex)、
[グラフの吹上げ](../../sections/relative_secants_limit.tex) を参照。

```sh
python3 computations/relative_secants.py
python3 -m unittest discover -s tests -p test_relative_secants.py
PYTHONPATH=computations python3 - <<'PY'
from relative_secants import points
print(next(points()))
PY
```

滑らかな楕円四次曲線の二点における行列式を計算し、鉛筆の錐の接空間と制限の核を比較する。
法空間の次元と線型系の交点数の検算であり、グラフの閉包の同定には普遍切断の微分を使う。

### 半標準極限の偏極と法方向

[一意な二次超曲面](../../sections/relative_limit.tex)、
[鉛筆と法方向への逆構成](../../sections/relative_limit_inverse.tex)、
[四つの半標準束](../../sections/relative_limit_roots.tex) を参照。

```sh
python3 computations/relative_limit.py
python3 -m unittest discover -s tests -p test_relative_limit.py
PYTHONPATH=computations python3 - <<'PY'
from relative_limit import ranks
print(ranks(3))
PY
```

楕円四次曲線上の次数 8 の写像で像が等しい二点の割線を使う。
一次式、二次式、二つの平面族の束の切断の制限を有限体上で比べる。
検算は有限個の二点で行い、任意の極限での復元はイデアル層の解消から証明する。

### 楕円曲線への次数六の被覆

[相対標準写像](../../sections/relative_abel.tex)、
[次数六以下の楕円商の一意性](../../sections/relative_abel_unique.tex)、
[偏極を忘れる次数](../../sections/relative_abel_four.tex) を参照。

```sh
python3 computations/relative_abel.py
python3 -m unittest discover -s tests -p test_relative_abel.py
PYTHONPATH=computations python3 - <<'PY'
from relative_abel import kernels
print(kernels(range(6), range(3, 9)))
PY
```

底の 2 倍写像で自明化した後、相対標準像の六点ずつを通る二次式を計算する。
射影直線上に合わせて九点以上あれば、有理正規四次を消す二次式が戻る。
一般の抽象曲線での次数四の結論はこの極限として現れる偏極についての主張である。

### 楕円八次被覆型とSklyanin型に共通する二点の曲線

[第五の半標準束](../../sections/relative_trace.tex)、
[楕円八次被覆型の四次式の鉛筆との対応](../../sections/relative_trace_branches.tex) を参照。

```sh
python3 computations/relative_trace.py
python3 -m unittest discover -s tests -p test_relative_trace.py
PYTHONPATH=computations python3 - <<'PY'
from relative_trace import dimensions
print(dimensions(8))
PY
```

一般の次数 8 の単純分岐被覆から作る曲線の種数を二元部分集合への作用から確認する。
さらに具体的な平方比のファイバーにある二点を取り、割線の Plücker 座標と、
次数 8 の埋込みで割線を線型空間で切った座標における二次式の制限を比べる。
後者の検算に使う特殊な被覆の滑らかさや単純分岐を仮定しない。

### 二点の曲線のシンプレクティック群

[二元部分集合の局所系](../../sections/relative_braid.tex)、
[互いに素な互換の間の組紐](../../sections/relative_braid_chords.tex)、
[モノドロミーの閉包](../../sections/relative_braid_group.tex) を参照。

```sh
python3 computations/relative_braid.py
python3 -m unittest discover -s tests -p test_relative_braid.py
PYTHONPATH=computations python3 - <<'PY'
from relative_braid import Chords
print(Chords(8).certificate())
PY
```

二つずつ並べた互換を用いる。各変換の像の方向の個数、グラフの一つの連結成分の大きさ、
各方向に他の変換の係数を代入した行列の階数を出す。
次数 5 から 9 で組紐の手順と明示式も整数上で比較する。
一般次数での証明は有限体での検算を使わない。

### 偏極を指定しない二点の曲線

[最小次数の楕円商](../../sections/relative_hurwitz.tex)、
[一般の楕円鉛筆の復元](../../sections/relative_hurwitz_inverse.tex)、
[楕円八次被覆型の分類への応用](../../sections/relative_hurwitz_reflection.tex) を参照。

```sh
python3 computations/relative_hurwitz.py
python3 -m unittest discover -s tests -p test_relative_hurwitz.py
PYTHONPATH=computations python3 - <<'PY'
from relative_hurwitz import invariants
print(invariants(8))
PY
```

種数、楕円商の次数、相対標準写像に使う束の階数と有理正規曲線の次数を表示する。
割線曲面の自己同型の降下で使う Klein 四元群の射影中心化群も点検する。
楕円曲線と鉛筆の両方を動かす一般性の下で、抽象曲線だけから圏の族を取り戻す。

### 一つの楕円鉛筆に属する四つの Enriques 曲面

[二つの四次元系への微分](../../sections/relative_quartet.tex) と
[偏極曲面の区別と置換群](../../sections/relative_quartet_inverse.tex) を参照。

```sh
python3 computations/relative_quartet.py
python3 -m unittest discover -s tests -p test_relative_quartet.py
PYTHONPATH=computations python3 - <<'PY'
from relative_quartet import example
m = example()
print(m.to_DM().rank() - m[:, 13:].to_DM().rank())
PY
```

二つの平方根に対応する切断の積を別々に作り、枠の微分三十列を含む
四十三列の独立性を有理数上で点検する。二つの曲面を固定したとき
一般の鉛筆の候補が有限であることまでがこの微分から分かる。

### K3 四枚と二点の曲線

[標準被覆の直交群](../../sections/relative_orthogonal.tex) と
[六つの因子の独立性](../../sections/relative_orthogonal_product.tex) を参照。

```sh
python3 computations/relative_orthogonal.py
python3 -m unittest discover -s tests -p test_relative_orthogonal.py
PYTHONPATH=computations python3 - <<'PY'
from relative_orthogonal import dimensions, lattice
print(3 + 20*41 + 4*dimensions(lattice())[2])
PY
```

双曲平面二つと負の E7 から作った階数十一の格子で、整数等長変換の判別群上の作用と
Lie 代数の生成を点検する。積の単位成分の次元は 1043 である。
曲線上の周期の変化とモノドロミーを使う独立性は本文で証明する。

### 特殊ファイバーを固定した高次変形

[正規化した一辺](../../sections/relative_formal.tex)、
[二束の持上げの一意性](../../sections/relative_formal_cuts.tex)、
[五枚の K3 または三本の曲線の同時復元](../../sections/relative_formal_inverse.tex) を参照。

```sh
python3 computations/relative_formal.py
python3 -m unittest discover -s tests -p test_relative_formal.py
PYTHONPATH=computations python3 - <<'PY'
from relative_formal import normalize, sample
frame, graph = normalize(sample(3))
print([g.trace() for g in frame])
PY
```

第一枠を固定し、第二枠を変えてグラフの縮約を消す。例では五次まで検算する。
切断を規格化すると残余線型系を持たない抽象変形の組から元の圏が決まる。
形式逆写像と圏の像の条件は本文で確認する。例のグラフが AS 条件を満たすことは用いない。

### 圏が自明な最大の閉部分

[九つの直線の持上げ](../../sections/relative_fixed.tex) と
[切断を動かしたときの自明化のイデアル](../../sections/relative_fixed_locus.tex) を参照。

```sh
python3 computations/relative_fixed.py
python3 -m unittest discover -s tests -p test_relative_fixed.py
PYTHONPATH=computations python3 - <<'PY'
from relative_fixed import T, eye, obstruction
print(obstruction(eye(2)).series(T, 0, 6))
PY
```

Schur 補行列の対称部分を消して交代部分を測る。例は二次まで消え、三次に初めて非零になる。
局所的な階数条件の計算であり、この特別な例自体を滑らかな K3 や圏の族に使う必要はない。

## S(2,3) と L(1,1,1,1) の交叉における実乗法

双楕円七次曲線型の二節点で現れた偏極の鉛筆を、平面七点の対数型の交叉に用いる。
圏を復元する標識は、この交叉での二色の点配置から取る。

[自己双対性の格子条件](../../sections/septic_two_real.tex) と
[固定領域の次元](../../sections/septic_two_real_dimension.tex) により
[二次元成分を実乗法で特徴付ける](../../sections/septic_two_real_criterion.tex)。

[実乗法の符号対による枝の指定](../../sections/septic_two_realmark.tex) と
[主偏極への移行](../../sections/septic_two_realmark_principal.tex) を用いると、
[対数型の七点の圏と主偏極曲面の一対一対応](../../sections/septic_two_realmark_log.tex) が得られる。

[実二次体の整格子](../../sections/septic_two_realbase.tex) を用い、
[積偏極に当たる対角線](../../sections/septic_two_realbase_model.tex) を除いて
[二つの上半平面の商](../../sections/septic_two_realbase_period.tex) を得る。

[次数二の同種写像と積主偏極](../../sections/septic_two_realcurve.tex) は
[対合の二点軌道](../../sections/septic_two_realcurve_orbit.tex) で検出できる。
[残りは実乗法付き種数二曲線](../../sections/septic_two_realcurve_theta.tex) が分類する。

[Richelot対応の核と双対の三対](../../sections/septic_two_richelot.tex)、
[微分上の倍率](../../sections/septic_two_richelot_forms.tex) から
[三対を個別に戻す射影対合](../../sections/septic_two_richelot_mark.tex) と実乗法の符号対とが対応する。

[対合による二次式の直交性](../../sections/septic_two_frame.tex) を用いて
[六点の相異性](../../sections/septic_two_frame_values.tex) を判定し、
[実乗法の印を備えた種数二曲線の空間](../../sections/septic_two_frame_moduli.tex) を得る。

[三点組の三つの比](../../sections/septic_two_labels.tex) は
[二捩れの番号を移す写像](../../sections/septic_two_labels_map.tex) により
[Richelotの三対の比と一致する](../../sections/septic_two_labels_rigid.tex)。

[直線を含む分岐の判定](../../sections/septic_two_four.tex) と
[位数四の自己同型を持つ種数二曲線](../../sections/septic_two_four_group.tex) により
[実乗法の印を忘れた分類とBolza曲線](../../sections/septic_two_four_bolza.tex) が得られる。

[三成分の交叉と二つの比の一致](../../sections/septic_two_bielliptic.tex) から
[六分岐点の模型](../../sections/septic_two_bielliptic_model.tex) を得て、
[二つの楕円商と二次同種写像](../../sections/septic_two_bielliptic_map.tex) を復元する。

[核を合わせる二捩れの貼り合わせ](../../sections/septic_two_join.tex) と
[六根から求める母数](../../sections/septic_two_join_smooth.tex) により、
[同じ偏極を持つ二圏を貼り合わせの変更で交換する](../../sections/septic_two_join_exchange.tex)。

[二つの平方根の反交換子](../../sections/septic_two_angles.tex) と
[三対の共通辺](../../sections/septic_two_angles_pairs.tex) を用いると、
[複数の圏が一曲線に対応するための四元数環の条件](../../sections/septic_two_angles_order.tex) を得る。

[四元数整環の主偏極](../../sections/septic_two_order.tex) と
[自己準同型環の計算](../../sections/septic_two_order_end.tex) により
[ちょうど二圏または三圏が一つの種数二曲線を共有する族](../../sections/septic_two_order_count.tex) を構成する。

[四つの実乗法の内積表](../../sections/septic_two_bound.tex) と
[左正則表現](../../sections/septic_two_bound_ring.tex) によって
[判別式四十四の格子](../../sections/septic_two_bound_reduce.tex) を取り出す。

[実乗法の格子の飽和](../../sections/septic_two_maximum.tex) と
[偏極自己同型群](../../sections/septic_two_maximum_group.tex) から
[同じ種数二曲線に対応する圏の最良上限四](../../sections/septic_two_maximum_model.tex) を得る。

[三つの平方根で生成する全自己準同型環](../../sections/septic_two_unique.tex) と
[イデアル類を移す平方根の差](../../sections/septic_two_unique_ideal.tex) から
[四圏の共通曲線の一意性](../../sections/septic_two_unique_curve.tex) を得る。

[四捩れのグラフによる自己積の商](../../sections/septic_two_minimal.tex) と
[次数四の四つの楕円商](../../sections/septic_two_minimal_maps.tex) を用いて
[共通曲線から戻る四つの圏を区別する](../../sections/septic_two_minimal_four.tex)。

## 双楕円七次曲線型

[二頂点中心・標準曲線・全同値](../../sections/septic_category.tex) を
[成分の全域](../../sections/septic_complete_chart.tex) と [八係数の証明](../../sections/septic_linear_syzygy.tex) と合わせて読む。

* 三つの二次中心元と補正を加えた四次中心元により、二頂点にまとめた環は階数64で自由となる。両側Noether性と整域性は全ての許容パラメータで従う。
* データは標準曲線と順序なしの二点である。条件は結合線、二つの極写像、極平面への制限で検査できる。曲線全体の滑らかさや被約性は課さない。
* 二点に仮の順序を入れると、同値関手は二点を移す同型とその置換に応じた偶奇の整数で決まる。二点の交換で新しい同一視が生じる。共通のBell点では両順序が既に同型である。
* 既存の [七次の一辺の逆](../../sections/septic_inverse.tex) を用いる。二点で消える各四空間から積の核を取る。三交換子の一意性により、六関係を戻したとき二つの枠を五空間に貼り合わせられる。

### 正準割線曲面

[直線成分を含む割線曲面](../../sections/septic_secant.tex) の正準次数は 44、構造層の Euler 数は 6。
[正準二次式](../../sections/septic_secant_sections.tex) の計算は
[指標とコホモロジーの検算](../../computations/verify_septic_secant.py) で追える。
[星からの復元](../../sections/septic_secant_recovery.tex) は生成点の冪零構造を残し、族の同型も決める。
[許容点を一つ付ける](../../sections/septic_secant_category.tex) と全域の圏とアーベル圏同値が得られる。

[調和六直線型との交点](../../sections/septic_category.tex) では、星の一次式の係数に冪零元も許す理由が見える。
座標を $(x,y,h,r,s)$ とし、中心を $(0,0,t,1,2)$、方向を $(x,y,h,0,s)$ とする。
$t^2=0$ のとき星上の割線は基底を含む。$t^3=0$ まで延ばすと中心は $xy=h^2$ を満たさず、
小行列式に $-t^2(x-y)$ と $-2t^2(x+y)$ が現れる。剰余体上の判定だけではこの差は消える。
[具体例のテスト](../../tests/test_verify_septic_secant.py) は四方向の基底と二つの式を検査する。

### 安定曲面のモジュライ

[収縮点の六角形](../../sections/septic_hexagon.tex) では [局所検算](../../computations/verify_septic_hexagon.py) と
[節点の平滑化](../../sections/septic_secant_smoothing.tex) を参照。
[導手の二つの持上げ](../../sections/septic_secant_log.tex) と
[対称積上の対数変形](../../sections/septic_secant_diagonal.tex) による次元評価から、
[安定割線曲面の全変形](../../sections/septic_secant_moduli.tex) が曲線で記述できる。

### 許容点と分岐切断の像

[普遍曲面の中の許容点](../../sections/septic_polar_locus.tex) は、接線の交点と極で余次元 6、二捩れと切断の条件でさらに余次元 3。
[特異な商の上の分岐](../../sections/septic_stable.tex) を除くには、接空間が二次元となる場合の接錐も使う。
滑らかな商で反不変部分が非零なら、[二次曲面の接平面](../../sections/septic_tangent_quadric.tex) から印の候補が一意に戻る。
[閉包の正規化・導手・極小自由分解](../../sections/septic_branch_join.tex) と [分裂した二次曲面での検算](../../computations/verify_septic_branch_join.py) を参照。

### 三つの二捩れの比較

[反不変切断の零因子](../../sections/septic_branch_directions.tex) から、
[三方向の共通曲面と Atiyah 束](../../sections/septic_branch_atiyah.tex) を得る。
[二方向に固有の楕円曲線](../../sections/septic_branch_squares.tex) は平方の切断であり、単純な印は与えない。
[四頂点の符号と非分裂性の検算](../../computations/verify_septic_atiyah.py) を参照。

### 滑らかな楕円商上の四重被覆と節曲線の対称積

[正規化の Albanese 多様体](../../sections/septic_singular.tex) で
[被覆変換の四元群](../../sections/septic_singular_deck.tex) が内在的に決まる。
[商の特異集合からの復元](../../sections/septic_singular_curve.tex) は曲線同型も決める。

[同じ二捩れが許す直交する二商](../../sections/septic_torsion.tex) は
[特異点の二枝の符号](../../sections/septic_torsion_sign.tex) で区別できる。
[抽象曲面の Torelli 性](../../sections/septic_torsion_surface.tex) が合流点にも延びる。

[長さ 2 の Hilbert スキーム](../../sections/septic_hilbert.tex) は
[割線の Plücker 束が双対化束](../../sections/septic_hilbert_canonical.tex) となる。
[正準次数 1 の曲線だけを縮める](../../sections/septic_hilbert_lines.tex) と対称積の被覆に戻る。

[平坦な曲面族と安定性](../../sections/septic_marked.tex) は重複度二までを安定境界に含む。
[曲面上の許容点](../../sections/septic_marked_point.tex) を一つ指定すれば
[滑らかな楕円商上の圏](../../sections/septic_marked_category.tex) を全て復元できる。

可約な節曲線では [正規化成分と自己交叉数](../../sections/septic_nodal.tex) を使う。
[動く端ごとの双対グラフ](../../sections/septic_nodal_graph.tex) により
[三点と四点の有理成分](../../sections/septic_nodal_rational.tex) の余分な射影同型を排除する。

[対称積成分の全同型](../../sections/septic_symmetry.tex) を貼り合わせると
[節曲線の第二対称積の全同型](../../sections/septic_symmetry_full.tex) が分かる。
[標準曲線が安定なら抽象対称積と一点](../../sections/septic_symmetry_category.tex) が圏を決める。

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

## 二色の整域性と調和六直線型

[飽和と両側Noether性](../../sections/split_noetherian.tex) は、各色が二文字で、色をどちらの順にまとめても積が同型になるときに使える。
一色の個数を固定した飽和イデアルは、他方の二変数上で自由になる。階数の差は最初に非零になると1に固定され、
基底の次数の総和もやがて一次式になる。生成次数の一様な上界を証明してから、逆に最初のイデアルに戻す。
特に [可逆二平面分解](../../sections/split_inverse_windows.tex) と [重み付きの持上げ](../../sections/invariant_line_filtered_lifts.tex) に適用できる。
これは全次数の証明である。

[調和六直線型の圏](../../sections/mixed_category.tex) では、六直線の被約グラフに順序付きの二線束が付く。
二つの三重点を結ぶ枝の輸送を `d`、各三重点から中心の直線上の点へ至る枝の輸送を
`c,-c,e,-e` と書く。いずれも二線束の比で測る。
`s=c/(d e)` の符号と逆数が選択に依存し、`m=s²+s⁻²` が完全不変量になる。

| 値 | 自己同型の成分群 | 点対応 | 通る他成分 |
|---|---|---|---|
| −2 | 四次巡回群 | 二重の直線を含む | 双楕円七次曲線型 |
| 2 | クラインの四元群 | 被約 | 複比六直線型 |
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

## 三次曲面鉛筆型の三次曲面

[原始三重曲線と鉛筆](../../sections/cubic_pencil_category.tex) を参照。
中心一次の印を選び、三生成商の巡回三次を可換化する。
その零点が滑らかなら印は一意で、種数十の三重曲線と、被約曲線の正則微分が圏を決める。
被約曲線がFermat三次に同型なら微分は非零とする。
三生成商の点スキームが滑らかという条件とは異なる。

* 余法線の次数は −3 である。被約曲線上でその逆に制限されるシータ特性の切断次元が4であることを課す。
* 完備線型系による埋込みから三次曲面の鉛筆が戻る。任意の滑らかな一枚を取ると、被約曲線は反標準、三重曲線はその三倍である。
* [印付き逆構成](../../computations/cubic_pencil_category.py) の入力は平面を `t=0` とした三次式と、剰余の分子の係数である。平面三次は非被約でもよいが、零多項式は除く。三次式と分子の共通倍率、`t³` の加算を無視する。実装は有理係数で、極の階数は代数閉包上で判定する。印と二位置の同定を仮定する。

```sh
python3 computations/verify_cubic_pencil_category.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_pencil_category import x, y, z, t, relations, pencil, smooth
g = x**3+y**3+z**3+t*x*y+t**2*z
edge = relations(-2*g+7*t**3, 4)
assert smooth(g) and pencil(edge) == (g, -2)
print(edge.rank(), pencil(edge))
PY
```

### 楕円曲線の六乗の中の鉛筆

平面三次が滑らかなら、[六点の商](../../sections/cubic_six_points.tex) の孤立特異点を通る [反標準次数8未満の整曲線](../../sections/cubic_six_curves.tex) を使える。偏極と正則微分を保つ曲線同型が六点の商に誘導する同型を用いる。次数4か2の曲線からはその一点の六点配置を選んで反標準三次曲面を作り、三重平面を加えればよい。このとき孤立特異点は避ける。曲線を指定せず孤立特異点自体を与える場合が巡回三次の鉛筆に対応する。

[退化した直線の合流](../../sections/cubic_six_lines.tex) に使う群は、六点の安定群のうち消える根の鏡映で生成される部分群である。[判別因子と完全線型系](../../sections/cubic_six_theta.tex) は商の上での重みと楕円曲線の六乗の偏極を結ぶ。二倍の偏極の不変部分が上の整曲線を指定する。ここでの商の重み付き射影表示は楕円曲線上のWeyl群の商の型E6の場合であり、その表示自体に新規性は主張しない。

```sh
python3 computations/cubic_six_points.py
python3 -m unittest discover -s tests -p test_cubic_six_points.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_six_points import E, ROOTS, weyl_orbit
lines = weyl_orbit(E[0])
print(len(lines), len(weyl_orbit(ROOTS[0])))
PY
```

七座標の交点形式は第一座標だけ正符号である。全根の対称積の和、二十七直線の置換、孤立特異点の上での17280通りの六点の標識を検算する。

### 三次元の基点から楕円曲線と圏を復元する

[平面三次の特異点](../../sections/cubic_theta_plane.tex) から [局所の鏡映被覆](../../sections/cubic_theta_nodes.tex) を取る。平面切断は滑らかである。変曲接線上の二つのA2、Fermat三次でのD4の二種類でだけ完全交叉に通常二重点が生じる。九つの接線から6480点、Fermatの場合にはさらに810点を得る。

[Albanese空間と偏極](../../sections/cubic_theta_albanese.tex) は基点の抽象三次元多様体から戻る。次数二の楕円曲線は平行移動を除き三十六本ある。これらに対応する対合からW(E6)を得る。[圏の分類](../../sections/cubic_theta_category.tex) で必要なのは、三次元多様体と、一形式の軌道と、商の中の曲線または孤立特異点である。埋込み、変曲点、Weyl群の基底の指定は不要である。

```sh
python3 computations/cubic_theta_nodes.py
python3 -m unittest discover -s tests -p test_cubic_theta_nodes.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_theta_nodes import node_counts, parabolic_orders
print(node_counts(), [51840//n for n in parabolic_orders()])
PY
```

[検算](../../computations/cubic_theta_nodes.py) は二つの非退化な二次部分、符号付き四根のJacobian、極大放物部分群の位数を含む。解析的な族の規格化とAlbaneseの議論は本文の証明を用いる。

### 滑らかな種数七曲線を一つ固定する

[二重被覆と四つの平方根](../../sections/cubic_four_roots.tex) を用いる。各平方根が許す分岐式の錐は共通の射影八次元空間を張る。[二つの錐の交わり](../../sections/cubic_four_surface.tex) は次数四のVeronese曲面と次数十二の楕円線織曲面である。前者の分岐因子は全て二倍である。[三つ同時の排除](../../sections/cubic_four_triple.tex) は分岐の重複も許し、零でない切断全てに成立する。

[圏の個数](../../sections/cubic_four_category.tex) には底の微分も固定する。許容な平方根は一般に一つで、二つあれば非零の微分では異なる二つの圏を得る。零微分を許すと同一視が増える場合がある。

```sh
python3 computations/cubic_four_roots.py
python3 -m unittest discover -s tests -p test_cubic_four_roots.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_four_roots import example
print(example())
PY
```

[検算](../../computations/cubic_four_roots.py) は三根の比の二つの最終式、例外の場合の二次小行列式と明示例を扱う。明示例では平面三次が `x³+y³+z³=5xyz` で、三つのアフィン座標で分岐の特異点のイデアルがいずれも単位イデアルになる。

[種数七の像の正規化](../../sections/cubic_contact_moduli.tex) は六次元で、印の交換で枝が一つになるかを判定する。種数七が滑らかなら [有限の各特異曲面](../../sections/cubic_contact_smooth.tex) は通常二重点一つか尖点一つを持つ。[二十七直線の交点対応](../../sections/cubic_contact_prym.tex) から底の楕円曲線と二重被覆を復元する。対角との交点数18は全て三重平面から来る。

[モノドロミー](../../sections/cubic_contact_rotations.tex) は通常二重点があればW(E6)全体。四尖点なら、[臨界点が同一平面上](../../sections/cubic_contact_tetrahedron.tex) のとき巡回三次で位数648、四面体なら行列式の核で位数25920となる。

```sh
python3 computations/cubic_contact_monodromy.py
python3 computations/cubic_contact_tetrahedron.py
python3 -m unittest discover -s tests -p test_cubic_contact_monodromy.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_contact_monodromy import rotations, REFLECTIONS
print(len(rotations()),len(set(REFLECTIONS)))
PY
```

最後の二数は240と36。積分解は21528組で、大きさ144、1944、19440の三軌道。第一軌道は直線に推移的でない。四面体の存在は法17でJacobianが14の解と最高次三次の滑らかさを使う。

### 特異な接触曲線の圏と偏極の交換

[可約・非被約を含む楕円商の一意性](../../sections/cubic_four_singular.tex) と
[許容平方根の同一視](../../sections/cubic_four_singular_cover.tex) により
[非零微分では Veronese 曲面上で二つの偏極が一圏を与える](../../sections/cubic_four_singular_class.tex)。

[平方根を交換する群](../../sections/cubic_four_exchange.tex) の作用で
[九本の母線と三十六点](../../sections/cubic_four_exchange_involution.tex) および
[四回転で加わる十八点](../../sections/cubic_four_exchange_complete.tex) を得る。

[九つの符号の行列](../../sections/cubic_four_split.tex) と
[共線三点への帰着](../../sections/cubic_four_split_triples.tex) から、
[可約接触曲線の十二本の鉛筆](../../sections/cubic_four_split_pencils.tex) を得る。

[三平方の平面を交換する条件](../../sections/cubic_four_splitmark.tex) は
[二乗がマイナス二倍の自己準同型](../../sections/cubic_four_splitmark_fricke.tex) で決まる。
[二圏を与える可約曲線は一つ](../../sections/cubic_four_splitmark_class.tex) である。

[平行移動のグラフ上の切断](../../sections/cubic_four_etale.tex) と
[四つの変曲点での符号変更](../../sections/cubic_four_etale_sign.tex) から
[エタール正規化での Veronese 曲面と二十七点](../../sections/cubic_four_etale_extra.tex) を得る。

[孤立点での平方根の一意性](../../sections/cubic_four_etalezero.tex) と
[半分の分岐因子の重複](../../sections/cubic_four_etalezero_divisor.tex) を示し、
[エタール正規化での圏の一意性](../../sections/cubic_four_etalezero_class.tex) を得る。

[正規化と一元・二元の重み付き集合](../../sections/cubic_normal.tex) から
[微分または一枝での決定](../../sections/cubic_normal_unique.tex) と
[二つの商の可換な場合への帰着](../../sections/cubic_normal_commute.tex) を得る。

[二組の分岐四点](../../sections/cubic_normal_four.tex) の共通部分が
[跡の線束](../../sections/cubic_normal_four_trace.tex) を決め、
[反転の平方根への作用](../../sections/cubic_normal_four_square.tex) が重みの偶奇で分かる。

[Weierstrass形の接触条件](../../sections/cubic_normal_swap.tex) から
[偏極を交換する反転の六次式](../../sections/cubic_normal_swap_line.tex) と
[重みの総和が二以下となる障害](../../sections/cubic_normal_swap_bound.tex) を得る。

[重み三の点の位置](../../sections/cubic_normal_inverse.tex) と
[分岐二点の積が二倍となる条件](../../sections/cubic_normal_inverse_double.tex) により、
[整な接触曲線を点付き正規化から復元](../../sections/cubic_normal_inverse_curve.tex) する。

[二成分の貼り合わせの因子](../../sections/cubic_normal_split.tex) と
[その重みと変曲点](../../sections/cubic_normal_split_weights.tex) から
[全被約曲線の復元と非被約の場合](../../sections/cubic_normal_split_all.tex) を得る。

[有理成分の内在的な縮約](../../sections/cubic_direction.tex) と
[長さ二での射影直線の付加](../../sections/cubic_direction_attach.tex) により
[接触方向の曲線が区別する圏](../../sections/cubic_direction_category.tex) を求める。

[九つの長さ三の点](../../sections/cubic_direction_map.tex) から
[三重平面の値を指定しない直線の写像](../../sections/cubic_direction_map_inverse.tex) で圏を分類する。
[交点対応の三角形](../../sections/cubic_direction_map_graph.tex) からも偏極が戻る。

[六次元局所系の分岐](../../sections/cubic_direction_norm.tex) と
[負の固有空間の次元](../../sections/cubic_direction_norm_euler.tex) を使うと
[正規化でのノルム公式](../../sections/cubic_direction_norm_trace.tex) は全ての特異化で成り立つ。

[正規化の交点対応と一枚の曲面](../../sections/cubic_incidence.tex) に対し
[楕円部分の偏極の次数](../../sections/cubic_incidence_dual.tex) と
[有理成分の個数](../../sections/cubic_incidence_vertical.tex) を判定する。

[九変曲点のアフィン平面](../../sections/cubic_incidence_affine.tex) による
[平行移動の剛性](../../sections/cubic_incidence_affine_constants.tex) から、
[正規化が分岐または分裂するとき圏は一つ](../../sections/cubic_incidence_affine_category.tex) と分かる。

[三角形の和による核の抽出](../../sections/cubic_incidence_lift.tex) と
[四十五の三角形](../../sections/cubic_incidence_lift_period.tex) を使い
[六点の商への持上げ](../../sections/cubic_incidence_lift_marks.tex) を構成する。

[二次同種写像による重みの二倍化](../../sections/cubic_incidence_theta.tex) は
[一次項から二次項への線型同型](../../sections/cubic_incidence_theta_linear.tex) を誘導し、
[反標準次数二の曲線を次数四の曲線に移す](../../sections/cubic_incidence_theta_curve.tex)。

[反転で割った方向の曲線](../../sections/cubic_incidence_common.tex) は
[三つの核に共通の正規化と交点対応](../../sections/cubic_incidence_common_graph.tex) を与え、
[Veronese曲面と持上げ可能性](../../sections/cubic_incidence_common_plane.tex) が一致する。

[双対同種写像の引戻し](../../sections/cubic_incidence_kernel.tex) と
[共通の十二次因子の対分け](../../sections/cubic_incidence_kernel_glue.tex) から
[正規化の交点対応に高々三圏](../../sections/cubic_incidence_kernel_class.tex) を得る。

[交点対応の自己同型群](../../sections/cubic_incidence_symmetry.tex) から
[零微分での圏の個数](../../sections/cubic_incidence_symmetry_zero.tex) と
[特別な二曲線上の全因子](../../sections/cubic_incidence_symmetry_divisor.tex) を決定する。

[順序のない三点とHodge線束](../../sections/cubic_incidence_moduli.tex) 上で
[三圏を置換する対称群](../../sections/cubic_incidence_moduli_group.tex) は
[重複する因子の両層](../../sections/cubic_incidence_moduli_square.tex) でも現れる。

[推移的な部分群の有理既約性](../../sections/cubic_incidence_forget.tex) により、
[一つの微分で隣接行列](../../sections/cubic_incidence_forget_form.tex) が戻り
[連結な正規化の写像の圏](../../sections/cubic_incidence_forget_curve.tex) を区別できる。

[鏡映の張る二つの根系](../../sections/cubic_incidence_root.tex) と
[三平面の置換による分岐の下限](../../sections/cubic_incidence_root_rank.tex) により
[一つの鏡映から全 Weyl 群](../../sections/cubic_incidence_root_full.tex) を得る。

[二つの分岐の和](../../sections/cubic_incidence_transitive.tex) を満たす
[六分割の全生成群](../../sections/cubic_incidence_transitive_count.tex) を求め、
[連結なら合流を含め三群](../../sections/cubic_incidence_transitive_group.tex) と示す。

[対称な十点の一意性](../../sections/cubic_incidence_orbit.tex) により
[連結な正規化の写像の全ファイバー](../../sections/cubic_incidence_orbit_inverse.tex) を求める。
[種数一の等差条件と一対の印](../../sections/cubic_incidence_orbit_pair.tex) で核も分かる。

[回転の三次曲面への降下](../../sections/cubic_incidence_cyclic.tex) と
[二変数三次の二重根](../../sections/cubic_incidence_cyclic_polynomial.tex) から
[種数四と七を結ぶ巡回六重被覆](../../sections/cubic_incidence_cyclic_cover.tex) を得る。

[種数一で三つの核を巡回する変換](../../sections/cubic_incidence_nine.tex) と
[九枚のアフィン群](../../sections/cubic_incidence_nine_group.tex) を求め、
[三つの種数の中間曲線](../../sections/cubic_incidence_nine_flex.tex) を変曲点で記述する。

[四臨界値の次数](../../sections/cubic_four_values.tex) を計算し、
[二変数の座標による商](../../sections/cubic_four_values_quotient.tex) と
[種数七の巡回鉛筆](../../sections/cubic_four_values_smooth.tex) を対応させる。

[ただ一つの逆の共役類](../../sections/cubic_four_hurwitz.tex) で無限遠を識別し、
[組紐の作用](../../sections/cubic_four_hurwitz_braid.tex) から
[変曲点の写像による復元](../../sections/cubic_four_hurwitz_inverse.tex) を得る。

[相対ホモロジー上の捻り](../../sections/cubic_four_division.tex) を使い、
[差の三等分](../../sections/cubic_four_division_natural.tex) から
[三捩れでない点を持つ楕円曲線](../../sections/cubic_four_division_point.tex) を得る。

[臨界多項式](../../sections/cubic_four_square.tex) を平方と立方の和にし、
[有限点の公式](../../sections/cubic_four_square_inverse.tex) と
[二捩れでの復元](../../sections/cubic_four_square_infinity.tex) を与える。

[射影同型の符号](../../sections/cubic_four_form.tex) と剰余を合わせ、
[楕円曲線と一点と二次微分での圏の分類](../../sections/cubic_four_form_class.tex) と
[二符号の合流](../../sections/cubic_four_form_count.tex) を得る。

[三等分多項式と二次微分](../../sections/cubic_four_tate.tex) を結び、
[四方向で分岐する曲線](../../sections/cubic_four_tate_curve.tex) と
[二つの特別な底での商](../../sections/cubic_four_tate_special.tex) を求める。

[全衝突での鉛筆の同型](../../sections/cubic_four_collision.tex) を確認し、
[二つの判別因子](../../sections/cubic_four_collision_factors.tex) と
[重複の型](../../sections/cubic_four_collision_types.tex) を決める。

[節点の二枝](../../sections/cubic_four_node.tex) を無限遠と組にして
[四点の複比](../../sections/cubic_four_node_cross.tex) を得る。
[種数四で圏を分類](../../sections/cubic_four_node_category.tex) する第二の数は二重極の係数である。

[滑らかな部分に残る三等分点](../../sections/cubic_four_jacobian.tex) と
[一般化Jacobian](../../sections/cubic_four_jacobian_inverse.tex) で同じ値を持つ単純点を扱い、
[二対・三重・四重の残り](../../sections/cubic_four_jacobian_exception.tex) を区別する。

[一周の三乗](../../sections/cubic_four_sign.tex) から
[九点独立な符号交換](../../sections/cubic_four_sign_group.tex) を得る。
[巡回形全域の幾何的な判別](../../sections/cubic_four_sign_summary.tex) では特異曲面の個数と長さを使う。

### 中心から作る第二の三次曲面の鉛筆

[低次の外導分](../../sections/central_casimir.tex) と [点三次を切る式の中心性](../../sections/central_casimir_curve.tex) から [独立な二つの中心三次式](../../sections/central_casimir_lift.tex) を得る。一般点の可除環の中心は全域で一変数有理関数体を含む。可換化の三次と点三次は区別する。

### 各有限ファイバーの無限遠と一般点の中心

点三次が滑らかで平行移動が無限位数なら、[中心の二生成元](../../sections/central_fibres.tex) が戻る。[全ての有限ファイバー](../../sections/central_fibres_surface.tex) は整域で、無限遠に同じねじれ斉次座標環を持ち、[一般点の中心](../../sections/central_fibres_center.tex) は二つの三次式の比の有理関数体に等しい。

### 一般点から点三次を取り戻す

[ねじれ斉次座標環の両側イデアルと可換化](../../sections/central_valuation.tex) により、[中心上自明で剰余が可換な正規化離散付値](../../sections/central_valuation_unique.tex) は一意である。剰余と共役から [楕円曲線、平行移動、三生成商](../../sections/central_valuation_inverse.tex) が戻る。

### 一般ファイバーの単純性

[自由分解の行列式](../../sections/central_simple.tex) を楕円曲線上で取り、非捩れ移動に矛盾する一次増大を除く。[中心の一般ファイバーの単純性](../../sections/central_simple_generic.tex) が従い、[付値の一意性](../../sections/central_simple_places.tex) から剰余条件を外せる。

### 三重平面での剰余とOre可除環の区別

[平面の可除環の唯一の付値](../../sections/central_residue.tex) では移動が三倍となる。[可換体上の一変数のOre拡大](../../sections/central_residue_ore.tex) と区別できる。この可除環が [三重の極での剰余](../../sections/central_residue_pole.tex) となる。

### 有限の値での一次元表現と錐

[有限の値での二つの核](../../sections/central_character.tex) のうち、一次元表現が付値から得られるなら [一次項の階数](../../sections/central_character_rank.tex) が零になる。[錐の頂点](../../sections/central_character_cone.tex) でちょうどこれが起こる。

### 無限遠を見分ける二つの重み

[二つの重み](../../sections/central_weights.tex) の不等号が真なら [記号環](../../sections/central_weights_symbols.tex) は中心変数を一つ加えたねじれ斉次座標環になる。[剰余可除環の作用](../../sections/central_weights_residue.tex) は分岐指数倍の平行移動である。

### 一般点から直線と全ての曲面の一般点を復元する

[有限ファイバーの付値](../../sections/central_line.tex) が一意となる条件から、[二段の付値で中心の射影直線の全点](../../sections/central_line_flags.tex) が得られる。錐以外では [無限遠とアフィン直線](../../sections/central_line_intrinsic.tex) が区別され、錐では二点の組と圏自身が戻る。

### 二つの特別な値を区別する

[各点の上の有理区間](../../sections/central_interval.tex) の座標は整数だけしか動かせない。[端点の法一での違い](../../sections/central_interval_order.tex) から錐でも無限遠と頂点は区別でき、[分数の二つの次数](../../sections/central_interval_degree.tex) も戻る。

[二変曲接線の比](../../sections/central_flex.tex) から分岐の向き付き三捩れをもつ可除環を作る。[巡回三次曲面の二直線の差](../../sections/central_flex_order.tex) が平面上の階数九の代数を与え、単純の三枚被覆は元の三捩れから戻る。[誘導した加群の射](../../sections/central_flex_induction.tex) は三次曲面上の三つの線束のコホモロジーで計算できる。鉛筆の三次曲面と、この補助的な巡回三次曲面を区別する。

[三つの軌道](../../sections/central_triad.tex) を、互いに交わらない三直線とその全てに会う三直線で作る。六点の吹上げで九線束の生成を示すと [三項の充満強例外列](../../sections/central_triad_full.tex) が得られる。[合成は三重被覆上の二線束の積](../../sections/central_triad_curve.tex) であり、二線束の差は非零の三捩れである。

[三項の延長](../../sections/central_nine.tex) の九歩は平面の三次捻りである。全次数の合成と十分先の生成から [位数九のSklyanin平面の尾部との同値](../../sections/central_nine_heart.tex) を得る。[平面のアーベル圏と有界導来圏](../../sections/central_nine_classes.tex) は楕円曲線と移動点の三倍が生成する部分群で分類される。分裂中心拡大では移動点そのものを要する。

[二つの二次拡大の比較](../../sections/central_ninth.tex) で三歩の次数移動が逆Serre関手の二シフトと分かる。[三乗根は九つ](../../sections/central_ninth_roots.tex) で、共役で割ると九類または三類となる。[平面の圏と三乗根](../../sections/central_ninth_cones.tex) の組が位数九の四生成分裂中心拡大を分類する。被覆変換の向きはSerre関手が決める。

[一点での延長](../../sections/central_del_pezzo.tex) を使うと平面の表示を直接持たない二次曲面も扱える。[全ての滑らかなdel Pezzo曲面での構成](../../sections/central_del_pezzo_order.tex) と [圏からの復元](../../sections/central_del_pezzo_classes.tex) で、曲面と滑らかな反標準曲線と非零三捩れの組が階数九の所定の代数のアーベル圏と有界導来圏を分類する。被覆だけでは三捩れの符号が消える。

[二線束からの逆構成](../../sections/central_quiver.tex) では三捩れの指標のほか、変曲点を三組に分けたうちの一組を記録する。[箙](../../sections/central_quiver_arrows.tex) の各始点は被覆への一つの持上げを選ぶ。[代数の同型と導来同値](../../sections/central_quiver_classes.tex) を比べると、自己同型のない三次曲面の三つ組では同じ導来圏を与える九頂点の代数がこの形で52488類ある。

[双有理な反標準系](../../sections/central_crepant.tex) の切断環と一般点の復元は固定因子を許す。[非錐の三次曲面の最小解消](../../sections/central_crepant_cubic.tex) では合流した六点も含めて曲面と滑らかな平面切断と三捩れが導来圏から戻る。[収縮曲線の球面捻り](../../sections/central_crepant_twist.tex) は組紐関係を満たし、共通シフトを除いても心を保たない。

[射影錐の解消](../../sections/central_scroll.tex) では零と無限遠の二切断に逆の留数を置く。[二つの楕円曲線の導来圏の貼合せ](../../sections/central_scroll_blocks.tex) となり有限の充満例外列を持たない。[収縮する切断](../../sections/central_scroll_classes.tex) は反標準系の固定成分であり、錐と平面切断と三捩れは導来圏から戻る。

[自然変換の環](../../sections/central_derived_pencil.tex) で一歩の変換を三乗すると平面切断、[九乗で切る](../../sections/central_derived_pencil_residue.tex) と種数十の三重曲線が戻る。微分の値を付けた [曲面の圏による分類](../../sections/central_derived_pencil_classes.tex) は鉛筆の全ての三次曲面を許す。非零三捩れと一枚を選び直して得る三角同値類の集合は、二つの四生成圏が同値なら一致し、非同値なら交わらない。

[被覆上の反標準類](../../sections/central_marking.tex) はノルムが切断の偏極である三つの線束の一つになる。[二次変換](../../sections/central_marking_action.tex) がこれを保ち、切断の同定と倍率を保つ範囲で [17496枚の連結被覆が三つ](../../sections/central_marking_group.tex) 現れる。固定した切断の偏極を保つ平行移動は三成分を入れ替える。

[八十一枚の連結被覆](../../sections/central_line_lifts.tex) は種数十九である。種数七の接触曲線が滑らかで、二十七直線の群が全Weyl群か行列式一の部分群なら、[平行移動部分](../../sections/central_line_lifts_kernel.tex) が全て現れ、[一本の鉛筆の上でも各17496枚が連結](../../sections/central_line_lifts_group.tex) となる。

[四周回を標準化](../../sections/central_cyclic_lifts.tex) すると第四成分に二次元が残る。[位数648の鉛筆](../../sections/central_cyclic_lifts_character.tex) で三捩れが回転に固定されると平行移動部分は位数27、他では729である。[固定点の引戻し](../../sections/central_cyclic_lifts_norm.tex) が指定する成分では [十一の連結成分](../../sections/central_cyclic_lifts_components.tex) に分かれる。残り二つでは各七つで、回転に固定されない三捩れなら各一つである。

[分岐因子の三捩れ対称性の排除](../../sections/central_nineteen.tex) により、[種数十九の抽象曲線](../../sections/central_nineteen_quotient.tex) から二重被覆と三重被覆が同時に戻る。[偏極と微分を添える](../../sections/central_nineteen_classes.tex) と三捩れの部分群を選んだ圏を分類できる。[八十一枚の写像](../../sections/central_nineteen_map.tex) を残せば、全ての点で分岐する唯一のファイバーから偏極も戻る。

[シータの基底から順に特異点を取る](../../sections/central_prym_torelli.tex) と、最小の正次元の層から [割線の交点と双対多様体内の曲線](../../sections/central_prym_torelli_curve.tex) が得られる。[偏極同型の持上げ](../../sections/central_prym_torelli_group.tex) により、[六次元と十八次元の偏極Prym](../../sections/central_prym_torelli_classes.tex) から接触曲線とその三重被覆がそれぞれ戻る。

[四つの特異点を解消](../../sections/central_prym_surface.tex) すると、標準束が豊富な [一般型曲面](../../sections/central_prym_surface_albanese.tex) が得られる。[抽象曲面からの復元](../../sections/central_prym_surface_intrinsic.tex) は二捩れによる四本の交換を除いて一意である。[余法線束の平方根と微分](../../sections/central_prym_surface_classes.tex) を一本に指定すれば、圏と三捩れを選んだ圏をそれぞれ分類できる。

[二つの一般型曲面を結ぶ次数九の射](../../sections/central_prym_nine.tex) の分岐に [四本の種数七曲線とその持上げ](../../sections/central_prym_nine_branch.tex) が現れる。[中間曲面](../../sections/central_prym_nine_elliptic.tex) では有限な共役類を持つ基本群の元からエタール三重被覆を取り出し、[射を忘れても圏を復元](../../sections/central_prym_nine_inverse.tex) できる。

[標準曲線の割線](../../sections/central_prym_dominance.tex) を使うと、第二対称積の有限エタール被覆からの射も [楕円曲線の射の引戻し](../../sections/central_prym_dominance_base.tex) に帰着する。[全支配射をノルムで表示](../../sections/central_prym_dominance_maps.tex) でき、[次数九と三の射は一意](../../sections/central_prym_dominance_nine.tex) になる。終域の同型を許す。

[三捩れの全体で二因子を貼り合わせる](../../sections/central_prym_gluing.tex) と十八次元の偏極Prymになる。十二次元因子の [符号数が十二ずつの偶ユニモジュラー格子](../../sections/central_prym_gluing_lattice.tex) と [被覆変換群](../../sections/central_prym_gluing_group.tex) は偏極から決まる。格子の形式は全体の符号を除く。[貼合せの逆構成](../../sections/central_prym_gluing_inverse.tex) は次数三十六の曲線を使う。

[十二次元因子の周期の微分](../../sections/central_prym_jet.tex) から、[階数二の曲線と二本の等方直線](../../sections/central_prym_jet_rank.tex) で底と三捩れを取り出す。[底の変形が消える超平面](../../sections/central_prym_jet_branch.tex) で分岐を切る。[圏への逆](../../sections/central_prym_jet_categories.tex) では接触条件を課す前の楕円二重被覆の全変形を二次まで使う。

[偏極を忘れた周期像](../../sections/central_prym_isogenies.tex) の二次までを保つ [有理Hodge同型](../../sections/central_prym_isogenies_kernel.tex) の自由度は、底の同型以外に三乗根の体の非零元である。[同種対応の両射影](../../sections/central_prym_isogenies_incidence.tex) から、十二次元の族で [一般には偏極同型類、非常に一般には同種類](../../sections/central_prym_isogenies_generic.tex) による復元を得る。接触の部分での一般性は別に要る。

[四次のKoszul関係](../../sections/central_prym_koszul.tex) の次元が六で縮約が二十四次元なら、接触の接空間から全変形の接空間が戻る。[二階微分の対称性](../../sections/central_prym_koszul_extension.tex) でもう一度この操作を行い、[偏極も巡回群も指定せずに復元](../../sections/central_prym_koszul_jets.tex) できる条件を得る。

[留数による五方向](../../sections/central_prym_ranks.tex) を [二偏極の点で計算](../../sections/central_prym_ranks_example.tex) し、[両方の枝の稠密開部分](../../sections/central_prym_ranks_open.tex) で三つの階数条件を得る。[局所周期の枝から偏極が戻る](../../sections/central_prym_ranks_branches.tex) ので、二つの圏を同じ周期の一点からは区別できない場所にも適用できる。

[接触の一般点でのTorelli](../../sections/central_prym_generic.tex) は比較相手に接触条件を課さない。[四つの因子](../../sections/central_prym_generic_four.tex) は一般に偏極同型でなく、非常に一般には互いに同種でない。[圏の比較](../../sections/central_prym_generic_category.tex) は一組の周期と復元した底上の微分で足りる。

[全三捩れの被覆](../../sections/central_prym_ninefold.tex) から四十八次元の偏極Prymを得る。偏極の核で自明な群の固定部分として [四つの因子](../../sections/central_prym_ninefold_four.tex) が戻る。[偏極直積には分かれず](../../sections/central_prym_ninefold_product.tex)、[一般の圏の分類](../../sections/central_prym_ninefold_category.tex) に三捩れの指定が要らなくなる。

[特異な二重被覆の一般化Prym](../../sections/central_prym_singular.tex) は、ノルムが自明な階数一捩れなし層の [安定化群の順序](../../sections/central_prym_singular_stabilizer.tex) から各特異点の因子を分けられる。[節点と尖点の拡大類](../../sections/central_prym_singular_extension.tex) で位置が戻り、[偏極と安定化群による復元](../../sections/central_prym_singular_torelli.tex) は正規化が六点以上で分岐すれば重複度を問わない。

[正規化に分岐が残るとき](../../sections/central_prym_flex.tex) は九枚の被覆に引き戻す。[二つの完全線型系の変曲点](../../sections/central_prym_flex_augmentation.tex) を使う補助二重被覆なら、[滑らかな底の全域](../../sections/central_prym_flex_category.tex) で二偏極、偶数重の分岐と零切断を含めて圏を区別できる。補助Prymの次元は三十三と二十七である。

### 三次曲面鉛筆型の全域と八交叉

[全域の定理](../../sections/cubic_boundary.tex) では次の四種を区別する。

* 切断を指定した三重曲線と双対化層の切断。平面三次が既に非被約でもよい。
* アフィン二次曲面の鉛筆。二次部の階数と臨界点の有無で四種に分かれる。
* 射影直線上の次数二の因子。中心印を忘れると無限遠も忘れる。
* 射影直線上の相異なる二点の対と次数二の因子。対の順は問わず、二つの型は三形式の消滅で区別する。

後二種には因子の代わりに零多項式も許す。反転は三形式の消滅、S(2,3) は非零の三形式と平行移動対称性で認識できる。
滑らかな切断では30節点四次三様体型との交叉は与えられた非零微分について `c4 = 1296` の条件になる。

### 楕円曲線上の被覆と二十七直線

[接触曲線](../../sections/cubic_contacts.tex) からも圏を戻せる。楕円曲線と次数三の線束、微分を指定する。
被覆の跡零部分を線束の逆の二乗に取り、方程式を四次式で与える。
[Hesse形での実装](../../computations/cubic_contacts.py) は九変曲点での値から三つの平方の整合性と対称行列の階数を検査する。
許容なら二次、一次の補正と四次式の倍率を返す。有理係数を入力し、同型は複素数上で取る。

```sh
python3 computations/verify_cubic_boundary.py
python3 computations/verify_cubic_contacts.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_contacts import x, y, z, reconstruct, contact, simple_branch
q, ell = x*y+2*y*z+3*z*x, x-5*y+4*z
d = contact(2, q, ell)
a, b, scale = reconstruct(2, -5*d)
assert contact(2, a, b) == -5*scale*d and simple_branch(2, d)
print(a, b, scale)
PY
```

この例では十二の単純分岐点があり、アフィンJacobian環で三次式を掛ける作用の特性多項式は次数八で重根を持たない。
一般の種数七曲線から鉛筆への次数27の射のモノドロミーを `W(E6)` とする根系の議論は本文の証明である。

## 平面七点型と平面の七点

[圏の全域の対応](../../sections/plane_seven_category.tex) と [Geiser対合](../../sections/plane_geiser.tex) を参照。
平面の二次葉層を固定因子も含めて考える。共通因子の次数を `d` とする。
零切断は可換な一類である。

| d | 圏から復元するデータ | [逆構成](../../computations/plane_geiser.py) |
|---|---|---|
| 0 | 長さ六の部分がどれも二次曲線に載らない平面の長さ七のスキーム | `from_net` に三次式の基底を渡す。相異なる場合は `from_seven` も使える |
| 1 | アフィン直線上の次数三の因子と真の部分因子 | `from_line` に二因子の方程式を渡す。重根も許す |
| 2 | 平面二次曲線と一点 | `from_conic` に方程式と点を渡す。特異点なら三次曲面鉛筆型にも入る |

返すのは発散零の二次導分で、微分Ore拡大の三つの交換子の右辺に使う。
固定因子を除いた後の零点まで分かっても、`d=1` では固有値のアフィン同型類を落とせない。

`d=0` で相異なる七点のどの三点も共線でない場合、七点の吹上げは次数2のdel Pezzo曲面となる。
葉層の接線の写像は完備反標準系で、分岐四次曲線と七本の双接線から圏が戻る。
四次だけで比較すると一般には288類を一つにする。曲線に自己同型があるときは288個の七本組をその作用で割る。
同じ平面の長さ七の条件は [共通中心の七次](../../sections/septic_eigenscheme.tex) で証明されている。
[双楕円七次曲線型](../../sections/septic_category.tex) の種数五の標準曲線とは異なる。

```sh
python3 computations/verify_plane_geiser.py
PYTHONPATH=computations python3 - <<'PY'
from plane_geiser import from_line, u, central, fixed_divisor
for m in (1, u, u**2):
    f = from_line(u**3, m)
    print(fixed_divisor(f), central(f))
PY
```

最初の計算は七点からの四次と双接線、対合の次数と基点、非被約な例、退化した固定因子等を調べる。
また56本の交点数から互いに交わらない七本の集合を直接数え、鏡映の軌道と照合する。
二番目は固有値が三重のときの三通りの部分因子である。最後の一つだけが三次曲面鉛筆型にも入る。

## 複比六直線型、等調和五直線型、Gaussian型とEisenstein型の曲線

[複比六直線型](../../sections/extra_category.tex) は二直線の上の四点ずつを四本で結んだ抽象曲線から戻る。
交点の順序は付けない。四本のうちどの二本を同符号にするかは起点に依存する。
[計算](../../computations/arm_curves.py)は有理数の同次座標を取り、結線を0から数え、0を含む側で分割を表す。

```sh
python3 computations/verify_arm_curves.py
python3 computations/verify_elliptic_fixed_curves.py
PYTHONPATH=computations python3 - <<'PY'
from arm_curves import partitions, kernel, invariant
from split_inverse import recover
p = [(0,1), (1,0), (1,1), (2,3)]
q = [(0,1), (1,0), (1,1), (2,1)]
print(invariant(p,q))
for pair in partitions(p,q):
    print(pair, recover(kernel(p,q,pair)))
PY
```

最後の例の無標識類は `(-17/4, 0)` で、第二座標は三重点数である。
起点を取ると一辺から `-1/4` と `-4` が戻る。三重点数が一と二のときは前者が例外二鎖、
後者が調和六直線型の `m=2` と共通の圏である。

### 端点から得る四つの二次式

[分割の交代](../../sections/bell_center.tex) と
[中心部分環上の自由性](../../sections/bell_center_finite.tex) を参照。

```sh
python3 computations/bell_center.py
python3 -m unittest discover -s tests -p test_bell_center.py
PYTHONPATH=computations python3 - <<'PY'
from bell_center import crossings
for t in crossings(2):
    print(t)
PY
```

二つの射影直線上の四点から混合関係を作り、二次式がもう一方の色の文字と
交換または反交換することを確かめる。三重点が二つの場合も逆順を使えば分割の交代が強制される。

### 二色の四元数代数

[偶数ずつの部分の積](../../sections/bell_quaternion.tex) と
[全中心と射影的な関数体](../../sections/bell_quaternion_center.tex) を参照。

```sh
python3 computations/bell_quaternion.py
python3 -m unittest discover -s tests -p test_bell_quaternion.py
PYTHONPATH=computations python3 - <<'PY'
from bell_quaternion import discriminant
print(discriminant(3))
PY
```

四文字の積で一文字目を動かした後は始点を替える。
二次形式の判別式を二つの三重点の有無とともに検算する。
中心上で次元十六の可除代数が二次拡大の後で四元数代数の行列環になる。

### 種数一の二重被覆と二つの多角形

[判別曲線の被覆](../../sections/bell_cover.tex) と
[無標識の圏への逆構成](../../sections/bell_cover_inverse.tex) を参照。

```sh
python3 computations/bell_cover.py
python3 -m unittest discover -s tests -p test_bell_cover.py
PYTHONPATH=computations python3 - <<'PY'
from bell_cover import U, ratios
print(sorted(value.subs(U, 3) for value in ratios()))
PY
```

二色の判別式を二つの次数二の射のファイバー積に直し、二組を忘れない複比を計算する。
種数一曲線と非零二捩れは二組の四点を復元する。境界では二角形と四角形が区別する。
四角形の水平な二本のうち一本は無限遠にある。

### 分岐四次曲面

[二つの選択の消去](../../sections/bell_ruled.tex)、
[Brauer 類の分岐](../../sections/bell_ruled_residue.tex)、
[線織四次曲面から圏への逆構成](../../sections/bell_ruled_inverse.tex) を参照。

```sh
python3 computations/bell_ruled.py
python3 -m unittest discover -s tests -p test_bell_ruled.py
PYTHONPATH=computations python3 - <<'PY'
from bell_ruled import join
print(join(u=2), join(double=True))
PY
```

二色と二頂点の交換が与える母数変更、四次式の射影的な不変性、
結線への制限を検算する。一般の線織四次曲面では軸を二本とも特異点集合から取り戻せる。

### 複比六直線型の二つの境界と双有理同型

[二色の次数](../../sections/bell_birational.tex) で一変数を分離し、可除代数を [二つの四元数のテンソル積](../../sections/bell_birational_symbols.tex) として表す。指数は 4、Brauer 群での位数は 2 である。二角形と四角形の二つの境界は圏として異なるが、[可除代数は同型](../../sections/bell_birational_boundary.tex) になる。

### 可除代数から曲線と二重被覆を取り出す

[完備体に移して残る類](../../sections/bell_valuation.tex) にもう一度留数を取る。曲面の [一点の上では正の種数が現れない](../../sections/bell_valuation_curve.tex)。分離した一変数の [零点と極の上](../../sections/bell_valuation_horizontal.tex) では滑らかな場合にもとのエタール二重被覆を取り戻す。ここで扱った付値は二変数の部分体で自明なものに限る。

### 二段の分岐で現れる三つの中間曲線

二変数の部分体で非自明な付値では [二つの平方類の独立性](../../sections/bell_vertical.tex) が必要である。[二つの母数の比](../../sections/bell_vertical_ratio.tex) による計算で候補は [三つの中間曲線への二重被覆](../../sections/bell_vertical_curves.tex) に限られ、それぞれに対応する付値を構成できる。

### 複比六直線型の可除代数の同型判定

[座標の零と極の交点](../../sections/bell_division.tex) からは正の種数の被覆は増えない。[三つの中間曲線の分岐](../../sections/bell_division_axis.tex) で、二段の留数から得る正の種数の被覆は滑らかな場合にただ一つである。[双有理分類](../../sections/bell_division_inverse.tex) では滑らかな範囲で圏を復元でき、二つの境界が一つに合流する。

### 四分岐点に作用する二つの群

滑らかな場合で中心の一変数の零の付値を固定する。[四分岐点を二対に分けた直線](../../sections/bell_residue_symmetry.tex) の自己同型は [可除代数から全て実現](../../sections/bell_residue_symmetry_lift.tex) する。[アーベル圏から来る作用](../../sections/bell_residue_symmetry_abelian.tex) の像は二元群であり、通常は指数二、調和な場合は指数四となる。

### 調和六直線型の可除代数と四元群

[有理直線の二対合と量子関係](../../sections/bell_mixed_field.tex) を使い、[先頭項による付値と中心](../../sections/bell_mixed_field_center.tex) を記述する。二つの対合には共通固定点がないので [可除代数の埋込み](../../sections/bell_mixed_field_norm.tex) は係数の体で剰余を保ち、二つの指数ベクトルの行列式は奇数になる。

### 二つの Bell 成分の一般点の比較

[四乗根を有理関数で吸収](../../sections/bell_mixed_division.tex) できるので、[調和六直線型の双有理不変量](../../sections/bell_mixed_division_sign.tex) は六直線の母数の平方になる。[両成分で共通する唯一の一般点](../../sections/bell_mixed_division_meeting.tex) の上には二つの交点と複比六直線型の二角形の三類の圏がある。

### 中心の直線に残る三点

調和六直線型の母数の四乗が無限位数なら、一般点の中心は有理関数体である。[埋込みのときの奇数の局所次数](../../sections/bell_mixed_line.tex) で中心の射をすべて記述できる。[一般点は三点を自由に置換](../../sections/bell_mixed_line_action.tex) でき、アーベル圏から来る作用は恒等である。[全母数での四元群の作用](../../sections/bell_mixed_line_exclusion.tex) により、任意の次元の量子トーラスの商可除環への埋込みも排除できる。

### 等調和五直線型の一般点と二つの巡回代数

[二つの量子平面](../../sections/isolated_division.tex) で [中心式と二組の三乗根](../../sections/isolated_division_forms.tex) を作る。一般点は [有理中心の上で次数九](../../sections/isolated_division_center.tex) の可除環である。前二段の係数は [整数環での検算](../../computations/verify_isolated_split_division.py) と [四つのテスト](../../tests/test_verify_isolated_split_division.py) で再現できる。`python3 computations/verify_isolated_split_division.py` を使う。

### 三重被覆に残る楕円曲線と三捩れ点

[周期三のBrauer類](../../sections/isolated_branch.tex) で一つの変数を分離し、[最初の留数](../../sections/isolated_branch_residue.tex) で決まる三重被覆を取ると、[等調和楕円曲線と非零三捩れ](../../sections/isolated_branch_curve.tex) が分岐とその被覆で得られる。

### 正の種数の分岐が一本になる二つの付値

[最初の留数の拡大上に残る類](../../sections/isolated_places.tex) は一様化元に依存しない。[曲線体上の記号](../../sections/isolated_places_curve.tex) で [係数体に非自明な付値](../../sections/isolated_places_vertical.tex) を除けば、[可除環だけから二つの付値と等調和曲線の被覆](../../sections/isolated_places_intrinsic.tex) が戻る。

### 留数の向きと五直線

二つの付値の [正則微分の倍率](../../sections/isolated_transport.tex) は異なる。各楕円曲線の固定三捩れ部分群から [三結線と二つの等調和点](../../sections/isolated_transport_curve.tex) を作り、[横断方向までの逆構成](../../sections/isolated_transport_inverse.tex) を得る。

### 同時に残る二組の交換関係

[四つの元の交代形式](../../sections/isolated_pairs.tex) を取ると、量子トーラスと整数値で可換な剰余体を持つ可除環では非退化性が保てない。[中心正則列の記号](../../sections/isolated_pairs_symbol.tex) と [閉代表での比較](../../sections/isolated_pairs_closed.tex) から五成分を分ける。

### 二移動の比からの比較

二捩れ点付き楕円四次型で [二移動の比の平方](../../sections/isolated_index.tex) は非定数の中心元で、比自身は二固有空間を交換符号で分ける。[次数九との比較](../../sections/isolated_index_finite.tex) はWalsh、七次、Bell二成分、反転の反対階数六にも及ぶ。

### 楕円商を持つ中心一次の表示

[正規三次式と曲線上の有限作用](../../sections/isolated_cubic.tex) から、四つの例外でもスカラー交換子群は有限である。[四乗根の交換子](../../sections/isolated_cubic_elliptic.tex) は定数補正の後にも残る。三次曲面鉛筆型では滑らかな点三次の全域を等調和五直線型から分ける。

[可除環での付値と二段の留数の比較](../../sections/isolated_tame.tex) により、非可換な剰余の中心が拡大するとき、[巡回群が保つ分岐付値](../../sections/isolated_tame_fixed.tex) が必ずある。

三次曲面鉛筆型は、[固定点での順序単項式と三辺の巡回](../../sections/isolated_triangle.tex) で分け、[量子トーラスで分岐が固定されないこと](../../sections/isolated_triangle_torus.tex) で除く。従って等調和五直線型の分数体を持つ圏は [全十七成分でちょうど三類](../../sections/isolated_triangle_full.tex)。上の二付値の非空部分集合で尽きる。

### 等調和曲線の二鉛筆

[二色で作る (2,2) 曲線](../../sections/isolated_grid.tex) は滑らかで、[二つの回転](../../sections/isolated_grid_rotations.tex) の積は三捩れ平行移動である。[二つの鉛筆の積](../../sections/isolated_grid_pencils.tex) で五直線に対応する圏が戻り、[片方の鉛筆に他方の中心を加えた三次偏極](../../sections/isolated_grid_three.tex) でEisenstein型の二成分が戻る。`python3 computations/verify_isolated_grid.py` で二つの判別式と移動の式を再現できる。

### 対角環の曲面

等調和五直線型の [対角環を二次式で切る](../../sections/isolated_diagonal.tex) と等調和曲線の三捩れ移動になる。[二次曲面上の階数九の代数](../../sections/isolated_diagonal_order.tex) の [分岐曲線はその移動による商](../../sections/isolated_diagonal_cover.tex) であり、[二つの直線の鉛筆](../../sections/isolated_diagonal_class.tex) で例外の二平面のBrauer類が移る。

[二付値での分解](../../sections/isolated_open.tex) から [二方向の局所化](../../sections/isolated_open_laurent.tex) を取り、[同じトーラス作用を持つ開部分](../../sections/isolated_open_model.tex) を得る。有限個の中心斉次元を逆にした Serre 商の同値である。

[三生成環と対角環の層化](../../sections/isolated_surface_order.tex) の分岐で [三角行列の局所形](../../sections/isolated_surface_order_local.tex) を得る。[反射的な両側加群](../../sections/isolated_surface_order_morita.tex) を使うと二曲面の共通の開集合で分岐上も含めて加群圏が一致する。

### 分岐を伴う次数七の del Pezzo 曲面

[三角行列の吹上げ](../../sections/isolated_blowup.tex) では分岐の狭義変換だけが残る。[一点の核の判定](../../sections/isolated_blowup_perfect.tex) により [例外対象が一つ増える](../../sections/isolated_blowup_sod.tex)。[次数七の del Pezzo 曲面での二通りの半直交分解](../../sections/isolated_blowup_link.tex) は平面に二つ、二次曲面に一つの例外対象を足す。比較するのは三生成商と対角環の曲面である。

### 三重被覆の二点と五頂点の代数

[例外対象からの射](../../sections/isolated_five.tex) は三重被覆で選んだ点を検出する。[平面での評価](../../sections/isolated_five_plane.tex) により [五頂点の箙](../../sections/isolated_five_quiver.tex) が得られ、[二組の三つの代数](../../sections/isolated_five_classes.tex) に分かれる。同じ倍率の三つは導来同値である。

[Serre 関手の三乗](../../sections/isolated_sign.tex) から [曲面と Brauer 類](../../sections/isolated_sign_reconstruction.tex) が戻る。[二つの点が個別に固定される](../../sections/isolated_sign_surface.tex) ため、[六代数の導来同値類は二つ](../../sections/isolated_sign_classes.tex) で、反対代数で交換される。両類で同じ対角環の圏、同じ平面の圏が半直交成分として現れる。

### 分岐上の単純とシフト

[三つの単純の巡回](../../sections/isolated_heart.tex) と [正則加群の像](../../sections/isolated_heart_shift.tex) により曲面の導来同値は共通の整数シフトを除き心を保つ。[可逆両側加群](../../sections/isolated_heart_bimodule.tex) による三角関手の同定では既稿と同じ Bondal–Orlov 命題 A.3 を用いる。今回の原典再取得はできていない。

[分岐のイデアルと線束](../../sections/isolated_picard.tex) が曲面上恒等な自己同値を与える。[曲面の作用は位数 27、12、3](../../sections/isolated_picard_base.tex) で、それぞれ三重被覆に持ち上げて [両側加群の有理次数](../../sections/isolated_picard_degree.tex) と組にすれば自己同値を区別できる。

[平面](../../sections/isolated_picard_groups.tex) は位数27の群と整数の半直積、[二次曲面](../../sections/isolated_picard_groups_quadric.tex) は楕円曲線の二捩れと二方向の移動の半直積になる。[次数七](../../sections/isolated_picard_groups_seven.tex) の圏では有限位数の持上げが消え、階数三の自由アーベル群になる。五頂点の各代数の導来自己同値群はシフトを加えた階数四である。

[共通の開部分の二端](../../sections/isolated_line.tex) を重み零の中心の関数体上で加える。[全ての束の分裂](../../sections/isolated_line_bundles.tex) から二頂点で生成でき、代数閉包上の箙は交互向きの六角形である。[自己同値の底での作用](../../sections/isolated_line_group.tex) は三次拡大のノルムによる拡大縮小に限る。元の三次元の圏を区別する最小層はこの共通の模型には含まれない。

[等調和五直線型](../../sections/isolated_category.tex) の五直線では三捩れ線束と
二つの等調和点を使う。最初のスクリプトは二つの原始三乗根で、被約グラフに
どちらかの点の一次方向を加えると双一次式の核が七次元から六次元になることも調べる。
[Gaussian型とEisenstein型](../../sections/elliptic_fixed_curves.tex) では位数3で三本の結線、
位数4で二本の鎖または滑らかな二次曲線が現れる。後者の頂点は取付点での二接線の交点である。
二番目の計算は位数4で分裂・非分裂を同時に扱い、頂点を使った三関係と中心の三交換子を確認する。

## 四平面型の両側

閉代表で最初に分ける。可換類と商点を共有するかは添字保持同型で決まり、起点が不要である。
* [可換類に流入しない部分](../../sections/quantum_picard.tex) では、点対応上の二つの超平面束を取る。その比は、四面体の辺の閉路を一周する輸送を記録する。輸送が自明な面を埋める。非閉類では、二重直線と共通の直線が交わる長さ二の点での一次の貼合せが必要になる。
* [可換類に流入する部分](../../sections/log_four_scheme.tex) では符号付き巡回表示での交換子自体がPoisson括弧である。体積とEuler場で縮約した一形式が四変数を要するとき、そこから不変平面とその重複度を読み、テイラー展開で双対空間の長さ四とその上の汎関数を戻す。局所長 `22,31` は二つの一次元族を区別する。`4` は一生成、`4p` は二生成の一点である。
* 三変数に落ちるときは平面の七点やその境界のデータを使う。相異なる七点なら六点が完全四辺形の頂点であることが必要十分で、残りの一点から留数が戻る。七点の側で許容される配置は三点の共線を含むため、分岐四次の滑らかな開集合からは外れる。

```sh
python3 computations/verify_log_four.py
PYTHONPATH=computations python3 - <<'PY'
from log_four import ribbons, four_class, commutators
print(sorted(ribbons(3,1,0)))
print(four_class('22',15,3,5))
print(commutators('31',7)[1,2])
PY
```

[逆構成](../../computations/log_four.py) の `ribbons` は三角形の輸送と、同じ余接直線で測った二つの差を取る。例では片側が平面になる。`four_class` は `22` の符号までの値をその平方で返す。最後は `31` 型の交換子の一つで、右辺は対称化して使う。最初のスクリプトは、二重直線の制限行列、四型での発散・Jacobi恒等式・三文字の重なりを形式母数のまま調べ、平面の例を七点の逆構成と照合する。

### 四面体の向きと量子閉代表の一般点

[六辺の一次ホモロジー](../../sections/quantum_birational.tex) は頂点の順序を忘れても向きを持つ。線束の輸送の像を複素数の乗法群の中で取り、正の基底の三つの値の第三外積を取る。[三つの生成元の取り替え](../../sections/quantum_birational_triples.tex) と最小項の指数を使うと、この組が [双有理類を完全に判定](../../sections/quantum_birational_field.tex) する。可換点と捩れ点を含む。

### 同じ一般点の上の種数23の偏極 K3 曲面

量子閉代表から [偏極 K3 の個数](../../sections/quantum_birational_k3.tex) を数えると、輸送の像が無限なら可算無限個でこの三次元の族に稠密となる。[二射影の交換](../../sections/quantum_birational_k3_opposite.tex) で抽象曲面は同じになり、第三外積の符号は反転する。[指数と周期](../../sections/quantum_birational_k3_bell.tex) も使うと二つの Bell 成分との双有理同型が全て排除される。

### 偏極を忘れた K3 の周期で面値の平行移動を検出する

[一つの係数を動かす直線](../../sections/quantum_period_branch.tex) で母数 13 と −13 の判別式を見る。[消滅球面の周期と滑らかな部分に残る周期](../../sections/quantum_period_branch_cycle.tex) の比は通常二重点の近くで分岐する。この [射影周期の分岐を保つ平行移動](../../sections/quantum_period_branch_shift.tex) は恒等に限られる。

### 偏極を忘れた周期を保つ有限被覆

[三次元トーラスと分岐因子の全対称群](../../sections/quantum_period_group.tex) は四面の置換と一斉反転の位数 48 の群である。[有限被覆での分岐の引戻し](../../sections/quantum_period_group_cover.tex) が一致すれば、二つの写像はこの群で移る。[有理超越 Hodge 構造の非零写像](../../sections/quantum_period_group_hodge.tex) も解析的に非常に一般の点では同じ条件となる。Hodge 軌跡の代数性を使う強化は区別する。

### 抽象 K3 と可除環から無標識の圏を復元する

[輸送の像が有限指数の共通部分を持つ場合](../../sections/quantum_period_inverse.tex) を単項式の二つの有限被覆で比較する。[可除環の一方向の埋込み](../../sections/quantum_period_inverse_inclusion.tex) で向きが保たれるため、[偏極を忘れた周期と一般点による復元](../../sections/quantum_period_inverse_category.tex) が成立する。一方は解析的に非常に一般の量子閉代表とし、相手は任意の量子閉代表でよい。同じ一般点の上の可算稠密な族のうち、異なる圏の有理超越 Hodge 構造には非零写像がない。

### 種数23の K3 の判別因子

トーラス内の特異点も記録すると [六つの二次式の完全交叉](../../sections/quantum_critical_surface.tex) が現れる。無限遠は六十四直線で、[射影接錐](../../sections/quantum_critical_surface_cone.tex) に二次曲線と種数一曲線が現れる。[判別因子は既約](../../sections/quantum_critical_surface_branch.tex) で、一般の判別点ではただ一つの通常二重点がある。この完全交叉は分岐因子の双有理模型になる。

### 判別曲面の標準模型

[アフィン部分が滑らか](../../sections/quantum_critical_canonical.tex) であることは、臨界点の閉路条件の微分から従う。[無限遠の百二十個の通常二重点と十八点](../../sections/quantum_critical_canonical_points.tex) のうち後者を吹き上げると、[分岐因子の標準模型](../../sections/quantum_critical_canonical_model.tex) を得る。四面の順序を忘れる前であり、標準類の平方 504、幾何種数 93、不正則数 0 となる。

### 母数を 13 に固定した量子 K3 の Picard 群

[六次元トーラスでの Morse 理論](../../sections/quantum_fixed_picard.tex) を任意の冪の被覆で使い、[境界の小トーラス](../../sections/quantum_fixed_picard_boundary.tex) で二次コホモロジーの制限を測る。[面の値を動かした一般 Picard 群](../../sections/quantum_fixed_picard_lattice.tex) は十四本の境界曲線で整数係数で生成され、階数 11 となる。鉛筆の母数を動かす場合とは別の主張である。

### 消滅サイクルが生成する直交群

[基本群の指標で係数を捻る](../../sections/quantum_fixed_monodromy.tex) と、消滅サイクルが十四本の直交補を張ることが分かる。[非直交のグラフの連結性](../../sections/quantum_fixed_monodromy_roots.tex) と二つの鏡映の積を使えば、[モノドロミーの Zariski 閉包](../../sections/quantum_fixed_monodromy_group.tex) は符号 (2,9) の格子の複素直交群全体である。

### 量子 K3 を同時に動かすときの直積

有限個の単項式写像で引き戻すとき、二つの分岐因子の違いを [同時モノドロミーの直積](../../sections/quantum_joint_period.tex) に使う。[有理 Hodge 群](../../sections/quantum_joint_period_circle.tex) も解析的に非常に一般の点では直積になる。[同じ可除環に対する相異なる圏](../../sections/quantum_joint_period_inverse.tex) を有限個いくつ取ってもこの結論が適用できる。

### 同じ可除環を与える K3 の積

[特殊直交群の不変テンソル](../../sections/quantum_hodge_cycles.tex) を各因子で使えば、解析的に非常に一般の双有理類で、[各曲面十個までの積の有理 Hodge 類](../../sections/quantum_hodge_cycles_product.tex) は境界と対角線で生成される。異なる圏の個数には上限を課さない。[十一個で加わる最高外積](../../sections/quantum_hodge_cycles_det.tex) の代数性が任意の重複への延長に必要十分である。

### 圏のモジュライでの判別因子の標準模型

[頂点の置換と標準束](../../sections/quantum_critical_quotient.tex) の作用を [例外楕円曲線の上](../../sections/quantum_critical_quotient_elliptic.tex) まで調べる。四面の順序を忘れた [圏のモジュライの判別曲面](../../sections/quantum_critical_quotient_model.tex) は一般型で、標準類の平方 21、幾何種数 7、不正則数 0 となる。

### 二射影を交換する商から楕円曲面へ

向かい合う三対の辺から [三つの射影対合](../../sections/quantum_critical_inversion.tex) を作る。合成の固有値から [二射影の交換まで許した商の二重平面](../../sections/quantum_critical_inversion_field.tex) が得られ、圏の判別曲面への二次拡大も分かる。[原点を通る直線の鉛筆](../../sections/quantum_critical_inversion_pencil.tex) が原点付きの楕円曲線を与える。

### 判別曲面の商に現れる楕円 K3

[楕円 K3 の特異ファイバー](../../sections/quantum_critical_elliptic.tex) は 0, −1, ∞ で I₂, I₆, IV*、他に I₁ が八本である。[高さの下限](../../sections/quantum_critical_elliptic_height.tex) は 2/3 で達成され、[原始的な切断](../../sections/quantum_critical_elliptic_section.tex) から階数 15、判別式の絶対値 24 の原始部分格子を得る。

```sh
python3 computations/quantum_critical_elliptic.py
python3 -m unittest discover -s tests -p test_quantum_critical_elliptic.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_critical_elliptic import modulo_residual, height_and_discriminant
for p in (7,11):
    print(p, modulo_residual(p).is_sqf)
print(height_and_discriminant())
PY
```

[記号計算](../../computations/quantum_critical_elliptic.py) では三対の行列の積と判別式、Weierstrass 変換も確認する。残る八次式は法 7 で重根を持たない。法 11 には重根があり、同じ配置の還元とは扱えない。

### 特異な種数23の模型の上で可除環から圏へ戻る

無限遠の直線と通常二重点の例外曲線を回る六つの巻数から [全ての同種写像による判別因子の引戻しの既約性](../../sections/quantum_critical_cover.tex) が分かる。判別因子の非常に一般の点なら [有限指数の共通部分](../../sections/quantum_critical_cover_orbit.tex) で位数 48 の作用まで、[可除環の一方向の埋込み](../../sections/quantum_critical_cover_inverse.tex) で頂点の置換まで復元できる。同じ可除環を与える量子閉代表のうち、特異な K3 模型を与える圏は一類だけである。

### 共線な三切断と原始格子

[三本の切断](../../sections/quantum_critical_sections.tex) は一直線上にあり、和は零になる。二本と既知の最短切断を合わせた高さの行列式は 32/9 である。[最短切断が符号を除き一つ](../../sections/quantum_critical_sections_minimal.tex) であることから [階数 17 の原始格子](../../sections/quantum_critical_sections_lattice.tex) を得る。

```sh
python3 computations/quantum_critical_sections.py
python3 -m unittest discover -s tests -p test_quantum_critical_sections.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_critical_sections import gram
m = gram()
i = [2, 15, 16]
print(m.det(), 8*m.inv().extract(i, i))
PY
```

[計算](../../computations/quantum_critical_sections.py) は直線の方程式を代入した三次式を三乗根に関するノルムと比較する。判別群の生成元は I₂ の非恒等成分と新しい二本の切断の双対基底で、位数は順に 8, 4, 4 である。

### 二つの良い還元による階数の上限

[同時解消と跡](../../sections/quantum_critical_reduction.tex) から既知の階数 17 の直交補での [Frobenius 多項式](../../sections/quantum_critical_reduction_trace.tex) を求める。二つの四次部分の判別式の平方類が 5 進体上で異なるので [階数 17 と切断群の基底](../../sections/quantum_critical_reduction_rank.tex) が決まる。Tate 予想は要しない。

```sh
python3 computations/quantum_critical_reduction.py
python3 -m unittest discover -s tests -p test_quantum_critical_reduction.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_critical_reduction import certificate, good
for p in (19, 23):
    s, t, f, d = certificate(p)
    print(p, s, t, f, d)
print(good(11), good(37))
PY
```

[整数の畳込み](../../computations/quantum_critical_reduction.py) では Python の flint と SymPy を使う。位数表の全単射性を調べ、二次指標の和を三次拡大まで求める。小さな体では全列挙とも比較する。19 と 23 で十分であり、法 11 や法 37 のようにファイバー配置が変わる場合は含めない。

### 判別曲面の商と指数八の拡大

[超越格子の四つの偶拡大](../../sections/quantum_critical_overlattice.tex) のうち、商が 2 で消えるものがただ一つある。これを L とすると、[法 2 の平面](../../sections/quantum_critical_overlattice_plane.tex) が決まる。逆に L を固定すれば [非退化平面の二十通りの選択](../../sections/quantum_critical_overlattice_reverse.tex) で元の格子を指定できる。K3 の格子への特定の埋込みをデータに含めない。

### 主偏極と種数二

一意な偶拡大の周期から [主偏極アーベル曲面](../../sections/quantum_critical_jacobian.tex) を作る。[原始二次の整等長写像の持上げ](../../sections/quantum_critical_jacobian_lift.tex) は外積と射影幾何で示す。Picard 数が 1 なので偏極因子は滑らかな [種数二の曲線](../../sections/quantum_critical_jacobian_curve.tex) となり、曲面はその Jacobi 多様体である。

### 六つの Weierstrass 点の分解

[十五元と完全マッチング](../../sections/quantum_critical_matchings.tex) を対応させる。異なる二元の対が 1 のとき二つのマッチングは六角形を作り、和は向かい合う三対である。[非退化平面](../../sections/quantum_critical_matchings_graph.tex) は三点ずつへの分割と、組を結ぶ九辺の三つの完全マッチングへの分解を指定する。分割だけを残すと二通りを忘れる。

[種数二曲線と分解からの逆構成](../../sections/quantum_critical_matchings_inverse.tex) は、量子判別曲面で二射影の交換を許した商と同じ Picard 格子を持つ全 K3 に適用できる。曲線側では Jacobi 多様体の Picard 数を 1 とする。これは商の抽象 K3 を復元する結果で、交換前の点や二重被覆の選択は含まない。

### 三つの Richelot 同種写像

[極大等方部分群による商](../../sections/quantum_critical_richelot.tex) の二次を 2 で割って引き戻すと、共通部分の指数は 2 になる。[残る三拡大](../../sections/quantum_critical_richelot_three.tex) は指定された三つのマッチングによる商に対応し、互いの共通部分の指数は 4 である。五次元の有理 Hodge 等長写像は符号しかないので、[四つの曲線は互いに同型でない](../../sections/quantum_critical_richelot_distinct.tex)。

### 順序のない三つの曲線

三つの商曲線の [どの二つからも共通の隣接曲線が一意に戻る](../../sections/quantum_critical_four_curves.tex)。四次の巡回群の一意な中間部分群が鍵である。[標識のない三曲線だけによる分類](../../sections/quantum_critical_four_curves_unmarked.tex) では同種写像も中心の曲線も指定しない。[中心を固定して二十通り](../../sections/quantum_critical_four_curves_twenty.tex) であり、平面の直交補を取ると各二分割の二つの選択が交換される。

### 一つのトーラス周期

[留数で得る K3 の一つの周期](../../sections/quantum_torus_period.tex) は、全ての量子閉代表で鉛筆の無限遠の近くにとれる。三、四、六次の係数を [辺と閉路](../../sections/quantum_torus_period_cycles.tex) から計算すると、[二射影の交換まで復元](../../sections/quantum_torus_period_inverse.tex) できる。可換点と捩れ点も含み、重根のない条件は要らない。

### 周期の一次変化で射影の順序を戻す

六辺の一般 Jacobi 多様体は向き付きの整格子を持つ。[三つの係数の微分の交代積](../../sections/quantum_period_volume.tex) をその体積形式と比較すると、二射影を交換したときの符号を復元できる。[周期の二重被覆](../../sections/quantum_period_volume_double.tex) は全量子閉代表を分類する。[二つの分岐因子](../../sections/quantum_period_volume_opposite.tex) は重根と二組の逆数対である。ここでの微分は母数の三方向で取り、単一の冪級数の変数の微分とは区別する。

### 周期の値から作る極大な分離的幾何商

周期の二重被覆の可換点で、四つの座標を [重み 2, 4, 6, 9 で吹き上げる](../../sections/quantum_period_blowup.tex)。二単位面を表す [直線の固有変換を通常の意味で吹き上げる](../../sections/quantum_period_blowup_axis.tex) と、[極大な分離的幾何商の一つ](../../sections/quantum_period_blowup_moduli.tex) が得られる。既存の四面の順序を取る構成を、商の周期座標で直接実行できる。

### 例外因子の二次曲線束

[二つの分岐因子の接触](../../sections/quantum_period_conic.tex) は、周期の空間を二段階で吹き上げた例外因子を決める。残りの輸送 a とその逆数の和を C とすれば、その式は Z² = (C² − 4)AB である。[二つの二重直線](../../sections/quantum_period_conic_transport.tex) は C = ±2 にあり、可換点では二つの留数の比が残る。[第一段を省くと異なる圏が合流](../../sections/quantum_period_conic_loss.tex) する。

### 一般の圏が同じになる平坦な延長

[二次曲線束の一般点を保つ族](../../sections/quantum_period_extension.tex) は一つの微分 Ore 表示で書ける。[三変数を固定](../../sections/quantum_period_extension_lattice.tex) して第四の変数に一次式を加えるときの整性は二つの係数で決まる。[変更をしない極限](../../sections/quantum_period_extension_zero.tex) は固定直線を持ち、二次曲線束の可換点上の極限と圏が異なる。

### 一つの比と特殊圏の数

[主部に一項だけ使う場合](../../sections/quantum_period_limits.tex) は、二つの固定できる単純直線のうち、主部で選んだものを記録する。留数が消える一方の特別な場合は平行移動をしない極限と一致する。三変数を保つ平行移動の範囲で、特殊圏の数は [通常四つ、一方が零または二つの値が符号を除き一致する場合で三つ](../../sections/quantum_period_limits_count.tex) となる。[有理第一積分](../../sections/quantum_period_limits_integral.tex) がこの特殊化で変わる例も得る。

## 位数三の二圏と等調和曲線

[非固定の変曲点から作る三生成環](../../sections/elliptic_nine.tex) の [第三 Veronese の中心](../../sections/elliptic_nine_center.tex) 上で、[三次の同種写像](../../sections/elliptic_nine_cubic.tex) が両方の圏に現れる。正規元の計算は `python3 computations/verify_elliptic_nine.py` で再現できる。

[跡の行列式](../../sections/elliptic_nine_order.tex) は三次式の六乗で、[分岐に沿う留数](../../sections/elliptic_nine_order_local.tex) が同種写像を表す。[直線の完備化](../../sections/elliptic_nine_order_places.tex) を使うと [次数零の類](../../sections/elliptic_nine_order_symbol.tex) は等調和五直線型側の二段目の類と位数三の作用込みで一致する。

[次数方向の巡回積](../../sections/elliptic_nine_field.tex) を取ると [三成分の一般点は同じ可除環](../../sections/elliptic_nine_field_identity.tex) になる。内在的な二付値で [一次の最小部分の次元](../../sections/elliptic_nine_field_centers.tex) を測り、1を超える付値を選ぶと [三つの圏が二点の非空部分集合に対応](../../sections/elliptic_nine_field_classes.tex) する。二点から五直線、一点から楕円曲線と三直線が復元される。一般点だけからの五直線の復元には等調和五直線型という所属を使う。

## 例外型のねじれ三次曲線と種数二

[例外型の圏](../../sections/exceptional_curves.tex) の全域では、まず三次曲面鉛筆型と平面七点型の所属を調べる。
両方の外では、曲線の共通のアフィン座標の微分を使う。ブロックの長さは
`(4), (3,1), (1,3), (2,2)` で、稠密な類ではねじれ三次曲線を得る。
中央に属せば [中央の交叉条件](../../sections/cubic_boundary.tex) に従う。残る平面の部分は一点付き種数一曲線の族と十六の配置に分かれる。

ねじれ三次曲線 `[1:s:s²/2:s³/6]` を `z=A t/3+B x` で切ると、三次因子
`s³-6Bs-2A` が得られる。`(A,B)=(0,0)` は除く。
平面上の七点では `B=0` のとき無限遠直線上に単根と二重根が一つずつある。
[旗を使う同型判定](../../sections/planar_exceptional.tex) には単根を取る。
[接線の対合と粗モジュライ空間](../../sections/exceptional_moduli.tex) では、
分岐四次の二重点からの射影で二元六次式を得る。種数二でそのまま元の圏を復元でき、
種数が下がる三値では次の区別がある。

| 切断から得た j | 分岐四次の正規化 | 安定種数二曲線 |
|---|---|---|
| 0 | 種数一、j=0 | 一節点 |
| 1728 | 種数一、j=140608/3 | 一節点 |
| 無限大 | 種数零 | 二節点。判別式で四根が重なるので枝の変数を取り直す |

```sh
python3 computations/verify_exceptional_moduli.py
PYTHONPATH=computations python3 - <<'PY'
from exceptional_moduli import exceptional_pair, stable_j
for A, B in [(2,1), (1,0), (0,1), (8,2)]:
    j, genus, f = exceptional_pair(A,B)
    print(j, genus, stable_j(f))
PY
```

[計算](../../computations/exceptional_moduli.py)の三列は元の j、分岐四次の正規化の種数、安定六次式から読み直した j である。
`stable_j` の入力はこの族の安定曲線の像に属することを仮定する。一般の六次式が像に入るかの判定には使わない。

## 例外の三変曲点と二捩れの弦

例外の一点付き種数一曲線の族は、[節点三次曲線と三点で接する二次曲線の接線](../../sections/exceptional_tangent.tex) で表せる。三変曲点に順序を付けると底は [レベル2のモジュライ直線](../../sections/exceptional_tangent_level.tex) になる。三変曲点と接線切断で [種数2の不動曲線を復元](../../sections/exceptional_tangent_branch.tex) し、[有理曲面の半安定な族](../../sections/exceptional_tangent_surface.tex) に延長できる。

[次数零の線束の群](../../sections/exceptional_tangent_sections.tex) の自由部分は三接点からの階数3、捩れは四つの一価の分岐点からの位数8である。[レベルを忘れた六次式での降下](../../sections/exceptional_tangent_descent.tex) では三切断の和と非零二捩れが残る。[一次ホモロジーのモノドロミー](../../sections/exceptional_tangent_monodromy.tex) のZariski閉包は全シンプレクティック群である。

[検算](../../computations/exceptional_tangent.py) では従来の六次式からの座標変換、交叉行列、衝突の交叉対、三切断の変換則を計算する。最後の例は各型での重根と単根の位置である。

```sh
python3 computations/exceptional_tangent.py
python3 -m unittest discover -s tests -p 'test_exceptional_tangent.py'
PYTHONPATH=computations python3 - <<'PY'
from exceptional_tangent import sextic, x
from sympy import factor
for t in (0, -1, 1):
    print(t, factor(sextic(x, t)))
PY
```

## 例外の圏から反転、負、純平方へ

例外の楕円曲線の族で種数二の不動曲線が滑らかなとき、[余分な自己同型の三つの値](../../sections/exceptional_marks.tex) を除き、反転の [十本の直線](../../sections/exceptional_marks_pentads.tex) のための六つの印は全て相異なる。六つの母数でそれぞれ一つが除かれ、合わせて九つの値で五類、他で六類となる。[二つの三角形のための十個の偶標数](../../sections/exceptional_marks_theta.tex) は一、三、六の三軌道となり、余分な自己同型の三値で七類、他で十類となる。二つの六枚の被覆は分岐型が異なる。

[弦の二端のPrym](../../sections/exceptional_marks_prym.tex) を取るとレベル二で負号が付き、逆数にした二つの楕円曲線の不変量の和は 1/1728 となる。不動曲線とこの二端の差を共有する [負の圏](../../sections/exceptional_marks_negative.tex) は直線の開集合と乗法群の積に対応し、[周期一の軌跡](../../sections/exceptional_marks_elliptic.tex) は楕円曲線の開集合となる。点対応の楕円四次に双対の核を印すと、[像の各点で四つの周期一の圏](../../sections/exceptional_marks_modular.tex) が得られる。これらは異成分間の幾何的な対応であり、圏の一致を主張しない。

```sh
python3 computations/exceptional_marks.py
python3 -m unittest discover -s tests -p 'test_exceptional_marks.py'
PYTHONPATH=computations python3 - <<'PY'
from exceptional_marks import prym
print(prym().charpoly().as_expr())
PY
```

六次式の判別式と除外の終結式、分割の作用、二次商との合成の特性多項式、周期一の二重被覆の分岐を確認する。

## 二次錐の動く切断と共鳴

[行列Ore表示](../../sections/ore_cone.tex)で外側二文字の積を重み2の座標とすると、
共役と逆の取り替えまでの自己同型と滑らかな平面切断を得る。
母線に誘導する自己同型の固定点での微分を κ、繊維方向の線型部と底の微分の比を λ とする。
切断とその逆像の交わりを母線に写した因子の式は `A+Bz+Cz²` と書く。
二固定点があれば `0,∞` に取る。四点が相異なるとき `w=B²/(AC)` と
`j=256(w−3)³/(w−4)` が定まる。非零二捩れ点の印は j には残らない。

```sh
python3 computations/verify_ore_cone.py
PYTHONPATH=computations python3 - <<'PY'
from ore_cone import cone_profile, ribbon_relations
from sympy import I
for k, l, f in [(2,1,(1,0,1)), (I,-1,(2,-3,1)), (-1,1,(1,0,0))]:
    profile = cone_profile(k,l,f)
    print(profile.other_components, profile.w, profile.j)
print(ribbon_relations(3,7))
PY
```

[共鳴](../../sections/ore_cone_boundary.tex)では輸送が −1 の二重直線の配置を使う。
線束の貼合せの二つの一次の差を入れると、三本の式の平行移動の量が得られる。
二次因子は元の点対応と残る直線の交わりである。コードは幾何データから交叉と数値を取り出す。
重根と取付点の一致を区別するには因子をそのまま保つ。κ=λ=1 は可換類への流入として別に扱う。

### 二次錐の反復切断と二捩れ点付き楕円曲線

[反復公式](../../sections/ore_iterates.tex)、
[四回の一般復元](../../sections/ore_iterates_four.tex)、
[六回と五回の違い](../../sections/ore_iterates_six.tex) を参照。

```sh
python3 computations/ore_iterates.py
python3 -m unittest discover -s tests -p test_ore_iterates.py
PYTHONPATH=computations python3 - <<'PY'
from ore_iterates import pair, difference
for i in range(2, 5):
    print(i, pair(i), difference(i))
PY
```

反復切断の三係数を等比和で表し、二つの倍率の跡から二捩れ点付きの楕円曲線を計算する。
最初の四回で残る二圏の条件を対称式に入れ、第五、第六の差を比較する。
六回の結論は六つの四点が相異なり、各二対が調和配置を避ける開部分で使う。

### 四楕円曲線の関係と一変数ごとの写像

[座標ごとのベクトル場](../../sections/ore_powers.tex)、
[共通の指数](../../sections/ore_powers_maps.tex)、
[座標置換](../../sections/ore_powers_permute.tex) を参照。

```sh
python3 computations/ore_powers.py
python3 -m unittest discover -s tests -p test_ore_powers.py
PYTHONPATH=computations python3 - <<'PY'
from ore_powers import jets, p
print(jets().subs(p, 1).nullspace())
PY
```

逆数にした四母数の超曲面の法線を計算し、冪の指数を変数にして偏微分を二階まで取る。
二つの行列式の共通根と指数一での核を検査する。
曲面の閉包の一点で二十四の置換を二次式の終結式に代入する。

### 印と順序を忘れた四楕円曲線の積

[二つの退化値](../../sections/ore_elliptic_product.tex)、
[四因子の同種類での復元](../../sections/ore_elliptic_product_inverse.tex)、
[三因子の場合](../../sections/ore_elliptic_product_three.tex) を参照。

```sh
python3 computations/ore_elliptic_product.py
python3 -m unittest discover -s tests -p test_ore_elliptic_product.py
PYTHONPATH=computations python3 - <<'PY'
from ore_elliptic_product import inverse_j
print(inverse_j())
PY
```

二捩れ点を持つ三次曲線の j と二つの極、印を忘れる写像の次数を検算する。
最初の三曲線での一般の個数は、三回目までの二重性、三つの二捩れ点と六つの順序から出る。
四因子の積の同種類に対する復元は非常に一般の圏についての主張である。

### 三次曲面鉛筆型と二捩れ点付き楕円四次型に交わる二次錐の奇数回

[二つの有理平面曲線](../../sections/ore_odd.tex)、
[三つの印付き曲線が一致する Walsh との交叉](../../sections/ore_odd_walsh.tex)、
[三因子の同種類での復元](../../sections/ore_odd_product.tex) を参照。

```sh
python3 computations/ore_odd.py
python3 -m unittest discover -s tests -p test_ore_odd.py
PYTHONPATH=computations python3 - <<'PY'
from ore_odd import K, ratios
print([[r.subs(K,0) for r in ratios(c)] for c in (True, False)])
PY
```

第一、第三、第五の母数を比にし、七次と四次の曲線の三座標の零因子と微分を点検する。
三因子の同種類の結論では二つの交叉のそれぞれで非常に一般の圏から出発する。
Walsh の判定では非零二捩れ点の指定を残す。

### 二次錐の一般点

[切断を忘れた自己同型](../../sections/ore_field.tex) は [乗法型と平行移動型](../../sections/ore_field_models.tex) に分かれる。前者の可除環は [二つの倍率の生成群](../../sections/ore_field_quantum.tex) で決まり、後者の可除環には交換子が一の対がある。

### 一般点での交換子と特殊化

[斉次分数の先頭項](../../sections/ore_field_specialization.tex) は非零元の積を保つ。このためスカラーになる交換子の積は [閉代表に移る](../../sections/ore_field_specialization_group.tex)。[定義体の代数閉包](../../sections/ore_field_specialization_countable.tex) に入ることから可算性も得られる。

### 独立な二つの倍率

[二つの乗法作用](../../sections/ore_field_pair.tex) の双有理共役は基底変更で与えられる。[二つの対数成分での相手](../../sections/ore_field_pair_closed.tex) を比較すると、二次錐の成分では各基底の上に [閉代表、アフィン直線と五類](../../sections/ore_field_pair_inverse.tex) がある。アフィン直線の一点では二点が合流する。

### 二曲線の同種と剛性

[同種対応の分岐](../../sections/ore_field_isogeny.tex) を二回の切断で比較し、[無限遠での局所系](../../sections/ore_field_isogeny_graph.tex) を使う。一定の比で動く二曲線が別の二曲線と各々同種なら、[座標も比も動かせない](../../sections/ore_field_isogeny_ratio.tex)。

### 二回の切断で基底と反復回数を戻す

[二つの反復の比の因子](../../sections/ore_field_indices.tex) が回数と二つの文字を決める。非常に一般の圏なら [可除環と楕円曲線二つの積の同種類](../../sections/ore_field_indices_pair.tex) でよい。[一回の場合と一般点を忘れた場合](../../sections/ore_field_indices_one.tex) のいずれにも無限個の圏が残る。

### 偏極を忘れたKummer曲面からの復元

二回の反復から得る [Kummer曲面の超越部分](../../sections/ore_field_kummer.tex) の間に [非零の有理Hodge射](../../sections/ore_field_kummer_factor.tex) があれば、非常に一般の側の二曲線を同種まで取り出せる。[一般点と併せると圏と二回の番号](../../sections/ore_field_kummer_inverse.tex) が決まる。

### 中心の比を保つ特殊化

[二経路の飽和格子](../../sections/ore_global.tex) で [Sklyanin型と楕円八次被覆型の全AS点](../../sections/ore_global_center.tex) に非定数中心元が残る。中心が定数でスカラー交換子群が無限なら [全十七成分から二つの対数成分へ](../../sections/ore_global_support.tex) 絞れる。

### 二重直線の貼合せと分数の同型

[二つの一次の差](../../sections/ore_lattice.tex) は一般点で平行移動になる。[無限遠の最高係数](../../sections/ore_lattice_values.tex) でスカラー交換子群を取り、[二つの平行移動量の復元](../../sections/ore_lattice_isomorphic.tex) で分数の同型の全条件を得る。三角形の輸送が無限位数の場合を扱う。

### 貼合せの差が周期を与える楕円曲線

二差が実平面を張れば [基底付き楕円曲線と向きで決めた輸送](../../sections/ore_periods.tex) が圏を分類し、一般点はちょうど基底を忘れる。[実直線の二差](../../sections/ore_periods_real.tex) では稠密部分群と巡回群に分かれ、[反対可除環の判定](../../sections/ore_periods_exchange.tex) も得られる。解析的な周期の構成である。

### 定数中心と無限スカラー交換子群の全分類

[錐で平行移動を持つ場合の全ての二次因子](../../sections/ore_global_fibers.tex) と、[自由階数二以上の全圏](../../sections/ore_global_fibers_quantum.tex) を求めた。[十七成分を通じた対応](../../sections/ore_global_fibers_all.tex) は、二条件を満たす一般点の上のアーベル圏と有界導来圏の同値類を全て与える。

### 二つの周期を持つ分数体の埋込み

[指数行列の方向からの独立](../../sections/ore_lattice_map.tex) により、埋込みから [合成と両立する周期の写像](../../sections/ore_lattice_map_composition.tex) が得られる。[最小の左右次数](../../sections/ore_lattice_map_degree.tex) は格子の指数であり単項式の埋込みで実現する。

### 先頭項の定数を割り引く周期

[差分作用素の両端の係数](../../sections/ore_wall.tex) を半線型写像の行列式で比べる。二差が有理独立な場合に [方向の変化による定数項の跳び](../../sections/ore_wall_constant.tex) は、線型係数で割ると対応する周期の整数倍となる。

### 楕円曲線への関手と同種対応

[原点を忘れた種数一曲線](../../sections/ore_affine_curve.tex) に移ると、一般点の埋込みは輸送のべきの条件を満たす有限射を与え、全てのその射を実現できる。[部分可除環の同型類](../../sections/ore_affine_curve_hecke.tex) は同種対応であり、[外自己同型の作用](../../sections/ore_affine_curve_automorphism.tex) は曲線の全自己同型を尽くす。

### 圏から来る自己同型の像

[アーベル圏の自己同値群](../../sections/ore_translations.tex) の [一般点での核](../../sections/ore_translations_kernel.tex) は階数三であり、通常表示の添字移動の像は位数四である。[導来自己同値による外自己同型の像](../../sections/ore_translations_derived.tex) も同じで、曲線には平行移動だけが作用する。

### 半アーベル多様体としての像

[二つの平坦線束](../../sections/ore_semiabelian.tex) は正の周期を輸送の対数で掛けた二点に対応する。[大域正則関数環](../../sections/ore_semiabelian_characters.tex) と [同種を経た分裂](../../sections/ore_semiabelian_split.tex) が二格子の交わりで決まる。分裂には虚数乗法が必要である。

### 方向付き先頭項での二つの倍率

[無限遠での値](../../sections/ore_wall_pair.tex) を使って単項式の埋込みを作る。[方向を移した合成](../../sections/ore_wall_pair_composition.tex) が成立し、[同じ重みの項の比較](../../sections/ore_wall_pair_reduction.tex) から二つの倍率の変化を測る差分方程式が得られる。

### 二つの極限の比較

[加法座標の無限遠と文字の重み](../../sections/ore_wall_weights.tex) を同時に変え、[一つの有理重みでの留数](../../sections/ore_wall_weights_local.tex) を加える。これで [定数項と二つの倍率が同時に一つの単項式による共役を受ける](../../sections/ore_wall_weights_jump.tex) ことが分かる。

### 内部共役を除いて単項式を取る関手

[単項式の埋込みへのレトラクション](../../sections/ore_monomial.tex) が方向によらず定まる。楕円型の [単項式自己同型の群](../../sections/ore_monomial_group.tex) は半アーベル多様体と原点保持群の半直積になり、線型部分が恒等なら [圏から来る作用に射影できる](../../sections/ore_monomial_action.tex)。

### 同種の両側と線束の貼合せ

線型部分の同種を固定した単項式の射は [同種の核の持上げ](../../sections/ore_monomial_fiber.tex) による商の主等質空間である。左右の合成が [核がCartier双対の同種](../../sections/ore_monomial_fiber_dual.tex) を与える。底での [二本の平坦線束](../../sections/ore_monomial_fiber_bundle.tex) が各有限射の上のトーラスを貼り合わせる。

### 二つの同種の合成

[積の定数因子](../../sections/ore_monomial_product.tex) は線束の貼合せに整合する。[合成は代数的な全射](../../sections/ore_monomial_product_bundle.tex) であり、[中間の圏が与える半アーベル多様体の主束](../../sections/ore_monomial_product_kernel.tex) となる。全埋込みについては単項式に移した後の分解を扱う。

[二次錐の三つの切断と二本の固定母線](../../sections/ore_cover.tex) から、[平方四の束を持つ K3 曲面](../../sections/ore_cover_polar.tex) を作る。[複比で中央の切断を検出](../../sections/ore_cover_image.tex) できる。分岐の二次接触と三重点も扱う。

[K3 の二条件と二つの差の輸送](../../sections/ore_quartic.tex) から錐上の自己同型を決定する。[非調和での圏と束付き K3 の往復](../../sections/ore_quartic_class.tex) は重根も含む。[母線の楕円曲面](../../sections/ore_quartic_fibres.tex) には一般に二つの I₀* と六つの I₂ がある。

[星型のファイバーと j 函数](../../sections/ore_jpencil.tex) により、次数 12 なら [切断を指定しない楕円鉛筆で圏を復元](../../sections/ore_jpencil_class.tex) する。次数 6 なら [共通根を選ぶ三候補](../../sections/ore_jpencil_star.tex) に対し [一、二、三圏の全て](../../sections/ore_jpencil_three.tex) が実現する。

[標数五での六次多項式](../../sections/ore_picard.tex) を `python3 computations/verify_ore_picard.py` で検算する。[非常に一般の Picard 数 16](../../sections/ore_picard_rank.tex) と [判別式 64 の格子の貼合せ](../../sections/ore_picard_glue.tex) を得る。

[二本を指定した六直線に分岐する二重平面](../../sections/ore_six.tex) に写す。[六方向から四本を戻す二候補](../../sections/ore_six_inverse.tex) を [相補な対への同時交換](../../sections/ore_six_criterion.tex) で同一視する。これは [Gale 変換と三点での二次変換](../../sections/ore_six_gale.tex) である。

[二対の交換と共役な二方向を持つ二次曲線](../../sections/ore_conjugate.tex) で圏に対応する六点配置を記述した。[十五の射影中心の比較](../../sections/ore_conjugate_open.tex) は `python3 computations/verify_ore_six.py` で再現できる。[同じ二重平面が二つの圏を与える](../../sections/ore_conjugate_partner.tex)。

[判別形式の六文字の表示](../../sections/ore_fifteen.tex) と [鉛筆の安定群の像](../../sections/ore_fifteen_stabilizer.tex) から [自己同型を許して楕円鉛筆は高々十五](../../sections/ore_fifteen_bound.tex) となる。階数 16 で六直線が一般なら十五の射影中心で尽きる。

[二根の比の負号付きの値と繊維倍率の交換](../../sections/ore_exchange.tex) が [非常に一般で抽象 K3 が一致する二圏](../../sections/ore_exchange_count.tex) を与える。[一般点と整超越格子による復元](../../sections/ore_exchange_hodge.tex) では相手に一般性を課さない。

[二つの差が比例すると積の Kummer](../../sections/ore_special.tex) となる。[正則二形式の付値による特殊化](../../sections/ore_special_volume.tex) で [交換を重根と調和の場合にも延長](../../sections/ore_special_swap.tex) し、反転との交叉では負号が変わった Legendre 曲線を得る。

[調和での五点配置](../../sections/ore_harmonic.tex) に [一点と二つの持上げ](../../sections/ore_harmonic_six.tex) を加えると圏になる。[Sklyanin型と二捩れ点付き楕円四次型の共通の K3 と Walsh](../../sections/ore_harmonic_intersection.tex) を比較し、[複比が定数なら非零二捩れで復元](../../sections/ore_harmonic_product.tex) する。

[六直線の標識格子と十五軌道](../../sections/ore_rootsix.tex) は Picard 数 16 で一定である。[判別群からの六文字の作用](../../sections/ore_rootsix_action.tex) に対し [調和の位数四の変換](../../sections/ore_rootsix_quarter.tex) は十五軌道を非自明に交換する。

[調和の族でも非常に一般の階数は 16](../../sections/ore_twelve.tex) で、[十一の鉛筆のうち七つ](../../sections/ore_twelve_orbits.tex) から [調和六圏と非調和六圏](../../sections/ore_twelve_count.tex) を得る。跡と交点からの射影の検算は `python3 computations/verify_ore_harmonic.py`。

[種数 3 または 2 の超楕円曲線の四重被覆](../../sections/ore_cyclic.tex) と [楕円曲線の積を割る](../../sections/ore_cyclic_surface.tex) と調和の K3 になる。[定数 j の第二の楕円鉛筆](../../sections/ore_cyclic_isotrivial.tex) と [超楕円曲線上の印による分類](../../sections/ore_cyclic_inverse.tex) は共通点でも使える。

[定数 j の切断群](../../sections/ore_gaussian.tex) は超楕円曲線の Jacobi 多様体からの同変な準同型と一つの二捩れからなる。[Picard 数の判定](../../sections/ore_gaussian_jump.tex) と [鉛筆からの直交補](../../sections/ore_gaussian_orthogonal.tex) は種数 2 と 3 を区別する。

[順像による整格子の同型](../../sections/ore_integral.tex) と [一次の Hodge 分解の復元](../../sections/ore_integral_type.tex) を用いる。[Picard 数が最小の全域で整超越格子から曲線と四重被覆が戻る](../../sections/ore_integral_torelli.tex)。

[同変な楕円商に直交する部分](../../sections/ore_core.tex) が [抽象 K3 の全域判定](../../sections/ore_core_torelli.tex) を与える。[有理 Hodge 射は同変同種](../../sections/ore_core_isogeny.tex) で判定でき、[Picard 数 20 では楕円曲線への最小次数](../../sections/ore_core_maximum.tex) が残る。

[Sklyanin型と二捩れ点付き楕円四次型の二圏に共通する二つの商](../../sections/ore_reciprocal.tex) を取る。[種数 2 の商からの型 (1,2) の偏極](../../sections/ore_reciprocal_prym.tex)、[二次同種な二つの楕円曲線](../../sections/ore_reciprocal_two.tex) と [Walsh でも Picard 数 18 となる理由](../../sections/ore_reciprocal_walsh.tex) を得る。

[エタール二重被覆による原始閉包](../../sections/ore_oddform.tex) と [二つの Hermite 形式](../../sections/ore_oddform_gaussian.tex) から [階数 18 で判別式 16 と 64 を区別](../../sections/ore_oddform_kummer.tex) し、両方で Kummer 性を排除する。

[交代形式が偶数値を取る指数二の部分格子](../../sections/ore_lift.tex) は、作用を保つ条件でただ一つになる。[相反な二点で階数 18 なら圏の母数が戻る](../../sections/ore_lift_parameter.tex)。[二捩れだけを忘れると一つの対合](../../sections/ore_lift_forgotten.tex) が残る。

[二圏の交換とは別に、二捩れの標識を忘れると共通の次数二の像](../../sections/ore_starbase.tex) を得る。[K3 となる三つの基底変換](../../sections/ore_starbase_triple.tex) と [判別式と引戻し指数](../../sections/ore_starbase_lattices.tex) で四曲面を比較する。

[五点合流の像で位数四に固定される三つの Brauer 類](../../sections/ore_threebrauer.tex) の核を [二つの Weierstrass 点対](../../sections/ore_threebrauer_pair.tex) と [第三の二重基底変換からの順像](../../sections/ore_threebrauer_even.tex) で記述する。

[種数二の二つの楕円商の交わり](../../sections/ore_glued.tex) を [積への指数四の埋込み](../../sections/ore_glued_product.tex) に読み替えると、[二捩れ点で貼ったアーベル曲面の Kummer 曲面](../../sections/ore_glued_kummer.tex) が第三の核を与える。

[切断付き楕円 K3 の二捩れの局所自明性](../../sections/ore_jacobian.tex) を成分ごとの横断切断で示し、[二重切断を持つ曲面](../../sections/ore_jacobian_model.tex) と [捻った積分変換](../../sections/ore_jacobian_transform.tex) を得る。特異ファイバーも含む。

[五点合流の K3 の三つの捻り](../../sections/ore_threepartners.tex) が二つの相反な族と Kummer 曲面を与え、[自己同型軌道](../../sections/ore_threepartners_orbits.tex) が積分変換での同値類になる。[Walsh との交叉での四圏](../../sections/ore_threepartners_category.tex) を区別する。

[整超越格子からの重さ一の復元](../../sections/ore_recognize.tex) と [主偏極からの超楕円曲線](../../sections/ore_recognize_curve.tex) で [調和な開配置と合流の最小 Picard 数での像](../../sections/ore_recognize_image.tex) を特徴付ける。楕円鉛筆も偏極も条件に入らない。

[型 (1,2) の偏極からの唯一の持上げ](../../sections/ore_recognizetwo.tex) により [判別式 64 の K3 と別の K3 上の一指標](../../sections/ore_recognizetwo_twist.tex) を往復する。[純平方側と負側のそれぞれで抽象曲面一つ](../../sections/ore_recognizetwo_abelian.tex) が圏を決める。

[階数 16 では五点配置の安定群が自明](../../sections/ore_eleven.tex) で、[全ての射影で六方向が分離](../../sections/ore_eleven_lines.tex) する。[十五の射影を割る互換と十一軌道](../../sections/ore_eleven_action.tex) が一般性なしで求まる。

[十一鉛筆での三比](../../sections/ore_fourteen.tex) を比較すると [抽象 K3 に対応する圏は十二または十四](../../sections/ore_fourteen_count.tex) である。二点の比が原始三乗根となる場合の二圏を明示し、[実現例](../../sections/ore_fourteen_example.tex) と [点数・射影・母数の検算](../../computations/verify_ore_fourteen.py) を与える。

[網の判別と符号商の分岐の交換](../../sections/ore_diagmark.tex) を許し、
[一つの対合の積で二次錐の圏を分類](../../sections/ore_diagmark_category.tex) する。
[直線の存在は底の倍率が負の一](../../sections/ore_diagmark_line.tex) に一致する。

[底の倍率が負の一での種数二曲線](../../sections/ore_kleinpair.tex) は
[六方向が合流してもKummer曲面を与える](../../sections/ore_kleinpair_plane.tex)。
[三つの対合で重根、負との交叉、第三の二根の合流](../../sections/ore_kleinpair_boundary.tex) を読む。

[偶符号の普遍被覆](../../sections/ore_signquot.tex) の
[十五座標の線型関数](../../sections/ore_signquot_code.tex) と
[整数サイクルの像](../../sections/ore_signquot_cycles.tex) をリンクから求める。

[四分の一の引戻しで整超越格子を比較](../../sections/ore_quarterpull.tex) する。
[Gale双対で抽象曲面は変わらず](../../sections/ore_quarterpull_gale.tex)、
[Picard数十六なら二曲面を相互に復元](../../sections/ore_quarterpull_recover.tex) できる。

[半スピン表現での符号の持上げ](../../sections/ore_signclass.tex) が
[網のClifford類を解消へ延ばす](../../sections/ore_signclass_clifford.tex)。
[その値は超越格子の平方の半分の偶奇](../../sections/ore_signclass_parity.tex) である。

[代数的な特性元](../../sections/ore_oddcurve.tex) による消滅は
[完全交叉上の奇数次数](../../sections/ore_oddcurve_up.tex) と
[十五点を奇数重複度で通る奇数次の分裂曲線](../../sections/ore_oddcurve_plane.tex) の両方で判定できる。

[特性元の最小の長さ](../../sections/ore_oddmin.tex) は
[六接線と同値](../../sections/ore_oddmin_conic.tex) であり、
[一分岐点だけ動かす周期](../../sections/ore_oddmin_span.tex) も五次元を張る。

[六次元を張る三母数の周期](../../sections/ore_oddperiod.tex) の
[二階微分で超平面切断の張る空間を決定](../../sections/ore_oddperiod_span.tex) する。
[Picard数十七で消滅と非消滅がともに解析的に稠密](../../sections/ore_oddperiod_dense.tex) となる。

[Gale双対の直積上の半スピン束](../../sections/ore_spinor.tex) は
[節点で二つの次数四の鉛筆に分かれ](../../sections/ore_spinor_sections.tex)、
[階数五以上では安定](../../sections/ore_spinor_stable.tex) である。

[切断の外積から偶符号軌道を復元](../../sections/ore_spinpoint.tex) する。
[自由軌道での接写像](../../sections/ore_spinpoint_free.tex) と
[節点での双方向の接写像](../../sections/ore_spinpoint_node.tex) は全て同型となる。

[点層による同値判定](../../sections/ore_spinfun.tex) を使い、
[半スピン変換での像](../../sections/ore_spinfun_images.tex) が
[異なる軌道では直交](../../sections/ore_spinfun_orthogonal.tex) することを得る。

[双対数の指標が指定する拡大の成分](../../sections/ore_spinext.tex) を使って
[全次数の比較](../../sections/ore_spinext_pair.tex) と
[偶符号の同変導来圏からGale双対への同値](../../sections/ore_spinext_equivalence.tex) を得る。

[百二十点の吹上げ](../../sections/ore_spinblow.tex) で
[半スピン空間を初等変換してAzumaya代数を作り](../../sections/ore_spinblow_azumaya.tex)、
[例外曲線上の点を長さ二の層に移す](../../sections/ore_spinblow_kernel.tex)。

[例外曲線の接方向と法方向](../../sections/ore_spinmckay.tex) を比較して
[解消のねじれた圏と完全交叉の導来同値](../../sections/ore_spinmckay_equivalence.tex) を得る。
[例外曲線の像は非分裂拡大の全体](../../sections/ore_spinmckay_curve.tex) である。

[ねじれた導来圏が決める抽象曲面](../../sections/ore_spinhodge.tex) と
[偶部分からの一意な整数拡大](../../sections/ore_spinhodge_lattice.tex) を使う。
[Picard数が跳ぶ場合の原始埋込み](../../sections/ore_spinhodge_period.tex) を区別する。

[六本の星の貼合せ](../../sections/ore_sixperiod.tex) で
[平方負の一の壁を検出](../../sections/ore_sixperiod_roots.tex) する。
[壁の外の全ての正の周期から六直線を復元](../../sections/ore_sixperiod_plane.tex) できる。

[偶数次数のグラフで判別形式を表示](../../sections/ore_lagrangian.tex) する。
[三対分割は非零元、二本の印は極大等方平面](../../sections/ore_lagrangian_match.tex) であり、
[各置換には二つの持上げ](../../sections/ore_lagrangian_action.tex) がある。

[三中心での反射](../../sections/ore_galelift.tex) と三互換を合成すると
[判別群上の中心元](../../sections/ore_galelift_center.tex) になる。
[付番の復元と同一視](../../sections/ore_galelift_labels.tex) に使う。
[十五辺での検算](../../computations/verify_ore_lagrangian.py) がある。

[周期線と極大等方平面](../../sections/ore_periodpair.tex) を
[抽象K3曲面と原始埋込み](../../sections/ore_periodpair_surface.tex) に移し、
[六方向の二次錐の圏を双方向に構成](../../sections/ore_periodpair_category.tex) する。

[偶部分だけからの交代空間](../../sections/ore_lagmark.tex) により
[Picard数十六で抽象K3曲面と一平面だけ](../../sections/ore_lagmark_surface.tex) で分類できる。
[同じ印を移すねじれた積分変換](../../sections/ore_lagmark_twisted.tex) でも同じである。

[三交点の共線性と一組の根](../../sections/ore_matchroot.tex) を対応させる。
[全ての平方負の二の根](../../sections/ore_matchroot_sign.tex) のうち
[印の平面に入る非零の像が重根](../../sections/ore_matchroot_fibre.tex) を検出する。

[六文字対称群の外部自己同型](../../sections/ore_rootwall.tex) で
[合流の根系を八候補に制限](../../sections/ore_rootwall_blocks.tex) する。
[滑らかな三次曲面の十五本の直線上のEckardt点](../../sections/ore_rootwall_cubic.tex) に対応する。

[四つの最大配置](../../sections/ore_rootexamples.tex) を厳密計算し、
[接円錐曲線の有無も含めた全十四型と最小Picard数](../../sections/ore_rootexamples_realize.tex) を実現した。
[二本の指定に伴う重根の個数](../../sections/ore_rootexamples_marks.tex) を型ごとに求めた。

[重根を許した四直線の復元](../../sections/ore_pairfold.tex)、
[楕円鉛筆の同型と重根に対応するI4](../../sections/ore_pairfold_pencil.tex) により、
[六方向の相異性を周期による分類から外した](../../sections/ore_pairfold_category.tex)。

[直線に沿って滑らかな三次曲面を分岐二点と判別五点から復元](../../sections/ore_tritangent.tex) し、
[鉛筆を固定する自己同型](../../sections/ore_tritangent_kernel.tex) と
[重複度による特異点の分類](../../sections/ore_tritangent_singular.tex) を与えた。

[直線上の二点を同時反転まで指定](../../sections/ore_cubicmark.tex) し、
[三組を交換する対合](../../sections/ore_cubicmark_exchange.tex) によって
[次数十二の圏を三次曲面で分類](../../sections/ore_cubicmark_category.tex) する。
[調和の場合の追加の印](../../sections/ore_cubicmark_harmonic.tex) も記した。

[十六本の直線の交点表](../../sections/ore_doublesix.tex) から
[二十組の二重六直線](../../sections/ore_doublesix_rows.tex) を復元した。
[双対六点の吹上げ](../../sections/ore_doublesix_plane.tex) により
[二点の同時反転を二列の交換で実現](../../sections/ore_doublesix_category.tex) する。

[四次式の反転条件の因数分解](../../sections/ore_cubictriangle.tex) で
[別の辺上の五点の対称性](../../sections/ore_cubictriangle_shift.tex) を検出し、
[反転の四直線の圏との関係](../../sections/ore_cubictriangle_classes.tex) を得た。

[一辺を収縮した次数四のdel Pezzo曲面の判別五点](../../sections/ore_quintets.tex) を求め、
[対合の一般性](../../sections/ore_quintets_symmetry.tex) と
[他の二十六本での非対称性](../../sections/ore_quintets_unique.tex) を証明した。

[Eckardt点のない曲面だけの判定](../../sections/ore_eightclasses.tex) と
[三次元の族の一般点での八圏](../../sections/ore_eightclasses_count.tex)、
[反転の四角形との次数八の関係](../../sections/ore_eightclasses_reflection.tex) を得た。

[直線上の片方だけの交換](../../sections/ore_dihedral.tex) と
[二重六直線を保つ二辺の交換](../../sections/ore_dihedral_swap.tex) が
[八圏の二面体群によるGalois被覆](../../sections/ore_dihedral_galois.tex) を与える。

[二十七直線には位数128の部分群](../../sections/ore_dihedralweyl.tex) が作用し、
[十六本の四分割](../../sections/ore_dihedralweyl_blocks.tex) によって
[八圏上での左右の正則作用と位数16の核](../../sections/ore_dihedralweyl_image.tex) を得る。

[調和と重根でのPicard数の差](../../sections/ore_fourperiods.tex) から
[中心の対合で有理周期が変わる](../../sections/ore_fourperiods_centre.tex) と分かる。
[四つの超越部分の間の消滅](../../sections/ore_fourperiods_hodge.tex) により
[支配有理写像と捻った導来同値を除外](../../sections/ore_fourperiods_twist.tex) する。

[八つのスカラー交換子群](../../sections/ore_eightfields.tex) と
[三次曲面と一般点からの復元](../../sections/ore_eightfields_detect.tex) を得た。
[K3と一般点で作る八角形](../../sections/ore_eightfields_cycle.tex) を図示した。

[一本の直線上の一点は節点四次とWeierstrass点](../../sections/ore_markbridge.tex) に対応する。
[反転の三角形と三重点の全ての判別型](../../sections/ore_markbridge_reflection.tex) を三次曲面で表し、
[判別五点が相異なるときの種数二による分類](../../sections/ore_markbridge_genus.tex) を得た。

[交わらない直線を忘れると反転の三角形](../../sections/ore_markforget.tex) になり、
[十六枚の群はW(D5)](../../sections/ore_markforget_monodromy.tex) となる。
[分岐値上の印は尖点](../../sections/ore_markforget_cusp.tex) を与える。

[持上げによる固定点の選択](../../sections/ore_markedsix.tex) で
[二次錐の稠密開集合と順序付き六点、生じる種数二曲線](../../sections/ore_markedsix_bijection.tex) が一対一になる。
[三つの複比と逆公式](../../sections/ore_markedsix_ratios.tex) を得た。

[二生成元の六文字表示](../../sections/ore_eventheta.tex) は
[二つの偶シータ標数の安定群](../../sections/ore_eventheta_pairs.tex) を与える。
[指定なしの三次曲面の族と種数二の二標数のモジュライが双有理](../../sections/ore_eventheta_cubic.tex) になる。

[許された一致を持つ六点で二固定点の圏を分類](../../sections/ore_sixcollision.tex) した。
[八つの二点衝突](../../sections/ore_sixcollision_table.tex) で
[他成分への五つの交叉条件と二対の交換](../../sections/ore_sixcollision_components.tex) を表す。

[安定六点の忘却](../../sections/ore_sixstable.tex) は
[一点と四直線の吹上げ](../../sections/ore_sixstable_blowup.tex) であり、
[二捩れ点付き楕円四次型の安定対との比較](../../sections/ore_sixstable_segre.tex) で忘れる側を決定した。

[二次錐の八圏と反転・Walshの切断](../../sections/ore_thetaorbit.tex) から
[負の直線と七次の四圏](../../sections/ore_thetaorbit_counts.tex) に移り、
[七次の二重被覆](../../sections/ore_thetaorbit_septic.tex) は付番後も残る。

[負の商の分岐値と二次錐の倍率](../../sections/ore_multiplierbridge.tex) を同定し、
[七次側の障害](../../sections/ore_multiplierbridge_special.tex) と
[三つの独立な二択](../../sections/ore_multiplierbridge_descent.tex) を得た。

[四捩れの二つの持上げ](../../sections/ore_fourtorsion.tex) の
[評価による複比の平方根](../../sections/ore_fourtorsion_evaluation.tex) から
[負の最小周期一の圏](../../sections/ore_fourtorsion_category.tex) を復元した。

[六点の四辺の積](../../sections/ore_levelcover.tex) を全て取ると
[最大の不分岐な初等二被覆](../../sections/ore_levelcover_ordered.tex) となり、
[種数二のレベル四の被覆](../../sections/ore_levelcover_jacobian.tex) に一致する。

[反対端の奇な細分](../../sections/ore_oddneighbor.tex) は
[双対の一対の一点](../../sections/ore_oddneighbor_mark.tex) になり、
[負の圏の相互復元](../../sections/ore_oddneighbor_categories.tex) を与える。

[Richelot辺に付く負の八圏](../../sections/ore_cutneighbor.tex) から
[切断の四対一の対応](../../sections/ore_cutneighbor_four.tex) と
[モノドロミー](../../sections/ore_cutneighbor_group.tex)、
[始点を替える二価対応](../../sections/ore_cutneighbor_reverse.tex) を得た。

[六点の合流の局所モノドロミー](../../sections/ore_elevenprym.tex) により
[各曲面のシンプレクティック群](../../sections/ore_elevenprym_factor.tex) の
[十一因子の直積](../../sections/ore_elevenprym_product.tex) を得た。

[十一曲面のHodge群とHodge類](../../sections/ore_twocutperiods.tex) により
[百三十五の切断の解消と四次被覆](../../sections/ore_twocutperiods_table.tex) を分け、
[両構成にまたがる捻った導来同値](../../sections/ore_twocutperiods_derived.tex) を排除した。

[七次の最大不分岐部分](../../sections/ore_kucommon.tex) は負の被覆との交わりで、
[三十二直線と反転の十六曲線](../../sections/ore_kucommon_lines.tex) によって
[同時モノドロミー](../../sections/ore_kucommon_product.tex) が定まる。

[対角成分による直線の交換](../../sections/ore_levelsign.tex) で
[非分裂性](../../sections/ore_levelsign_nosplit.tex) を示し、
[十五の隣接曲線の付番](../../sections/ore_levelsign_dual.tex) とレベル四を同定した。

[十五の交換に必要十分な偶奇](../../sections/ore_leveligusa.tex) により
[井草四次のBrauer類](../../sections/ore_leveligusa_brauer.tex) と
[十五の特異直線での留数](../../sections/ore_leveligusa_residue.tex) を復元した。

[交換数八・十・六](../../sections/ore_levelenriques.tex) から
[三十一のEnriques商と反転の十六圏](../../sections/ore_levelenriques_bijection.tex)、
[井草型の圏と単純対象の個数](../../sections/ore_levelenriques_walsh.tex) を復元した。

[節点と四点の忘却](../../sections/ore_ignodes.tex) により
[単純対象の二重被覆](../../sections/ore_ignodes_cover.tex) を負の最小周期一と比較し、
[レベル四の指数二の部分体](../../sections/ore_ignodes_level.tex) を得た。

[中心を動かさない自己同値](../../sections/ore_igchoice.tex) と
[十五節点のモノドロミー](../../sections/ore_igchoice_image.tex) の交わりから
[次数十六の六十四成分](../../sections/ore_igchoice_classes.tex) を求めた。

[Segre三次の五つの平方根](../../sections/ore_igfive.tex) が
[Weyl群の全作用](../../sections/ore_igfive_weyl.tex) と
[六次三次元多様体](../../sections/ore_igfive_sextic.tex) を与える。

[一本の直線で自己同値の前に戻る](../../sections/ore_igjoined.tex)。
[二ペンタッドに共通な二重被覆](../../sections/ore_igjoined_pair.tex) があり、
[任意の三ペンタッド](../../sections/ore_igjoined_three.tex) でレベル四が戻る。

六次上の [六十直線と二種類の交点](../../sections/ore_igsextic.tex) を
[四直線で分岐する二重平面](../../sections/ore_igsextic_points.tex) を経て
[標準類を保って解消する](../../sections/ore_igsextic_resolution.tex)。

[標準模型](../../sections/ore_igcanonical.tex) の配置から
[全双有理群](../../sections/ore_igcanonical_group.tex) と
[種数二の被覆](../../sections/ore_igcanonical_field.tex) が戻る。

[十五の二次中間被覆](../../sections/ore_igpic.tex) と
[Legendre曲線の二次捩り](../../sections/ore_igpic_twist.tex) で
[開部の有理Picard群が消える](../../sections/ore_igpic_vanish.tex)。

[構造層](../../sections/ore_ighodge.tex) と
[Euler数164](../../sections/ore_ighodge_euler.tex) から
[境界の全関係とHodge数](../../sections/ore_ighodge_boundary.tex) を得る。

[十曲面を分岐とする被覆](../../sections/ore_igcy.tex) に
[Calabi–Yau模型](../../sections/ore_igcy_resolution.tex) があり
[切断を持つKummer曲面の族](../../sections/ore_igcy_kummer.tex) となる。

[分岐のEuler数と二次コホモロジー](../../sections/ore_igrigid.tex) で
[剛性](../../sections/ore_igrigid_hodge.tex) を示し
[六次の第三コホモロジーを五因子に分ける](../../sections/ore_igrigid_five.tex)。

[成分の差を表す六変数](../../sections/ore_igaffine.tex) と
[四元体の倍率](../../sections/ore_igaffine_model.tex) により
[奇置換の符号](../../sections/ore_igaffine_odd.tex) を計算する。

[正八面体での四群](../../sections/ore_igvector.tex) が
[ベクトルの原点](../../sections/ore_igvector_fixed.tex) を与え、
[六十四成分は四軌道](../../sections/ore_igvector_orbits.tex) に分かれる。

[安定群と整合する符号](../../sections/ore_igforget.tex) を選ぶと
[四つの分類空間](../../sections/ore_igforget_quotient.tex) が
[被覆自己同型](../../sections/ore_igforget_unique.tex) まで分かる。

[安定群の全型](../../sections/ore_igspecial.tex) と
[指定を保つ置換](../../sections/ore_igspecial_counts.tex) により
[対称な六点での同一視](../../sections/ore_igspecial_all.tex) を得る。

[四群の商にある鉛筆](../../sections/ore_igpencil.tex) は
[十二節点と六直線](../../sections/ore_igpencil_nodes.tex) を持ち
[次数六の準偏極K3曲面](../../sections/ore_igpencil_kthree.tex) を与える。

[標準形式の降下](../../sections/ore_igkodaira.tex) により
[四群商の飯高写像](../../sections/ore_igkodaira_klein.tex) と
[小平次元零の交代群商とClebsch三次](../../sections/ore_igkodaira_clebsch.tex) を得る。

[六直線の内在性](../../sections/ore_igtriangles.tex) と
[十二節点の四つの三角形](../../sections/ore_igtriangles_ratio.tex) により
[準偏極K3曲面から母数の平方を復元する](../../sections/ore_igtriangles_class.tex)。

[点と三方向を持つK3曲面](../../sections/ore_igfivek.tex) と
[次数十五の写像](../../sections/ore_igfivek_transfer.tex) により
[向き付きの五つのK3曲面](../../sections/ore_igfivek_small.tex) を得る。

[五次の判別式](../../sections/ore_igdecic.tex) は
[標準特異点を持つ十次三次元多様体](../../sections/ore_igdecic_model.tex) を与え
[Clebsch三次を一点に縮める](../../sections/ore_igdecic_collapse.tex)。

[新しい二次元の種数二の族](../../sections/ore_ighurwitz.tex) に
[分岐一点の交代群被覆](../../sections/ore_ighurwitz_cover.tex) と
[K3曲面の鉛筆を結ぶ塔](../../sections/ore_ighurwitz_bridge.tex) が現れる。

固定母線に交点が来れば [三型と五点](../../sections/ore_fixedmark.tex) と
[六点の衝突に加える符号](../../sections/ore_fixedmark_six.tex) が必要で、
[重根では六点の極限が一意でない](../../sections/ore_fixedmark_limit.tex)。

[二重被覆での符号](../../sections/ore_biquotient.tex) を用いると
[一節点まで許した種数二曲線](../../sections/ore_biquotient_curve.tex) と
[二つの楕円商の接合](../../sections/ore_biquotient_elliptic.tex) になる。

第一型では [有理楕円曲面](../../sections/ore_half.tex) と
[二捩れ切断と一ファイバー](../../sections/ore_half_class.tex) から圏が戻り、
[両楕円商も取り出せる](../../sections/ore_half_quotients.tex)。

[底の吹き上げ](../../sections/ore_kulikov.tex) による
[II型Kulikov模型](../../sections/ore_kulikov_model.tex) では
[面の選択が二重被覆の符号](../../sections/ore_kulikov_choice.tex) を与える。

[二捩れの同時比較](../../sections/ore_endselect.tex) によって
[一方を指定した抽象曲面だけから復元](../../sections/ore_endselect_intrinsic.tex) し、
[二面が交換できる場合](../../sections/ore_endselect_unordered.tex) も決まる。

二捩れ点付き楕円四次型との交叉では [底の二次変更](../../sections/ore_third.tex) から
[四枚の有理曲面のIII型模型](../../sections/ore_third_model.tex) を作る。
[双対複体は球面](../../sections/ore_third_dual.tex) となる。

[端の特異四ファイバー](../../sections/ore_outer.tex) から
[III型では印なしに圏を復元](../../sections/ore_outer_recovery.tex) でき、
[調和条件でWalshも検出](../../sections/ore_outer_walsh.tex) できる。

[同じ複比](../../sections/ore_parabolic.tex) で放物型まで
[三次元アフィン空間](../../sections/ore_parabolic_quotient.tex) になり
[残る一固定点と恒等の境界](../../sections/ore_parabolic_limit.tex) は四族である。

[平行移動する二次式の有理楕円曲面](../../sections/ore_translation.tex) の
[複比写像の分岐対](../../sections/ore_translation_class.tex) で復元し、
[指定ファイバーを忘れた効果](../../sections/ore_translation_unmarked.tex) も分かる。

[重根も保つ弧](../../sections/ore_parahalf.tex) で固定点を合流させると
[二星型の等自明な面](../../sections/ore_parahalf_limits.tex) を含む
[放物型でのII型退化](../../sections/ore_parahalf_model.tex) を得る。

[必要な二捩れは内在的](../../sections/ore_parapair.tex) なので
[有理曲面と反標準曲線](../../sections/ore_parapair_class.tex) または
[印のないII型](../../sections/ore_parapair_glue.tex) で分類できる。

[二切断の一致と星型の位置](../../sections/ore_parathird.tex) を取り、
[二重曲線の二つの分岐](../../sections/ore_parathird_resolve.tex) を使って
[三面のIII型退化](../../sections/ore_parathird_model.tex) を構成する。

[自己交点からの区別](../../sections/ore_paracap.tex) により
[印を付けない一つの有理曲面](../../sections/ore_paracap_surface.tex) で放物型を復元し、
[三面と四面](../../sections/ore_paracap_union.tex) で二つのIII型を分ける。

## 二次錐に残る場

[可換類上の二つの型](../../sections/ore_ruled.tex)で、平面、中央、四平面の成分を除くと、
交換子と外積を取って零になる跡零の線型場は唯一の直線を張る。
型22と31でそれぞれ `ty−ux`, `2ty−x²` を重み2の不変式 F とする。
錐の場が t,u に行列 C で作用するとき、F の像は `−tr(C)F+q` である。
q の係数順は `t²,tu,u²` である。場の任意の倍率で割ると類を失う。

```sh
python3 computations/verify_ore_ruled.py
PYTHONPATH=computations python3 - <<'PY'
from ore_ruled import bracket, incident, recover, linear_directions
for C,q in [([[1,0],[0,-1]],[0,0,1]), ([[-1,0],[0,-5]],[2,1,0]), ([[1,2],[3,4]],[1,2,3])]:
    graph = bracket("31",C,q)
    D, form = recover("31",graph)
    print(len(linear_directions(graph)), incident("31",D,form))
PY
```

[交叉判定](../../sections/ore_ruled_incidence.tex)の実装で `B4` は純平方の四重根、`E23` は例外の二辺、
`None` はこの範囲の他成分の該当なしを示す。`recover` は二つの標準枠のいずれかで使う。
`incident` は有理係数で C が正則な場合に用いる。`L` と返れば四平面型の分類に移る。

## 節点四次での七本と楕円曲線の四捩れ

[相異なる七点の分類](../../sections/plane_nodal_geiser.tex)には節点のみの被約平面四次を使える。
節点を先に吹き上げてから分岐二重被覆を取る。七直線は節点をそれぞれ三本ずつ通り、
一本ずつ選んだ持上げを互いに交わらないようにできることを課す。
三本の三点直線を通す点は、対合の基点から消えても孤立不動点として戻る。
[七本組の数](../../sections/plane_nodal_count.tex)の表は射影自己同型で割る前の数である。
出力は節点数、直線成分数、直交根の組の軌道の大きさ、三点直線の配置数、七本組数の順である。

[二平面一二次曲面型に入る七点](../../sections/plane_harmonic.tex)は中心一つと軸上の二点を固定し
二組を交換する射影対合で判定できる。下では有理点を任意の枠で入力できる。
[楕円曲線と位数四の巡回部分群](../../sections/plane_harmonic_elliptic.tex)の対応はこの交叉の
二節点の場合に限る。位数二の点を残して部分群を忘れると同じ分岐四次になる二圏がある。
`elliptic` は二つの座標 λ,h と正規化の j を返し、四次が可約なときは `None` を返す。

```sh
python3 computations/verify_nodal_geiser.py
python3 computations/verify_plane_harmonic.py
PYTHONPATH=computations python3 - <<'PY'
from plane_harmonic import harmonic_points, identify, elliptic
for r,s in [(2,3),(1,3),(1,-1)]:
    p = identify(harmonic_points(r,s))
    print(p, elliptic(*p))
PY
```

## 二捩れ点付き楕円四次型の楕円域とPrym

[独立稿](../../papers/elliptic-equivalences.tex) の `th:criterion` と `th:elliptic-open` の開部分全体で次の対応を使える。

* [乗法核の二直線](../../sections/negative_elliptic_configuration.tex) から分岐二組、相異なる追加二点、二組をそれぞれ交換する対合の商上の一点を取る。[逆構成](../../sections/negative_elliptic_inverse.tex) は倍写像を二つの二次同種写像に分け、二重被覆の持上げの違いを転置と四捩れで吸収する。
* [周期1](../../sections/negative_elliptic_period.tex) は商への分岐または相手の組との重なりである。[種数2の曲線](../../sections/negative_elliptic_theta.tex) は整で、節点数0、1、2で分解数は90、24、6。特殊な曲線では自己同型による同一視を加える。
* 滑らかなとき、非零二捩れと、その加算で偶のままである偶シータ標数を取る。[Prymの二次商](../../sections/negative_elliptic_prym.tex) が元の楕円四次となる。[等方旗](../../sections/negative_elliptic_flags.tex) は45本。一般の曲線上で各々が異なる楕円四次を与える。[商直線](../../sections/negative_elliptic_quotient.tex) が有理でも種数2の曲線を粗空間の一般点で族にすることには障害がある。

[有限の検算](../../computations/negative_prym.py) は分解と旗を数え、八捩れの範囲内で降下、両方の持上げ、禁止因子、周期を比較し、座標交換を確認する。全域の主張には本文の証明を使う。

```sh
python3 computations/negative_prym.py
python3 -m unittest discover -s tests -p 'test_negative_prym.py'
PYTHONPATH=computations python3 - <<'PY'
from negative_prym import decompositions
for n in range(3):
    rows = list(decompositions(n))
    print(n, len(rows), sum(a in t or b in s for a,b,s,t in rows))
PY
```

### 商直線の標点も種数三曲線に組み込む

[分岐八次の曲線](../../sections/negative_octic.tex) から、重根や三重根も含め楕円域全体を復元できる。滑らかなときの像は[超楕円モジュライの既約な因子](../../sections/negative_octic_divisor.tex) で、[一般の六圏の置換群](../../sections/negative_octic_six.tex) は正六角形の対称群である。

[一つの奇シータ標数の Prym](../../sections/negative_octic_prym.tex) で[二つの相補的な楕円部分](../../sections/negative_octic_prym_elliptic.tex) を探す。[因子への所属](../../sections/negative_octic_prym_character.tex) が判定でき、[二つの非有効偶標数を加える](../../sections/negative_octic_prym_theta.tex) と圏まで戻る。

[商直線の四分岐](../../sections/negative_humbert.tex) とその上の一点が[七次の Humbert 曲線の指定](../../sections/negative_humbert_polarization.tex) を与え、さらにSklyanin型と楕円八次被覆型の二つの有標曲線が戻る。[一般の一圏の上の二曲面](../../sections/negative_humbert_fibers.tex) は次数四の del Pezzo 曲面の開部分である。

[五つの楕円曲線](../../sections/negative_humbert_glue.tex) を[十個の二捩れの関係](../../sections/negative_humbert_glue_kernel.tex) で貼ると Humbert 曲線の主偏極 Jacobi 多様体となる。[二因子は種数三の Prym、三因子は六圏の楕円四次](../../sections/negative_humbert_glue_prym.tex) に対応する。

[十個の有効な偶シータ標数](../../sections/negative_theta.tex) の差と、[同種写像の核の四因子に支えを持つ元](../../sections/negative_theta_kernel.tex) から七次の十五の指定を得る。

[不変な三十一の被覆](../../sections/negative_lifts.tex) のうち [交換子のグラフが四角形](../../sections/negative_lifts_cycle.tex) になるものが、[七次の圏を与える](../../sections/negative_lifts_septic.tex)。曲線と二捩れだけを使うには、有効な偶シータ標数の差として二度現れることを課す。

[二組に順序を付ければ](../../sections/negative_modular.tex) 二つの異なる印付き楕円曲線が得られる。[順序の交換は同時の Fricke 対合](../../sections/negative_modular_dual.tex) である。型 (1,2) の曲面のうち、積主偏極を与える降下が一つのものを双対化まで取っても同じ圏を分類する。

[三十一のうち四角形を与える種数九の被覆](../../sections/negative_cycle.tex) には四つの楕円商があり、二次同種写像が二つずつ得られる。[Prym 上で四曲線は直交し、四つの印が重なる](../../sections/negative_cycle_isogeny.tex)。

[二組を交換すると二軸が対角と反対角に移る](../../sections/negative_fourfold.tex)。[四楕円曲線から Prym を作る核](../../sections/negative_fourfold_kernel.tex) は四つの印の偶数和と、残る二捩れを二回ずつ並べた元で生成される。

[主偏極次数二の楕円部分群は八本または十本](../../sections/negative_torelli.tex) である。直交しない対を結ぶと二つの曲面と共通の印が戻り、[主偏極 Prym だけから曲線と被覆、七次の圏を復元できる](../../sections/negative_torelli_prym.tex)。二つの因子が印を忘れれば同型でもよい。

[一度だけ現れる差では四楕円商が全て同型](../../sections/negative_complement.tex) になる。[主偏極 Prym は二つの印付き因子が等しい対角](../../sections/negative_complement_prym.tex) に入り、五点のうち残る一点は動かしてよい。

[対角には二十四本または六十本の楕円部分群](../../sections/negative_diagonal.tex) があり、[印を保つ同型と Fricke 対合](../../sections/negative_diagonal_inverse.tex) だけが同じ主偏極を与える。[失う情報は残る一点](../../sections/negative_diagonal_fiber.tex) である。

[交換子の辺の両端の衝突](../../sections/negative_collision.tex) では、二つの種数三曲線が四つの節点で結ばれ、両枝で二重被覆が分岐する。[反不変な整格子と周期の極限](../../sections/negative_collision_prym.tex) が主偏極を決める。

[完全グラフの Prym は一定](../../sections/negative_complete.tex) で、[四回転で固定される印を持つ対角](../../sections/negative_complete_limit.tex) と一致する。[三十一被覆の表](../../sections/negative_complete_table.tex) では、次数二の楕円部分群の個数が 8 または 10 なら七次の圏が戻り、24 なら分割付き四点、60 なら一定となる。

[台が交わらない二つの二次因子](../../sections/negative_cusps.tex) から、[安定な五極の七次全域を X₀(2) の異なる二点で表す](../../sections/negative_cusps_surface.tex)。同時の Fricke 対合を許す。一つの尖点なら [正規化成分の印](../../sections/negative_cusps_mark.tex) が残る。

[節点を含めてエタールな被覆](../../sections/negative_semiabelian.tex) の [Prym の拡大類](../../sections/negative_semiabelian_class.tex) は一重複なら印の対を二度与える。[半アーベル群とアーベル商の主偏極](../../sections/negative_semiabelian_inverse.tex) だけで安定な五極の全域を分類できる。

[負の楕円域で二つの追加点を忘れた底](../../sections/negative_exceptional.tex) は [重なる尖点の吹き上げの開部分](../../sections/negative_exceptional_blowup.tex) である。[二偏極が一致すると元の極は使えない](../../sections/negative_exceptional_boundary.tex)。同じ組の残る一点を極に選び直すと、一重複の七次の圏と対応する。

[二組に順序を付けると双対側の一点が残る](../../sections/negative_universal.tex)。[順序を忘れると元の楕円曲線に非零二捩れと偏極差を付ければよい](../../sections/negative_universal_point.tex)。[二曲面が一つになる条件](../../sections/negative_universal_fibers.tex) は、差が指定以外の非零二捩れであるか、四回転が印を保ち差がその印に等しいことである。

## 二捩れ点付き楕円四次型の良い還元と固定した有標楕円曲線の閉包

[穴を埋めた配置](../../sections/negative_elliptic_collision.tex) では四分岐点を相異なるままにする。
[二つの係数比](../../sections/negative_elliptic_ratios.tex) を同じ座標で取り、
四切断を吹き上げて対角の狭義変換を除く。これが [AS延長の条件](../../sections/negative_elliptic_reduction.tex) である。
[グラフの正規化](../../sections/negative_elliptic_graph.tex) から閉代表への写像は、[一本の射影直線、共鳴点では二本](../../sections/negative_elliptic_fibers.tex) を収縮する。
非閉類の判定は別で、共鳴点ではなお独立稿の二方向を使う。

[階数三の束](../../sections/negative_elliptic_bundle.tex) の二次曲面族の有限商で、
有標楕円曲線を固定した三次元の閉包を得る。[収縮の芽](../../sections/negative_elliptic_cone.tex) では二次曲線の錐が現れる。
[四次線織曲面](../../sections/negative_elliptic_scroll.tex) で分岐する二重被覆が、付番を保った三次元多様体の反標準模型である。
[基本群と母線の条件](../../sections/negative_elliptic_torelli.tex) を使うと、閉包の抽象同型類だけから有標楕円曲線が決まる。
[種数二の安定極限](../../sections/negative_elliptic_tail.tex) は同時合流の例外因子で二つの種数一曲線に分かれ、
滑らかな二次曲面へ至る場合は一方の二次商が二葉層の接線方向の楕円曲線になる。

[検算](../../computations/negative_elliptic_limits.py) は例外因子の両方向の式、Legendre曲線の二次商、
二次曲線の錐と付番変更、束の行列式と分岐四次の母線の式を扱う。`corner` の第一変数が零なら
`T_0` を、それ以外なら二重二次曲線の座標の組を返す。後者で `inverse` が二つの比に戻す。

```sh
python3 computations/negative_elliptic_limits.py
python3 -m unittest discover -s tests -p 'test_negative_elliptic_limits.py'
PYTHONPATH=computations python3 - <<'PY'
from negative_elliptic_limits import corner, inverse
print(corner(0, 1))
for point in [(1,1), (1,2), (2,5)]:
    c = corner(*point)
    print(c, inverse(*c))
PY
```

## 二つのPrymと種数二曲線のモノドロミー

* [二つの有標楕円曲線](../../sections/negative_prym_pencil.tex) に対応する四点組を二つ取る。二点を共有させて残る一つの倍率を動かすと、良い還元で二次曲面に縮む曲線の種数二での像になる。[像の正規化](../../sections/negative_prym_normalization.tex) を取ると二つの有標母数は交換を除いて復元できる。[共鳴点](../../sections/negative_prym_graph.tex) での二本の像も調べ、安定曲線へのグラフを正規化した。
* [三対分割](../../sections/negative_prym_triple.tex) を固定すると、三通りの選択の有標楕円曲線に極形式の積の符号を添えれば、その分割付き曲線が決まる。Gram行列式が零なら同じ曲線が五点表示にも現れる。
* [分岐点のサイクル](../../sections/negative_prym_transvections.tex) を使い、[有標母数が異なるとき](../../sections/negative_prym_monodromy.tex) には分離節点での符号も加えて四次のシンプレクティック群を得る。[一致するとき](../../sections/negative_prym_split.tex) は変動する二つの楕円商があり、モノドロミーのザリスキー閉包の単位成分が二つの特殊線型群の直積か対角群になる。

[検算](../../computations/negative_prym_pencils.py) は判別式による内積、一定な複比の四点集合、偶部分集合の張る次元と二次写像を扱う。次の例では二つの母数と三つ目の複比、Gram行列式を順に出す。

```sh
python3 computations/negative_prym_pencils.py
python3 -m unittest discover -s tests -p 'test_negative_prym_pencils.py'
PYTHONPATH=computations python3 - <<'PY'
from negative_prym_pencils import b, cross, gram
from sympy import Integer
for q,lam,v in [(2,3,4),(12,3,2),(-1,-1,2)]:
    print(b(q), b(lam), cross(q,lam,Integer(v)), gram(q,lam,v).det())
PY
```

## 二捩れ点付き楕円四次型からのEnriques曲面と種数二の鉛筆

* [平方二の束](../../sections/negative_enriques.tex) が滑らかな連結な元を持ち、互いに交わらない八本の滑らかな有理曲線に直交するとする。[標準被覆の二次曲面](../../sections/negative_enriques_branch.tex) は滑らかで、分岐曲線は各方向四本ずつの母線になる。[二つの種数一の鉛筆](../../sections/negative_enriques_grid.tex) と [積のKummer曲面](../../sections/negative_enriques_kummer.tex) から非零二捩れ付き楕円曲線の非順序対を得る。
* [平方二の鉛筆](../../sections/negative_enriques_pencil.tex) で安定化が整な元を一つ取る。[曲面とその元](../../sections/negative_enriques_member.tex) から三対を戻し、[有限の印と商直線の一点](../../sections/negative_enriques_categories.tex) を加えると負の楕円域の全圏と往復できる。節点では主成分に二点で付く有理曲線まで含める。
* [引戻しの偶奇](../../sections/negative_enriques_integral.tex) から [反不変格子](../../sections/negative_enriques_anti.tex) の中の112個の根を使うと、[抽象曲面から二つの有標曲線を復元](../../sections/negative_enriques_torelli.tex) できる。二曲線が同種でもよい。[数値的な56個の剰余類](../../sections/negative_enriques_roots.tex) が [平方十の非常に豊富な束の存在](../../sections/negative_enriques_ten.tex) を妨げる。従って反転の反対階数六での滑らかな曲面とは同型にならない。

[検算](../../computations/negative_enriques.py) は二重被覆の式、印の選択、整数格子の引戻しと混合部分の九つの剰余類、正錐での等式を扱う。次では対合を一つ固定し、混合部分の類と根の個数、剰余類の総数とそのうち非等方なものの個数を出す。

```sh
python3 computations/negative_enriques.py
python3 -m unittest discover -s tests -p 'test_negative_enriques.py'
PYTHONPATH=computations python3 - <<'PY'
from negative_enriques import parity_code, roots, residues
print(roots(parity_code(), 1, 1))
classes = residues()
print(sum(classes.values()), sum(n for (w, q), n in classes.items() if q))
PY
```

### 組分けを固定した安定対

[二平面への退化](../../sections/negative_stable_grid.tex) と [安定性](../../sections/negative_stable_grid_pair.tex) で、追加点と分岐点が衝突しても同じ組分けを使える。[指定曲線の標準系](../../sections/negative_stable_grid_inverse.tex) から全六点を戻し、曲線の同型の延長も決める。六点に三重以上の点がなければ曲面対が得られる。[楕円域の圏](../../sections/negative_stable_grid_categories.tex) に戻すには追加二点と分岐四点がそれぞれ相異なることを課し、追加点の付け方と商直線の点を取る。

```sh
python3 computations/negative_stable_grid.py
python3 -m unittest discover -s tests -p test_negative_stable_grid.py
python3 - <<'PY'
from computations.negative_stable_grid import verify
counts=verify()
assert sum(counts.values())==76
print(sum(v for (n,planes),v in counts.items() if planes))
PY
```

二次曲面の式での恒等式、二平面への制限、ラベル付きの重複の全型で対数標準性に用いた係数の和を調べる。

### 三点ずつに分かれる極限

[重み二分の一の安定六点](../../sections/negative_split_pair.tex) の十の分離では、三対の分かれ方に応じて [二平面](../../sections/negative_split_pair_planes.tex)、[二母線](../../sections/negative_split_pair_lines.tex)、[尖点](../../sections/negative_split_pair_wall.tex) が現れる。指定曲線の [係数が二分の一以下](../../sections/negative_split_pair_low.tex) では尖点のときだけ、一側の配置を忘れる。

```sh
python3 computations/negative_split_pair.py
python3 -m unittest discover -s tests -p test_negative_split_pair.py
python3 - <<'PY'
from computations.negative_split_pair import counts
assert sum(counts().values())==10
print(counts()[2,1,0])
PY
```

二平面で分岐の二組を左右で結ぶときは、共有直線上の中心を交換する。二つの構成の式と尖点での対数的食い違い係数を検算する。

### 尖点を四直線の二重平面で置き換える

[接方向の直線](../../sections/negative_split_tail.tex) で二重平面を貼り、[二次基底変更の後の代数](../../sections/negative_split_tail_cover.tex) で平坦な極限を構成した。[係数を二分の一まで下げるときの収縮](../../sections/negative_split_tail_stable.tex) と [二重平面からの配置の復元](../../sections/negative_split_tail_inverse.tex) が両方向を与える。[二分の一を超えるとき](../../sections/negative_split_tail_high.tex) は、安定有標曲線の全てを使える。

```sh
python3 computations/negative_split_tail.py
python3 -m unittest discover -s tests -p test_negative_split_tail.py
python3 - <<'PY'
from computations.negative_split_tail import central, invariants
assert len(central())==len(invariants())==6
print(len(central()))
PY
```

自由な係数を一つ残した不変環と中央の二イデアルの共通部分を消去する。二点が重なる場合も含む両チャートと対数標準因子の平方を調べる。

### 安定曲面対の二つの射影模型

[ペンタッド表示のSegre三次多様体](../../sections/negative_segre_model.tex) の [十節点の吹上げ](../../sections/negative_segre_model_blowup.tex) と、追加二点を重くして得る [四つの小解消と六つの吹上げ](../../sections/negative_segre_model_weights.tex) を取る。標識を外す有限商が、指定の一母数族を受ける [分離的な像の正規化](../../sections/negative_segre_model_image.tex) になる。

```sh
python3 computations/negative_segre_model.py
python3 -m unittest discover -s tests -p test_negative_segre_model.py
python3 - <<'PY'
from computations.negative_split_pair import counts
assert counts()[1,1,1]+counts()[1,2,0]==6
print(counts()[2,1,0])
PY
```

十節点の括弧積、四つの局所座標と定数項での階数、重みによる四点の区別を調べる。

### ペンタッドと三対の有限商

[三対に対応するペンタッドの三対](../../sections/negative_segre_toric.tex) から [一つの二項式の射影模型](../../sections/negative_segre_toric_equation.tex) が得られる。[割当ての二重被覆](../../sections/negative_segre_toric_mark.tex) は分岐因子のほか特異直線上でも一点になる。[商直線の点も固定する](../../sections/negative_segre_toric_branch.tex) と、全三対を交換する対合の場合と、種数二曲線 y²=x⁵−x 上の一圏の場合だけが残る。

```sh
python3 computations/negative_segre_toric.py
python3 -m unittest discover -s tests -p test_negative_segre_toric.py
python3 - <<'PY'
from computations.negative_split_pair import counts
assert list(sorted(counts().values()))==[2,4,4]
print(sum(counts().values()))
PY
```

十六置換と指標、三乗和からの変換、三種類の節点像と位数四の例外を検算する。

### 二本の線束と圏の四次元のコンパクト化

[有標曲線族](../../sections/negative_marked_bundle.tex) の [反標準束の切断](../../sections/negative_marked_bundle_lines.tex) を使い、商直線の一点を [二つの射影模型](../../sections/negative_marked_bundle_space.tex) へ延ばす。大きい係数では [八つの境界因子](../../sections/negative_marked_bundle_boundary.tex) があり、複比から一つの関係が得られる。小さい係数では一つの境界因子を縮める。

```sh
python3 computations/negative_marked_bundle.py
python3 -m unittest discover -s tests -p test_negative_marked_bundle.py
PYTHONPATH=computations python3 - <<'PY'
from negative_marked_bundle import ranks, splittings
assert sum(map(len,splittings()))==10
print(ranks())
PY
```

座標変更、縮む側の二点を指定した切断、衝突と分離の各軌道での複比の関数の位数を調べる。スクリプトの位数は標識を外す前のもので、同じ分岐組の二点の衝突では商を取ると二で割る。

### 良い還元を与える印の開集合

[四分岐点を残す吹上げ](../../sections/negative_marked_reduction.tex) 上で、追加二点が重なる場所と分離した側で一方の線だけを取る場所を除く。[得られる開集合](../../sections/negative_marked_reduction_open.tex) がちょうど良い還元の AS 延長を許す。[ベクトル場の零点と分岐点](../../sections/negative_marked_reduction_values.tex) で閉代表を計算し、[正規化を要しないグラフ](../../sections/negative_marked_reduction_graph.tex) を得る。

```sh
python3 computations/negative_marked_reduction.py
python3 -m unittest discover -s tests -p test_negative_marked_reduction.py
python3 - <<'PY'
from computations.negative_marked_reduction import graph
assert len(graph().polys)==3
print(len(graph().polys))
PY
```

二つの射影直線の切断の同時合流、有限零点と吹上げの方向の等式、二重二次曲線の母数からの逆を検算する。判定は四分岐点が安定化後に相異なる範囲で閉代表を読むもの。

### 周期一の分岐値の二重被覆

[反標準切断の判別式](../../sections/negative_period_cover.tex) から余分な因子を除き、[複比の平方根](../../sections/negative_period_cover_normal.tex) で正規化する。四本の曲線上では [横断型 A1 の解消](../../sections/negative_period_cover_resolution.tex) が得られる。[商での有理性](../../sections/negative_period_cover_category.tex) と、[良い還元で周期一を保つ弧の全閉代表](../../sections/negative_period_cover_limits.tex) を求めた。

```sh
python3 computations/negative_period_cover.py
python3 -m unittest discover -s tests -p test_negative_period_cover.py
python3 - <<'PY'
from computations.negative_period_cover import table
assert [r[2] for r in table()]==[1,0,2]
print(len(list(table())))
PY
```

三つの分離で判別式の余分な因子の次数と二重被覆の判別因子の位数を分けて出力する。解消の二チャートと二組交換の不変式も検算する。

### 二つの尖点での延長の障害

[四点の二重被覆の成分群](../../sections/negative_cusp_position.tex) と [関係空間の偶奇](../../sections/negative_cusp_position_obstruction.tex) から、商直線の印が入れない場所を求める。[四点だけの鉛筆の二点の吹上げ](../../sections/negative_cusp_position_pencil.tex) で狭義変換の直線と他の二つのファイバーの一点ずつを除く。[六点模型と周期一](../../sections/negative_cusp_position_boundary.tex) に移すと、一方の尖点では分岐値を選ぶ周期一の族を全て除外できる。

```sh
python3 computations/negative_cusp_position.py
python3 -m unittest discover -s tests -p test_negative_cusp_position.py
python3 - <<'PY'
from computations.negative_cusp_position import component_table
assert sum(p!=q for p,q in component_table(9).values())==0
print(len(component_table(9)))
PY
```

混合した分離での消去、重根の条件、二根の付値、巡回群で残る中点と二捩れの符号を検算する。判定は必要条件。二つの追加点の位置はここで使用していない。

### Kummer 直線への忘却射

[点の差の二倍公式](../../sections/negative_kummer_pencil.tex) で二組の交換を割る。[標的の曲面](../../sections/negative_kummer_pencil_surface.tex) は Hirzebruch 曲面の対合商から二つの節点の像を除いたもの。[二つのトーラスの座標と平方根の符号](../../sections/negative_kummer_pencil_torus.tex) により [既存の吹上げからの全射](../../sections/negative_kummer_pencil_graph.tex) が得られる。追加二点を自由に選べば、先の位置の必要条件は十分でもある。

```sh
python3 computations/negative_kummer_pencil.py
python3 -m unittest discover -s tests -p test_negative_kummer_pencil.py
python3 - <<'PY'
from computations.negative_kummer_pencil import boundary
assert boundary()[1]==boundary()[2]
print(len(boundary()))
PY
```

接線での二倍、二重互換と複比の逆転、狭義変換と二つの例外曲線、二尖点での座標変換、厚い側に合わせた符号を確認する。

### 四つの曲面ファイバーと例外的な二重平面

[忘却射の被約ファイバーの表](../../sections/negative_kummer_fibers.tex) は二尖点も含む。[二つの追加点の安定群](../../sections/negative_kummer_fibers_stabilizer.tex) が位数四の巡回群になる一点では、[二本の接線と二次曲線で分岐する二重平面](../../sections/negative_kummer_fibers_double.tex) から一本の曲線を除く。ここが [平坦でない唯一のファイバー](../../sections/negative_kummer_fibers_flat.tex) である。

```sh
python3 computations/negative_kummer_fibers.py
python3 -m unittest discover -s tests -p test_negative_kummer_fibers.py
python3 - <<'PY'
from computations.negative_kummer_fibers import anticanonical
assert anticanonical(1,-1)==(0,1,-2)
print(anticanonical(1,-1))
PY
```

曲面の式、反標準切断とその二倍の不変部分、対角と反対角の像、非零二捩れ上での自由作用、単位元上での二つの座標変換を検算する。

### 標準被覆と平坦化

[次数二の開曲面の標準被覆](../../sections/negative_kummer_flattening.tex) は次数四の開曲面である。[曲面全体の法束](../../sections/negative_kummer_flattening_normal.tex) は標準束二つの直和。[底と全空間の同時吹上げ](../../sections/negative_kummer_flattening_blowup.tex) で平坦となり、[支配的な基底変更に対して普遍性](../../sections/negative_kummer_flattening_universal.tex) を持つ。

```sh
python3 computations/negative_kummer_flattening.py
python3 -m unittest discover -s tests -p test_negative_kummer_flattening.py
python3 - <<'PY'
from computations.negative_kummer_flattening import strict_transform
print(len(strict_transform()))
PY
```

標準形式の符号、四点の同時表示、反不変部分のイデアルの二乗、捩れを除いたチャートを確認する。

### 多角形での追加二点の極限

[薄色の部分和](../../sections/negative_cusp_marks.tex) の零点で、[二角形の二斜率](../../sections/negative_cusp_marks_mixed.tex) と [安定な多角形の調和な四点](../../sections/negative_cusp_marks_separate.tex) から追加点を読み戻す。ここでは境界の関数体で比較する。

```sh
python3 computations/negative_cusp_marks.py
python3 -m unittest discover -s tests -p test_negative_cusp_marks.py
python3 - <<'PY'
import sympy as s
from computations.negative_cusp_marks import project, T
print([s.degree(g,T) for g in project()])
PY
```

二つの固有空間への射影、Tate 座標の二つの極限、斜率と追加点の変換、対角と禁止式の対応を確認する。

### 閉代表のグラフと二つの比による AS 延長

[四点の鉛筆の上の曲面族](../../sections/negative_cusp_family.tex) は、[単位元](../../sections/negative_cusp_family_section.tex) と [非正規な因子](../../sections/negative_cusp_family_node.tex) の貼合せを経て、[閉代表のグラフ全体](../../sections/negative_cusp_family_graph.tex) を再構成する。一般点が負の楕円域の弧では、[四点の許容位置と二つの比](../../sections/negative_cusp_family_arcs.tex) で AS 延長の必要十分条件と閉代表が得られる。非閉軌道の区別には楕円稿の表のラベルを残す。

```sh
python3 computations/negative_cusp_family.py
python3 -m unittest discover -s tests -p test_negative_cusp_family.py
python3 - <<'PY'
from computations.negative_cusp_family import chart_checks, node_checks, unit_checks
print(sum(len(list(g())) for g in (chart_checks,node_checks,unit_checks)))
PY
```

三つの付番変更とその逆、非正規因子の正規化上での座標、特殊化の一致、単位元での写像と逆を検算する。二点が節点に近付く速さを変えた例も含む。

### 周期一の二因子の閉包

[分岐値と追加点の二因子](../../sections/negative_period_divisors.tex) を全曲面族の中で閉じる。[入射条件の特殊化](../../sections/negative_period_divisors_boundary.tex) を七つの層の表と比較すると、[最小周期一の閉代表全て](../../sections/negative_period_divisors_closure.tex) が周期一の楕円域から得られる。[入射因子の正規化](../../sections/negative_period_divisors_normal.tex) は付番を保つとアフィン直線束である。

```sh
python3 computations/negative_period_divisors.py
python3 -m unittest discover -s tests -p test_negative_period_divisors.py
python3 - <<'PY'
from computations.negative_period_divisors import incidence, p, r
print(incidence(r, 0, p))
PY
```

二つのチャートでの追加点の式、付番変更、調和な四点と二角形の周期条件、単位元と二尖点の特殊化を検算する。

### 負の楕円域の種数五の K3 曲面

[四つの入射曲線](../../sections/negative_incidence_k3.tex) に沿う二重被覆は [二次同種な楕円曲線の積の Kummer 曲面](../../sections/negative_incidence_k3_cover.tex) である。[原始偏極と対合、商の曲線と二点](../../sections/negative_incidence_k3_recovery.tex) で楕円域の無標識アーベル圏と有界導来圏を復元する。[超越格子](../../sections/negative_incidence_k3_lattice.tex) の判別式は複素乗法のない場合に 32、例外の次数二の母数曲面の場合に 16 である。

```sh
python3 computations/negative_incidence_k3.py
python3 -m unittest discover -s tests -p test_negative_incidence_k3.py
python3 - <<'PY'
from computations.negative_incidence_k3 import points
print(len(list(points())))
PY
```

四点による因数分解、三つの二次式、代表例の十六節点の接空間と二次形式の階数、一般と複素乗法の例の二つの整数格子を検算する。

### 例外の二重平面と安定多角形の K3

[位数四の作用の持上げ](../../sections/negative_incidence_torsor.tex) を用いると、例外の二重平面の上の K3 曲面に [切断のない種数一の構造](../../sections/negative_incidence_torsor_fibers.tex) が現れる。Jacobian は安定な多角形の K3 である。[判別式と正方格子](../../sections/negative_incidence_torsor_lattice.tex) の比較、Nikulin と K3 の大域 Torelli 定理により、[種数五の Kummer 曲面の次数二の有理自己写像](../../sections/negative_incidence_torsor_self.tex) を得る。

```sh
python3 computations/negative_incidence_torsor.py
python3 -m unittest discover -s tests -p test_negative_incidence_torsor.py
python3 - <<'PY'
from computations.negative_incidence_torsor import change
print(change().det())
PY
```

二重被覆の式、格子基底での作用、固定点数、多重切断と切断条件、二つの根格子と判別式を検算する。

### 切断の障害を表す二捩れ

[巡回被覆からの降下](../../sections/negative_incidence_brauer.tex) で、Jacobian の作用を保つ四つの主等質空間を得る。[一般ファイバーからの延長](../../sections/negative_incidence_brauer_extension.tex) でこれが多角形の K3 曲面の二捩れ Brauer 群全体を尽くす。例外二重平面は [すべての自己同型が固定する唯一の非零類](../../sections/negative_incidence_brauer_lattice.tex) となる。
次は降下、共役、正方格子の向きを保つ等長群と指標の核を調べる。延長と端写像の同型は本文で証明する。

```sh
python3 computations/negative_incidence_brauer.py
python3 -m unittest discover -s tests -p test_negative_incidence_brauer.py
python3 - <<'PY'
from computations.negative_incidence_brauer import *
assert orbit((1, 1)) == {(1, 1)}
assert [gram(v).det() for v in characters()] == [4, 16, 16, 16]
print(gram((1, 1)).det())
PY
```

### 非被約なファイバーを含む相対変換

[グラフのイデアルの降下](../../sections/negative_incidence_transform.tex) で、切断の障害そのものが核を捻る。二つの随伴を使って [相対対角の自己同値](../../sections/negative_incidence_transform_diagonal.tex) を証明し、[四つの種数一曲面から多角形の K3 の捻った導来圏への同値](../../sections/negative_incidence_transform_global.tex) を得る。例外の二重平面から来るものは種数五の Kummer 曲面の導来圏に同値である。

次は随伴の三角恒等式を使った後の直和消去の形と、零切断を使った自己変換の数値作用を点検する。三乗では特異ファイバーの根の符号が変わる。層の降下と関手の同値は本文を参照する。

```sh
python3 computations/negative_incidence_transform.py
python3 -m unittest discover -s tests -p test_negative_incidence_transform.py
python3 - <<'PY'
from computations.negative_incidence_transform import *
A, B, line = actions()
P = -A*line
assert P**3 != twist(-6)
assert P**6 == twist(-12)
print((P**3)[4, 4])
PY
```

### 捻った変換と超越格子

[核を位相的に直線束で補正](../../sections/walsh_mukai_integral.tex) し、[合成と対の保存](../../sections/walsh_mukai_integral_pairing.tex) から、積分変換による同値は Brauer 指標の核を整 Hodge 等長に移す。出発側に正の階数の捻ったベクトル束がある場合を扱う。Walsh の四束や通常の K3 ではこの条件が成り立つ。任意の三角同値の表現可能性と向きはここでは使わない。

[負の四つの主等質空間から得る K3](../../sections/negative_incidence_transform_surfaces.tex) は楕円構造を忘れると三種類であり、例外の二重平面だけが Kummer 曲面になる。次の検算では二つの双曲平面に正方格子を埋め、Mukai 格子の中で指標の核と代数的部分の原始性、直交性と判別式を調べる。共通のユニモジュラーな直和因子を省略している。

```sh
python3 computations/twisted_kernel_lattices.py
python3 -m unittest discover -s tests -p test_twisted_kernel_lattices.py
python3 - <<'PY'
from computations.twisted_kernel_lattices import *
assert gram(graph(1, 1)) == 4*sp.eye(2)
print([gram(graph(a, b)).det() for a, b in product(range(2), repeat=2)])
PY
```

## 二捩れ点付き楕円四次型の共鳴と二つの楕円曲線

[共鳴点の上](../../sections/negative_resonant_forms.tex)では、二つの直線のうち片方に二点を取り、
二つの二次因子と、積曲面の有理二形式および双標準形式を指定する。
空の因子と零の場を許し、残る微分の留数で最小周期を読む。
`resonant` は第一の場の係数、他の二つの場の係数の三つ組を順に受け、
二平面一二次曲面型、四平面型への所属と最小周期を返す。

[近くの反標準鉛筆](../../sections/negative_resonant_pencil.tex)では二つの四角形を取る。
[二重被覆](../../sections/negative_kummer.tex)で現れる二つの楕円曲線には各々非零二捩れ点が付く。
二捩れ点込みの同型で二角形の出現を判定し、K3曲面の切断群の階数で同種性を判定する。
二つの複比不変量 w と反復留数の平方二つが圏を決めるのは、選んだ強エタール比較の解析的近傍で
両方の四点がそれぞれ相異なる範囲である。次は線型切片の有理式の例で、近傍の大きさは判定しない。
`fiber_profile` は有理楕円曲面の二角形と節点の個数、切断群の自由階数と捩れの不変因子を返す。

```sh
python3 computations/verify_negative_kummer.py
PYTHONPATH=computations python3 - <<'PY'
from negative_kummer import resonant, slice_point, marking, fiber_profile
print(resonant(1,(0,0,1),(1,3,1)))
for a,b in [(1,2),(1,1),(0,0)]:
    assert marking(*slice_point(a,b,2,3)) == (a,b,2,3)
    print(fiber_profile(a,b))
PY
```

## 負の四角形と六直線

[対角線への二延長](../../sections/negative_diagonals.tex)は、四角形の線束を対角線を加えた曲線に
延ばす二点を記録する。`coordinate(P,r)` は一周の輸送と一つの三角形の輸送から、
閉代表の二つのモジュライ曲線の座標を返す。
`classes(P,N)` の第二引数は後者の四分の一に当たる独立稿の N₀ である。
両対角線の二次因子の型の各代表を一度ずつ返し、`dimension` が1なら
零を除く複比座標 w の全域を動く。0なら一類である。

[四角形の部分平滑化](../../sections/negative_diagonal_curves.tex)では二次曲線と二直線、
ねじれ三次曲線と割線が現れる。六直線では[小解消の二本の例外直線](../../sections/negative_small_modular.tex)
に位数四の部分群が対応する。`nodal_markings` に d と二つの斜率を与えると
Y₀(4) と X₀(2) の座標を返す。斜率の無限遠 `None` は幅2の尖点で整節点極限を与えない。
二種類の印は二次錐への特殊化で保たれる。検算では二つの小解消の斜率、同時のグラフ、
軌道の個数、二次式の関係を調べる。解析的比較や圏同値の尽性は原稿の証明を使う。

```sh
python3 computations/verify_negative_diagonals.py
PYTHONPATH=computations python3 - <<'PY'
from negative_diagonals import classes, coordinate, nodal_markings
from sympy import I
print(coordinate(-1,I))
for p in [2,-1]:
    reps = classes(p,1)
    print(sum(t.dimension==0 for t in reps), sum(t.dimension for t in reps))
print(nodal_markings(I,2,2))
PY
```

## 負の二次曲面と二つの葉層

[二つの特性葉層](../../sections/negative_contact_surface.tex)を順序なしで取り、共通特異点を
高々二点吹き上げる。次数6のときは二点が一つの母線にあり、弱del Pezzo曲面に
自己交点 −2 の曲線が残る。[偏極が一致する極限](../../sections/negative_contact_limits.tex)
では四角形で平滑化されていた節点の一部を吹き上げる。
[双有理共役](../../sections/negative_contact_cremona.tex)で閉代表を区別できない場合でも
高々二つに限られる。`birational_pair(n)` は二つになる無限系列の閉代表母数を返す。

[共鳴点への弧](../../sections/negative_contact_resonance.tex)では二つの頂点対で
線型部の固有値の比が −1、1 に近づく。`resonant_arc` にその順で
吹上げの有無を与え、共鳴点上の五係数 c,B,C,X,Y を与える。
下例は同じ商の弧の極限が連続に動き、特殊点で最小周期が2へ上がる例である。
`local_class` の引数は二次式の係数を降べきの順に並べた三つ組で、
場としては一次項に負号を付ける。[近傍の二形式](../../sections/negative_local_period.tex)の
線型表示で、周期と二平面一二次曲面型・四平面型への所属、共鳴点かどうかを返す。
強エタール近傍の大きさは判定しない。例の t は形式母数である。

```sh
python3 computations/verify_negative_contact.py
PYTHONPATH=computations python3 - <<'PY'
from negative_contact import birational_pair, local_class, resonant_arc
from sympy import Symbol
print(birational_pair(2))
for c in (0,1,2):
    a = resonant_arc(Symbol("t"),1,0,c,0,1,0,1)
    b = resonant_arc(0,1,0,c,0,1,0,1)
    print(c, a, local_class(*b))
PY
```

## 接点の二つの方向と長さ二のスキーム

[二重二次曲線と接する二本](../../sections/negative_tangent_clusters.tex)で
共通の接点を一つ取る。四移動の微分が作る平行移動の四分の一を単位にする。
孤立部分の射影で得る二点を (r,s), (−r,−s) とし、`k=s/r`, `l=rs` を取る。
合流していれば接線を使う。`None` は無限遠である。
[次数4の弱del Pezzo](../../sections/negative_cluster_surface.tex)から転置で
割った次数6の面で `quotient` が u, σ と最小周期を返す。
[無限遠の枝](../../sections/negative_cluster_limits.tex)で `limits` が返すのは
反標準次数と、次数7の場合の吹上げ中心での固有値の比とその逆数との平均である。

```sh
python3 computations/verify_negative_clusters.py
PYTHONPATH=computations python3 - <<'PY'
from negative_clusters import cluster, limits, quotient, recover
for k,l in [(None,4),(0,4),(-1,0),(3,3)]:
    t,h = recover(k,l)
    print(cluster(t,h), quotient(k,l))
for s in [-3,0,3]:
    print(s, sorted(limits(s,ribbon=True)), sorted(limits(s,ribbon=False)))
PY
```

## 節点四次と二角形から種数2の曲線へ

[節点での二つの同型](../../sections/negative_nodal_pencils.tex)と
[接点まで延びる二点](../../sections/negative_nodal_family.tex)を使う。
`from_node(q,p,n)` は二角形の表示、`from_tacnode(t,h)` は接点の表示を入力とする。
[五点と二次因子](../../sections/negative_five_points.tex)で三つの共通分岐値を
∞, 0, 1 とする。`configuration(a,b,u)` で残り二値が a,b、因子の方程式は
(X−a)(X−b)=u/4 である。`reflect()` は同型、`exchange()` は二つの楕円商を交換する。
`classification()` は放物型、二点の合流、最小周期、Walsh、反転をこの順で返す。
同じ指定から閉と非閉を一つずつ得る。`u=0` は導手なので `closed_point()` だけを使う。

```sh
python3 computations/verify_negative_five_points.py
PYTHONPATH=computations python3 - <<'PY'
from negative_five_points import configuration, from_node, from_tacnode
z = from_tacnode(0,2)
for p in [from_node(2,3,5),z,z.exchange()]:
    print(p, p.divisor(), p.cover(), p.classification())
for u in [0,5]:
    print(u, [configuration(2,b,u).closed_point() for b in [-1,2]])
PY
```

[四重被覆の代数](../../sections/negative_genus_two_limits.tex)は五点の衝突時も
平坦である。[楕円商の二次同種写像](../../sections/negative_two_isogenies.tex)を通すと、
導手で消えるのは位数4の巡回部分群の対応である。
[次数5のdel Pezzo](../../sections/negative_bielliptic_surface.tex)は
有理曲線上の五点を全て順序付けた側。三点が重なった四枝の被覆を安定曲線に
替える際、二つの可動点の接近の比により極限が変化する。

## 安定な多角形と判別式4のK3

[二つの線型系](../../sections/negative_polygon_systems.tex)を多角形と孤立部分の
両方に制限し、切断の積の核で窓を復元する。
[調和な四点](../../sections/negative_polygon_harmonic.tex)の式に従い、
`polygon(d,m,n)` に二偏極の差の平方根 d と二傾き m,n を与える。無限遠は `None`。
四角形では m が無限遠。返り値は α², a², b′², ab′, a/b′, 最小周期、合流数である。
[K3曲面](../../sections/negative_polygon_k3.tex)への持上げの平方は、
[比の楕円束](../../sections/negative_polygon_ratio.tex)で `square_at_point(h,t)` とする。
この曲面は二点の商を二重に覆う。符号の選択を圏同値類に加えない。

```sh
python3 computations/verify_negative_polygons.py
PYTHONPATH=computations python3 - <<'PY'
from negative_polygons import polygon, ratio_chart, square_at_point
for data in [(-4,2,8),(-4,-5,-4),(1,0,4),(2,None,2)]:
    p = polygon(*data)
    print(p)
    if p.ratio not in (0,1,-1,None) and p.alpha2:
        assert ratio_chart(p.alpha2,p.ratio,p.product)==p
        print(square_at_point(p.ratio,p.product))
PY
```

## 純平方全体と種数一の完全交叉

[完全交叉の族の切断空間](../../sections/square_diagonal.tex) に[対角イデアルによる作用素](../../sections/square_diagonal_kernel.tex) を作る。[行列式の微分から滑らかな楕円曲線の六関係](../../sections/square_diagonal_smooth.tex) が得られる。

[四角形上の輸送係数](../../sections/square_transport.tex) と[輸送を保つ特殊化](../../sections/square_transport_family.tex) により、[五つの輪を含め六関係が同じ構成で戻る](../../sections/square_transport_inverse.tex)。

[第一位置の枠を残した空間](../../sections/square_relative.tex) で、[可換点の完備環](../../sections/square_relative_cone.tex) と[相対 Picard からの射](../../sections/square_relative_extension.tex) を比較できる。非被約曲線にも交代部分の逆を延長する。

[零切断の微分](../../sections/square_linear_plucker.tex) は Plücker 包含の非零定数倍である。[加法群となる十四類](../../sections/square_linear_additive.tex) で従来の Poisson 対応と新しい構成が同じ圏を与える。

[第一位置を固定したときの逆像](../../sections/square_normal.tex) を調べ、[閉軌道の持ち上げ](../../sections/square_normal_closed.tex) を使うと、[正規化の開部分](../../sections/square_normal_open.tex) が相対 Picard の零切断の補集合になる。輸送が −1 の四角形でのみ、四頂点の巡回順序に応じて三点に分かれる。

[正規化の非分岐性](../../sections/square_pinch.tex) と[三組の法方向の独立性](../../sections/square_pinch_tangent.tex) により、[三つの枝の貼合せ](../../sections/square_pinch_conductor.tex) は被約な四角形の軌道に沿う。良い商ではこの欠損が消える。

[鉛筆の判別四次](../../sections/square_weierstrass.tex) から作る三次曲線の群は、[微分を保つ延長](../../sections/square_weierstrass_log.tex) によって、[全完全交叉の相対 Picard](../../sections/square_weierstrass_picard.tex) を与える。共通因子を持つ場合にも同じ式で加法群が定まる。

[共通因子を持つ鉛筆](../../sections/square_blowup.tex) の平面と直線も含め、[正規化の可換点を吹き上げた空間](../../sections/square_blowup_model.tex) は全鉛筆上の Weierstrass 族の滑らかな部分に同型である。[零切断の収縮と三枝の貼合せ](../../sections/square_blowup_classes.tex) で元の空間を得る。

[重み付きの射影模型](../../sections/square_weighted.tex) では、[標点が三次曲線の特異点である部分だけを除く](../../sections/square_weighted_model.tex) と正規化になる。射影模型は[反標準環から復元](../../sections/square_weighted_canonical.tex) でき、原始偏極の次数は 1430 である。

[原始偏極の不変式環](../../sections/square_quotient.tex) は多項式環で、[商の重み付き座標](../../sections/square_quotient_image.tex) は既存の三値に一致する。[特異標点の境界](../../sections/square_quotient_boundary.tex) は点とその点で特異な二次曲面を使う二段の射影束で解消できる。

[二標点を安定化で記録](../../sections/square_marked.tex) し、[二つの退化で接方向を確認](../../sections/square_marked_stack.tex) すると、[二点付き種数一安定曲線の粗モジュライ](../../sections/square_marked_surface.tex) は正規化した純平方射影商の可換点の重み (2,3) の吹上げになる。

可換点に向かう一つの商の弧を固定する。[接触次数の上限](../../sections/square_contact.tex) では[安定極限の核に対応する全ての半安定鉛筆](../../sections/square_contact_maximum.tex) を得る。[上限未満の各非負有理数](../../sections/square_contact_all.tex) では全ての不安定鉛筆が可能になる。

[第一位置を保つ反転](../../sections/square_reversal.tex) は標点の符号を替える。[固定スキーム](../../sections/square_reversal_fixed.tex) は可換点と二捩れからなり、[Sklyanin型と楕円八次被覆型の交叉](../../sections/square_reversal_scheme.tex) は後者の主束としてスキームの意味でも被約である。

[交叉の二端点](../../sections/square_fricke.tex) は安定曲線の境界と重複度一、二で交わる。[二つの曲線を交換する Fricke 対合](../../sections/square_fricke_dual.tex) は二端点を交換する。[二曲線が同型になる四圏](../../sections/square_fricke_fixed.tex) のうち二圏だけで有標同型が成り立つ。

[五つの輪の二次被覆](../../sections/square_cover.tex) は座標を二乗して行列式の二因子の交線を与える。[反不変な層の自乗](../../sections/square_cover_trace.tex) は捩れを除くと節点のイデアルになる。[積を持つ層での逆構成](../../sections/square_cover_inverse.tex) が交叉の全圏に共通である。

[相対対合](../../sections/square_norm.tex) と[ノルム](../../sections/square_norm_family.tex) により、[被覆上の偏極を一つ指定した族の往復](../../sections/square_norm_inverse.tex) が得られる。指定する偏極の類は二枚の有限エタール被覆であり、幾何点ではどちらの選択でも同じ圏となる。

[全域の定理と商の弧](../../sections/square_picard.tex)を使う。
`pencil_kind(F,G)` は二次式の鉛筆から
[一般Jacobi多様体の型](../../sections/square_jacobian.tex)または共通平面と直線の位置を返す。
この型だけで圏の同値は判定できない。
滑らかな場合は楕円曲線と非零点が必要であり、
[節点を持つ五つの輪](../../sections/square_polygons.tex)では多重次数と
一周の輸送を逆数まで取る。`polygon` はこのデータから二次式と一辺を返す。
[加法的な境界](../../sections/square_additive.tex)では同じ型の中で鉛筆自体を比較する。
全て有理数の入力例で幾何的な類を扱う。

```sh
python3 computations/verify_square_picard.py
PYTHONPATH=computations python3 - <<'PY'
from square_picard import pencil_kind, polygon, x, y, z, w
for pair in [(x*x+y*y+z*z+w*w, y*y+2*z*z+3*w*w),
             (2*x*z+y*y,2*x*y+w*w), (x*x,x*y), (x*y,x*z)]:
    print(pencil_kind(*pair))
for degrees in [(1,1,1,1),(2,1,1),(2,2),(3,1),(4,)]:
    pair, edge = polygon(degrees,-1)
    print(degrees, pencil_kind(*pair), pair, edge)
PY
```

## 反転の特異層、偏極Enriques曲面と三次曲面

[次数十の曲面と標準被覆](../../sections/reflection_enriques.tex)の条件は
ノルムの引戻しに二重平面がないことを使う。
[二束は順序を除き一意](../../sections/reflection_enriques_unique.tex)であり、
[族からの復元](../../sections/reflection_enriques_family.tex)は非被約基底にも使える。
[二つ目の埋込み](../../sections/reflection_reye.tex)で直線の合同を得る。
滑らかな場合に [次数一の直線が十本](../../sections/reflection_lines_ten.tex)であれば、
[三次曲面とHessian](../../sections/reflection_sylvester.tex)に移る。
`sylvester` の入力は射影的な五数。`polar_cubics` には四変数の二次式の基底を与える。
滑らかさを仮定せずに極三次式の空間の次元だけで直線数を判定しない。

```sh
python3 computations/verify_reflection_enriques.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_enriques import sylvester, permutations_to, polar_cubics
for b in [(1,1,1,1,1), (1,2,3,5,7), (1,1,2,3,5)]:
    f, web, hessian = sylvester(b)
    g, = polar_cubics(web)
    print(b, len(permutations_to(b,b)), (f/g).cancel())
PY
```

## 数値類からの反転の復元と抽象曲面を固定した個数

* 滑らかなEnriques曲面の [標準被覆の反不変部分](../../sections/reflection_reye_period.tex) で、全てとの交叉が偶数の平方負四の代数的な類を取り、数値格子の法二の集合に移す。[平方十の豊富な数値類](../../sections/reflection_reye_numerical.tex) がこの集合に入り、正の等方類の次数が3以上なら、[四次曲面への二射](../../sections/reflection_reye_quartic.tex) が得られる。[二つのコホモロジーの消滅](../../sections/reflection_reye_vanishing.tex) と [対角を避ける完全交叉](../../sections/reflection_reye_bilinear.tex) から [圏へ戻す](../../sections/reflection_reye_inverse.tex)。切断の階数の仮定は不要である。
* [次数三の十個の等方類](../../sections/reflection_reye_frames.tex) が法二の基底を与える。二つの和が上の集合に入るものを除き、[反不変部分のHodge等長群](../../sections/reflection_reye_glue.tex) で割れば、[固定した曲面に対応する全ての圏](../../sections/reflection_reye_fibers.tex) が得られる。[被覆のPicard数が11](../../sections/reflection_reye_count.tex) でこの集合が空でなければ13,056類である。[十個の等方類](../../sections/reflection_reye_nodes.tex) に対応する節点の二平面は、それぞれ合同上に同じ数値類の平面三次曲線を切る。
* [検算](../../computations/reflection_reye_frames.py) は交叉数の候補、Hilbert多項式、全496個の剰余類の持上げを確認し、十個の和を固定して順序を忘れた基底を生成する。下の例では標準基底と六文字に関するトランスベクションの像で、第二の直交する剰余類が障害になるかを調べる。最後の行は三つの剰余類がある場合の入射する節点の添字を二進法で表す。

```sh
python3 computations/reflection_reye_frames.py
python3 -m unittest discover -s tests -p 'test_reflection_reye_frames.py'
PYTHONPATH=computations python3 - <<'PY'
from reflection_reye_frames import STANDARD, U, forbidden, lines, transform
for frame in [STANDARD, transform(STANDARD, 63)]:
    print(65 in forbidden(frame))
print([format(a, '010b') for a in lines(STANDARD, {U, 7, U ^ 7})])
PY
```

## 反転の十四の直線配置とSegre三次多様体

* [反不変な根系の一つの成分](../../sections/reflection_reye_roots.tex) のCoxeter数から2を引けば直線の本数となる。[法二での根の像](../../sections/reflection_reye_binary.tex) で、直線と十節点の [十四の入射配置](../../sections/reflection_reye_table.tex) を得る。可能な本数は0から6と10である。[標準被覆の周期](../../sections/reflection_reye_existence.tex) を指定して全行を実現し、その [非常に一般の点での個数](../../sections/reflection_reye_stabilizer.tex) も決められる。
* [抽象Enriques曲面からの復元](../../sections/reflection_reye_cubic.tex) により、五面体表示を持つ滑らかな三次曲面に対応する条件は根系にE6成分があることである。六本の直線が二つの三角形を作る場合にも、曲面だけからこの型の圏が決まる。
* [直線が変形後も残る条件](../../sections/reflection_reye_walls.tex) はGram行列で決まる。十本では [Segre三次多様体の十節点に双対な配置](../../sections/reflection_reye_segre.tex) が現れる。十本の一部だけが残る可能性は、空集合と全体も数えて162通りである。

[根系の計算](../../computations/reflection_reye_roots.py) は基底を全て調べ、配置ごとのWeyl軌道とその大きさを出す。A7+ は法二の像が単射でない方である。[変形の計算](../../computations/reflection_reye_walls.py) は余次元と残る直線数を組にして数える。次の例はD5で六本のうち三本以上を残せる集合を本数ごとに数える。

```sh
python3 computations/reflection_reye_roots.py
python3 computations/reflection_reye_walls.py
python3 -m unittest discover -s tests -p 'test_reflection_reye_*.py'
PYTHONPATH=computations python3 - <<'PY'
from collections import Counter
from reflection_reye_walls import examples, flats
a = examples()['D5']
print(sorted(Counter(len(s) for s in flats(a) if len(s) >= 3).items()))
PY
```

## 反転の二つの三角形、種数二曲線、二捩れ点付き楕円四次型

* [反不変周期](../../sections/reflection_triangles_period.tex) でA7の [原始閉包](../../sections/reflection_triangles_glue.tex) を取るとE7の二倍になる。直交補を二で割った [許される周期](../../sections/reflection_triangles_domain.tex) は [積偏極でない主偏極アーベル曲面](../../sections/reflection_triangles_wedge.tex) の周期で、貼合せの印が [二捩れ上の二つの平面](../../sections/reflection_triangles_theta.tex) を与える。
* [滑らかな種数二曲線と偶シータ標数](../../sections/reflection_triangles_curve.tex) で圏と往復できる。[標準被覆](../../sections/reflection_triangles_kummer.tex) はJacobi多様体のKummer曲面。同じ曲線上の [異なる二つの偶シータ標数](../../sections/reflection_triangles_negative.tex) を順に選び、二点を除いた商直線上の一点を添えると、二捩れ点付き楕円四次型の楕円域のうち付随する種数二曲線が滑らかな全圏を得る。
* [直接構成](../../sections/reflection_triangles_web.tex) では二平面の交線上の六点を使う。[二つの三角形からの逆](../../sections/reflection_triangles_diagonal.tex)、[法二の空間による共通の付番](../../sections/reflection_triangles_marking.tex) と [複比の剛性](../../sections/reflection_triangles_six.tex) により、[周期による対応と付番まで一致](../../sections/reflection_triangles_identity.tex) する。

[検算](../../computations/reflection_triangles.py) の `web` は最初の三点と残る三点から四つの二次形式の行列と二組の三頂点を返す。次の例は二つの対角系の確認である。入力の各点は斉次座標を用いる。

```sh
python3 computations/reflection_triangles.py
python3 -m unittest discover -s tests -p 'test_reflection_triangles.py'
PYTHONPATH=computations python3 - <<'PY'
from reflection_triangles import web
forms, a, b = web([(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (5, 1)])
print([list((a.T*m*a).diagonal()) for m in forms])
print([list((b.T*m*b).diagonal()) for m in forms])
PY
```

## Jacobi多様体のKummer曲面、三十一の商と十六の圏

* Picard数17を仮定する。[自由対合と原始埋込み](../../sections/reflection_jacobian_quotients.tex) から [指数二の拡大](../../sections/reflection_jacobian_eight.tex) を取り、[MとE7への射影](../../sections/reflection_jacobian_extension.tex) を追う。[七次元の非零の指標](../../sections/reflection_jacobian_seven.tex) は63、28、36個の三軌道となり、[商曲面](../../sections/reflection_jacobian_count.tex) はそれぞれ15、6、10個となる。
* [曲線上の印](../../sections/reflection_jacobian_marks.tex) はWeierstrass六点の三対分割、ペンタッド、偶シータ標数である。ペンタッドは全ての二点組を一度ずつ含む五つの三対分割であり、六つのペンタッドへの作用は六文字の外部自己同型で与えられる。[十六の圏](../../sections/reflection_jacobian_sixteen.tex) を与えるのは後二者である。三十一の個数についての先行研究候補は大橋氏のJacobi多様体のKummer曲面のEnriques商の研究である。今回一次資料を取得できず、個数も本文で導出した。既知結果との厳密な対照と新規性の判定は未了である。
* 一般のPicard数では、五面体表示を持つ三次曲面について [直交補の階数六の格子](../../sections/reflection_jacobian_hessian.tex) から [二種類の超平面を除く周期領域](../../sections/reflection_jacobian_period.tex) を得る。[抽象K3曲面のみ固定したファイバー](../../sections/reflection_jacobian_transcendental.tex) は有限で、Picard数16で非空なら一つである。

[検算](../../computations/reflection_jacobian_quotients.py) はE7の指標の全軌道、六文字の互換の作用、D6の直交条件、判別形式を扱う。次の例では一つのペンタッドと十五の二点組を一度ずつ使用することを確認する。

```sh
python3 computations/reflection_jacobian_quotients.py
python3 -m unittest discover -s tests -p 'test_reflection_jacobian_quotients.py'
PYTHONPATH=computations python3 - <<'PY'
from reflection_jacobian_quotients import pentads
items, action = pentads()
print(sorted(sorted(m) for m in items[0]))
print(len(frozenset.union(*items[0])), len(items[0] & items[action[0]]))
PY
```

## 六つのペンタッドと判別式5

[五次元格子を含むHessianの周期](../../sections/reflection_pentads_period.tex) を持つ三次曲面は、[滑らかな種数2曲線と許されたペンタッド](../../sections/reflection_pentads_cubic.tex) から構成できる。この部分で周期に直交する所定の直線は一意で、Picard数が高くても曲線と印が圏に戻る。抽象的なKummer被覆を固定する問題全体は [原始埋込み](../../sections/reflection_jacobian_transcendental.tex) を使う。

[二種類の壁](../../sections/reflection_pentads_walls.tex) は積偏極と [判別式5の実乗法](../../sections/reflection_pentads_abelian.tex) である。実乗法の各作用は二捩れを四元体上の二次元空間にし、その [五本の直線](../../sections/reflection_pentads_field.tex) が一つのペンタッドを除く。[二つの作用](../../sections/reflection_pentads_pairs.tex) は行列環か不定値四元数体を生成する。同時除外の格子による上界は四つで、以下の平面幾何から三つまで下がる。

[検算](../../computations/reflection_pentads.py) では各候補の交代形式から五直線を取り、ペンタッドの二つの作り方を全ての印で照合する。次の例の五つの二平面は零以外で交わらない。計算は共通の周期を仮定しない。

```sh
python3 computations/reflection_pentads.py
python3 -m unittest discover -s tests -p 'test_reflection_pentads.py'
PYTHONPATH=computations python3 - <<'PY'
from reflection_pentads import lines
groups = lines((1, 1, 0, 0))
print(sorted(groups))
print(len(set.union(*groups.values())))
PY
```

## 六点からの判定とHumbertの五角形

種数2曲線の六つの分岐点から [二重平面](../../sections/reflection_humbert_plane.tex) を作る。一つのペンタッドに対応する [十二の五角形](../../sections/reflection_humbert_cycles.tex) のどれでも、頂点を通る二次曲線が残る一本に接すれば [その印を除く](../../sections/reflection_humbert_conics.tex)。この条件は [Segre三次の六座標](../../sections/reflection_humbert_brackets.tex) による [四次式](../../sections/reflection_humbert_quartic.tex) で判定できる。

二つの印を除くとき、座標が一致すれば [分裂する四元数環](../../sections/reflection_humbert_split.tex) と [同型な二楕円商](../../sections/reflection_humbert_elliptic.tex) を得る。[全ての対と三重の除外](../../sections/reflection_humbert_pairs.tex) は二本の母数曲線で決まり、除外は最大三つで該当するのは二曲線。固定した種数2曲線からの [圏の個数](../../sections/reflection_humbert_counts.tex) は 1、3、4、5、6 のみである。これは十本の直線を持つ圏のうち上記の周期条件に属し、指定した曲線が戻る部分で数えている。

[検算](../../computations/reflection_humbert.py) では二次曲線の接触判定と四次式の一致を三変数で、二楕円商の公式を一変数で確かめる。最後の例は二つずつ符号が逆の六点で、分裂する二作用により二つの印が除かれる。

```sh
python3 computations/reflection_humbert.py
python3 -m unittest discover -s tests -p 'test_reflection_humbert.py'
PYTHONPATH=computations python3 - <<'PY'
from reflection_humbert import coordinates, wall
import sympy as sp
xs = coordinates([(q*sp.sqrt(t), 1)
                  for t in (3, -sp.Rational(1, 2), sp.Rational(2, 3))
                  for q in (1, -1)])
omitted = [i for i, x in enumerate(xs) if sp.expand(wall(xs, x)) == 0]
print(omitted, sp.expand(sum(x*x for x in xs)/xs[omitted[0]]**2))
PY
```

## 反転の行列式四次、二次同種写像と線織面

[四次曲面の全条件](../../sections/reflection_quartic_image.tex)から
[三重点のない場合](../../sections/reflection_discriminant.tex)、
[例外鎖を使う復元](../../sections/reflection_even_set.tex)、
[三重点からの射影](../../sections/reflection_triple_point.tex)に進む。
平面と滑らかな三次曲線の錐の組では非自明二捩れも使う。下の `cubic_cone`
では三つの値を入れても行列式は同じである。
[純平方との交叉](../../sections/reflection_two_cones.tex)では二次錐の例を
`cones(a,b,c,d)` で作れる。二錐が横断的なら `two_cones` は
[線織面の二つの底曲線](../../sections/reflection_ruled_limit.tex)を与える複比と
二つの j 不変量を返す。五つの輪では b に零を入れる。

```sh
python3 computations/verify_reflection_discriminant.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_discriminant import cones, two_cones, cubic_cone
print(two_cones(1,1,1,1))
print(cones(1,0,1,1).det().factor())
for m in (0,1,3):
    Q = cubic_cone(3,m)
    print(m,Q.det().factor(),Q[1:,1:].adjugate()[0,0].factor())
PY
```

## 余次元一までの圏を移動の指定なしに比較する

[捩れなし対象の一意な持上げ](../../sections/divisor_line.tex) から [全十七成分に存在する直線](../../sections/divisor_line_exists.tex) を得る。
階数二の任意の関係で成立し、二位置の直線の類で [商の順序付き群](../../sections/divisor_line_order.tex) が決まる。

[次元零の両側の双対](../../sections/divisor_dual.tex) を三次に集中させる。
[点だけを除いた第一拡大](../../sections/divisor_dual_ext.tex) は標的が標準対象間の核なら有限次元である。

階数二の関係の軌跡にある任意の整射影曲線を使う。
[負次数の束の切断](../../sections/divisor_span.tex) から共通の余次元二のイデアルを排除し、[対応する第一拡大が無限次元を張る](../../sections/divisor_span_infinite.tex) ことを示す。

[移した列の余核の一次係数](../../sections/divisor_defect.tex) は負にならず、零なら点を除く商での有限性に反する。
そのため階数一の核の [二次の数値は添字によらず一定](../../sections/divisor_defect_constant.tex) となり、一次係数は一に等しい。

階数一で標準対象の有限和の間の核を取る。
[モナド両端の項数](../../sections/divisor_monad.tex) と [次数の分離](../../sections/divisor_monad_gap.tex) によって、[次数と二次の数値だけで全項を抑える](../../sections/divisor_monad_bounded.tex)。

[高次消滅と生成の一様性](../../sections/divisor_class.tex) を使えば、標準列の像が四移動で揃うことを仮定せず [射の次元を比較](../../sections/divisor_class_growth.tex) できる。
[余次元一の心だけで全十七成分を復元](../../sections/divisor_class_equivalence.tex) する。アーベル圏同値の間の自然同型も一意に持ち上がる。

さらに [二段の非負準同型](../../sections/divisor_open.tex) により、除かれた部分が次元一以下かどうかを判定できる。
[どの曲線や点を除いても同値は一意に延長](../../sections/divisor_open_extend.tex) し、除いた部分も対応させる。

[左右の反変同値](../../sections/divisor_perverse.tex) は余次元一の三角商に降りる。
各コホモロジーの [捩れなし部分と有限長部分](../../sections/divisor_perverse_edge.tex) が双対の二つの次数に分かれる。

[サイクルの特殊化で失う次元](../../sections/divisor_edge.tex) を線型で抑える。
商で逆にした射を含む族も [捩れなし部分への作用](../../sections/divisor_edge_regular.tex) は正則に変わる。動く複体の一様消滅を仮定しない。

[直線の三角の移送](../../sections/divisor_triangle.tex) では有限個の矢に共通の分母を取り、連結射の像が有限長であることを証明する。
[各コホモロジーの一般階数](../../sections/divisor_triangle_linear.tex) は一定であり、[格子には二つの符号](../../sections/divisor_triangle_lattice.tex) だけが添字移動のほかに残る。

[一般点に残る単純対象の自己射](../../sections/divisor_generic.tex) と [任意個の直和への全射](../../sections/divisor_generic_exact.tex) を比較する。
これにより [余次元一の三角商から一般点の斜体](../../sections/divisor_generic_recover.tex) が復元され、全対象の一般階数が一つのシフトで揃う。

二つの標準列の間の射で一般点に残る部分は、[両方向で線型の誤差](../../sections/divisor_mixed.tex) により制御される。
[二つの二次係数](../../sections/divisor_mixed_degree.tex) から移送後の捩れなし商の次数が戻る。

一般点で揃えた後の [最高次数と逆の最低次数の随伴](../../sections/divisor_extremal.tex) を取る。
ずれがあるなら [単純対象の組](../../sections/divisor_extremal_pairs.tex) があり、[双対側でも](../../sections/divisor_extremal_dual.tex) 各位置に現れる組は有限個である。

片方の圏で捩れなし対象から有限長対象への正次数が左右で消えれば、[複体の分解](../../sections/divisor_split.tex) から [無標識の三角商による分類](../../sections/divisor_split_equivalence.tex) を得る。

[分母を固定した一次の上界](../../sections/divisor_growth.tex) と [単純対象の自己射の増大](../../sections/divisor_growth_simple.tex) を比較すると、三角商内の消滅を直接検査できる。

一方に中心上有限な折り畳みがあれば [中心から二次の下界](../../sections/divisor_finite.tex) が出る。
[三角商による復元](../../sections/divisor_finite_class.tex) はWalsh全域と七次の異なる二中心で、他の全成分を比較相手に使える。

[全ての斉次経路元を逆にした環](../../sections/divisor_fraction.tex) では [四次のHochschild類](../../sections/divisor_fraction_cycle.tex) が非零である。巡回回転と四頂点の交代符号を用いる。

[斜Laurent環のHochschild類の消滅](../../sections/divisor_central.tex) と比較すると [四移動は斜体の中心を固定](../../sections/divisor_central_fix.tex) する。
[中心の超越次数は高々三](../../sections/divisor_central_size.tex) であり、三なら独立な三元の生成体上で斜体は有限次元である。

独立な二つの中心関数があれば [経路の中心上の次元は高々一次](../../sections/divisor_linear.tex) である。
[左右乗法](../../sections/divisor_linear_rank.tex) と [部分空間の境界の評価](../../sections/divisor_linear_transcendence.tex) により全ての元が中心上代数的となる。

代数性から先は [直交冪等元の一様上界](../../sections/divisor_orthogonal.tex) を使う。
[独立な二つの中心関数による有限性](../../sections/divisor_orthogonal_finite.tex) は任意の点で成り立つ。

[一般点の中心の超越次数は 0、1、3](../../sections/divisor_pi.tex) に限る。
3 は標準折り畳みの PI 性とも、何らかの周期での中心上の有限性とも同値である。
[独立な二つの中心関数がある圏では三角商だけで分類](../../sections/divisor_pi_recover.tex) できる。

### PI点の射影中心と一つのBrauer類

[偏極を指定しない対](../../sections/divisor_model.tex) は無標識の圏から定まる。
[零番隅の整環](../../sections/divisor_model_order.tex) を用いると、[次元と階数](../../sections/divisor_model_support.tex) は射影中心上の通常の意味を持つ。

各素因子で [格子の射影性](../../sections/divisor_local.tex) と [全階数での自由性](../../sections/divisor_local_free.tex) を示す。
[極大整環の共役](../../sections/divisor_local_maximal.tex) はこの自由性から直接従う。

関数体の類から [素因子で極大な整環](../../sections/divisor_brauer.tex) を選び、
[余次元一の心を逆構成](../../sections/divisor_brauer_morita.tex) する。
[全PI点の分類定理](../../sections/divisor_brauer_class.tex) は偏極なしの射影中心と一つの一般点のBrauer類だけを使う。対の同型も持ち上がる。

[階数一格子の自己射層](../../sections/divisor_optimal.tex) を比べ、
[任意の豊富な直線束での極値](../../sections/divisor_optimal_bound.tex) を取る。
[逆構成](../../sections/divisor_optimal_recover.tex) は Hilbert 多項式の一次係数が最大の極大整環を一つ選び、その連接右加群圏を取るだけである。

任意の整環表示でも [単純対象の拡大による閉点](../../sections/divisor_space.tex)、[台と構造層](../../sections/divisor_space_sheaf.tex)、[一般点の類](../../sections/divisor_space_class.tex) が戻る。

対を実現する条件を [階数一格子と四項の強例外列](../../sections/divisor_helix.tex) で指定する。
[二つの周期](../../sections/divisor_helix_step.tex) と [三次の増大](../../sections/divisor_helix_cubic.tex) から解消の重複度が 1、4、6、4、1 になる。

[前向きの消滅](../../sections/divisor_realize.tex) を用いて [左右の全次数の解消](../../sections/divisor_realize_as.tex) が得られる。
[対の実現判定と自然な一対一対応](../../sections/divisor_realize_pair.tex) では、証人となる格子も偏極も同型関係に含めない。

[極値格子の二次係数](../../sections/divisor_intrinsic.tex) には各位置にちょうど一つの格子しかない。
[内在的な判定](../../sections/divisor_intrinsic_test.tex) では極値で決まる格子に対して一周期の四項を調べる。

[Weil 因子の整数移動](../../sections/divisor_picard.tex) によって
[因子類群の捩れの位数](../../sections/divisor_picard_size.tex) は斜体の中心上の次元以下となる。
[Picard 群は無限巡回](../../sections/divisor_picard_line.tex) である。

各素因子で [両側分数イデアル](../../sections/divisor_ramify.tex) は根基の冪に限る。
[分岐指数と跡双対](../../sections/divisor_ramify_trace.tex) から [指数で分母を許す因子の整数移動](../../sections/divisor_ramify_degree.tex) が得られる。

[二位置での跡の符号](../../sections/divisor_serre.tex) を比較し、全AS点で [心の自然変換環が標準四周期の中心](../../sections/divisor_serre_center.tex) であることを示す。四周期性も結論である。

[Serre関手を与える両側格子](../../sections/divisor_log.tex) を跡双対で計算する。
[分岐付き反標準体積](../../sections/divisor_log_volume.tex) は斜体の次数を `s` として `64/s²` であり、[分岐付き反標準環](../../sections/divisor_log_ring.tex) は標準四周期の中心に一致する。

分数環で [行列の跡を微分形式に移し](../../sections/divisor_form.tex)、[重み一の体積形式](../../sections/divisor_form_trace.tex) を得る。
[錐上に中心を持つ全ての因子的付値で極がない](../../sections/divisor_form_regular.tex) ことは、整環で保たれる格子から分かる。

[有理因子に対応する錐の付値](../../sections/divisor_klt.tex) を計算すると
[全PI点の射影中心と分岐は対数Fano対](../../sections/divisor_klt_pair.tex) であり、
[反標準錐は標準特異点](../../sections/divisor_klt_cone.tex) を持つ。

中心を保つ自己同値は [両側格子](../../sections/divisor_kernel.tex) で表せる。
[分岐の根基の全ての冪が大域的に可逆](../../sections/divisor_kernel_invertible.tex) となる点に余次元一の復元を使う。
[自己同値群の完全列](../../sections/divisor_kernel_exact.tex) の核は分岐指数を分母に許す因子類群である。

[中心と整数移動をともに指定](../../sections/divisor_torsion.tex) したときの核は
[分岐付き因子類群の捩れ](../../sections/divisor_torsion_size.tex) である。
その位数が一般点の斜体の次元に達すると
[交換子の形式が完全で整環は階数一の固有層の直和](../../sections/divisor_torsion_form.tex) となる。

[最大アーベル被覆](../../sections/divisor_cover.tex) は各素因子で分岐指数が整環の指数を割る被覆を全て支配する。
[残る分岐を付けた被覆の対数反標準体積](../../sections/divisor_cover_volume.tex) は64以下であり、
捩れの位数が斜体の次元に達する場合に等号となる。

被覆上では [指標ごとに整環の両側格子を加える](../../sections/divisor_descent.tex)。
[同変層からの復元](../../sections/divisor_descent_equivalence.tex) は分岐上の固定点も含む。
[大域切断の行列環](../../sections/divisor_descent_global.tex) は根基の位数と捩れの位数の積が斜体の次元を割ることを示す。

体積の等号では [被覆上の整環が行列環](../../sections/divisor_equal.tex) になる。
[標準対象の局所自由性](../../sections/divisor_equal_bundle.tex) を拡大の消滅から得て、
[直線束と完全な交換子の射影表現](../../sections/divisor_equal_line.tex) に分離する。

[被覆上の偏極](../../sections/divisor_projective.tex) は標準対象のHilbert多項式が決める。
[対数反標準体積64なら被覆は射影三空間](../../sections/divisor_projective_space.tex) で、全分岐指数を実現する。
[射影作用と交代形式](../../sections/divisor_projective_data.tex) から圏と標準列が戻る。

逆に、射影三空間への忠実なアーベル群作用と全移動で完全な交代形式を使う。
[部分層のHilbert多項式から一般点の指数](../../sections/divisor_action.tex) を決め、
[連続四項](../../sections/divisor_action_helix.tex) と [全次数の実現](../../sections/divisor_action_realize.tex) を得る。

[両側格子の積で元の射影作用を回復](../../sections/divisor_recover.tex) する。
[全17成分のうち体積64のPI点と射影作用の一対一対応](../../sections/divisor_recover_class.tex) では
起点の変更に伴う交代形式の平行移動だけを忘れる。
[全てのアーベル圏同値](../../sections/divisor_recover_functor.tex) も射影同型、直線束、作用素の倍率で書ける。

[四次元の射影表現](../../sections/divisor_alternate.tex) を分類すると
[対角作用は全ての量子多項式のPI点](../../sections/divisor_alternate_quantum.tex) であり、
[唯一の非対角型は30節点四次三様体型の井草四次](../../sections/divisor_alternate_class.tex) となる。

[四境界の次数と対数形式の極](../../sections/divisor_toric.tex) から
[射影三空間の対角被覆](../../sections/divisor_toric_quotient.tex) が戻る。
[全PI点での量子型の判定](../../sections/divisor_toric_class.tex) は射影中心がトーリックで分岐がその作用で不変なことである。
トーラスを開集合として与える場合は境界の分岐付き次数で判定できる。

圏とBrauer類を与えずに、トーリックな対がPI点から来るかを
[境界の四つの付値と一つの格子](../../sections/divisor_lattice.tex) で判定する。
[対の全自己同型](../../sections/divisor_lattice_group.tex) が指標群に誘導する作用は重みの多重集合から分かる。

[中心と分岐を固定した場合の全類](../../sections/divisor_fiber.tex) は完全な交代形式を重みの対称性で割ったものとなる。
[四つの分岐指数](../../sections/divisor_fiber_inertia.tex) は一つの関係ベクトルで決まる。
[素数ごとの例](../../sections/divisor_fiber_example.tex) では素因子の分岐なしに同じ中心の上で導来同値類が任意に多くなる。

[被覆上の標準対象の拡大](../../sections/divisor_blocks.tex) は各項で指標を全て集める。
体積を64/dと書くと [各項は d の平方因子に応じて分かれる](../../sections/divisor_blocks_volume.tex)。
[四組の充満強例外列から被覆での指数が戻り](../../sections/divisor_blocks_exceptional.tex)、d が平方因子を持たなければ一般点が分裂する。

[根基の被覆上での冪](../../sections/divisor_residue.tex) と
[被約跡と体の跡の比較](../../sections/divisor_residue_trace.tex) により、残る分岐が被覆上の整環の跡双対を決める。
[各標準対象の自己射](../../sections/divisor_residue_end.tex) にも同じ長さの式がある。

一般点で分裂した被覆上の整環は [等間隔な格子列の安定化環](../../sections/divisor_chain.tex) となる。
[単純な行格子の整数位置](../../sections/divisor_chain_rows.tex) で射が書ける。
体積の比が平方因子を持たない場合、[残る分母がこの比を割る](../../sections/divisor_chain_degree.tex)。

[一般点が単純な反射的格子](../../sections/divisor_row.tex) を分岐付き因子で表す。
体積の比が平方因子を持たないとき、[各例外列の全ての射](../../sections/divisor_row_paths.tex) は線型系の切断、
積は通常の積になる。[四組後の移動は被覆の分岐付き反標準類](../../sections/divisor_row_serre.tex) である。

[誘導した格子の自己射](../../sections/divisor_orbit.tex) が
[軌道の大きさの下限と等号時の階数一](../../sections/divisor_orbit_minimum.tex) を与える。
[最小軌道の中の標準列](../../sections/divisor_orbit_optimal.tex) は被覆上の因子のHilbert多項式から決まる。

[四組の差が被覆上の分岐付き因子類群を生成](../../sections/divisor_invariant.tex) し、
[不変な捩れの平行移動](../../sections/divisor_invariant_translate.tex) が各組で自由に作用する。
[体積32では各組の差が全て同じ二捩れか、全て無限位数](../../sections/divisor_invariant_two.tex) である。

不変な捩れが各組に推移的に作用すると、[二段目の被覆で全分岐を解消](../../sections/divisor_tower.tex) できる。
[各組の切断が一つの線型系にまとまり](../../sections/divisor_tower_paths.tex)、
[二段目は射影三空間](../../sections/divisor_tower_space.tex) となる。合成被覆では非可換な群も許す。

任意の有限Galois被覆で全ての分岐指数を実現すれば、
[根基を用いた整環の拡大](../../sections/divisor_saturate.tex) は
[余次元一でAzumaya](../../sections/divisor_saturate_azumaya.tex) となる。
[射影三空間なら分裂束と群作用の倍率を得る](../../sections/divisor_saturate_split.tex)。

射影三空間の有限群商として分岐まで実現すれば
[全ての移動で倍率が非退化](../../sections/divisor_finitegroup.tex) であり、
[逆構成](../../sections/divisor_finitegroup_realize.tex) も成立する。
[慣性群と分岐の対応](../../sections/divisor_finitegroup_inertia.tex) は全頂点の整環の延長を決める。

[全ての有限Galois被覆の中での最大性](../../sections/divisor_uniform.tex) から射影三空間の被覆が戻る。
[非可換群も含む自然な一対一対応](../../sections/divisor_uniform_class.tex) のデータは射影作用と倍率の剰余類であり、
[個々のアーベル圏同値の差](../../sections/divisor_uniform_functor.tex) は一次元指標である。

体積32で射影三空間の有限群商なら、[非退化な倍率が指数二の可換部分群を選ぶ](../../sections/divisor_commutator.tex)。
[中心対合の固定部分は二本の交わらない直線](../../sections/divisor_commutator_plane.tex) である。
[群の位数が16を超えれば一次式の作用が線型化し最小周期は一](../../sections/divisor_commutator_dichotomy.tex) になる。

[指数二の拡大への倍率の延長](../../sections/divisor_indextwo.tex) は一つの指標で判定できる。
[二指標と誘導表現による構成](../../sections/divisor_indextwo_action.tex) から
[任意の四の倍数で二平面に分岐する無限族](../../sections/divisor_indextwo_family.tex) を得る。

[六直線の母数を読む六関係](../../sections/divisor_mixedcover.tex) を不変部分で構成すると、
[四乗の位数が偶数の全点](../../sections/divisor_mixedcover_even.tex) はこの無限族に一致する。

[二交点の位数16の群](../../sections/divisor_mixedcover_odd.tex) から奇数位数の場合も作れる。
従って [調和六直線型の全PI点](../../sections/divisor_mixedcover_all.tex) がこの体積を持つ。

線型化できるとき、作用は [四の倍数の半直積](../../sections/divisor_twolinear.tex) と
[位数16の二つ](../../sections/divisor_twolinear_small.tex) およびその
[奇数部分との直積](../../sections/divisor_twolinear_product.tex) に限る。

[半直積の倍率](../../sections/divisor_sixlines.tex) と
[二交点の倍率](../../sections/divisor_sixlines_small.tex) を決めると、
[分岐付き中心だけで調和六直線型への所属が判定できる](../../sections/divisor_sixlines_class.tex)。
[同じ対の上の圏の個数](../../sections/divisor_sixlines_count.tex) は上に有界ではない。

中心は [偶数位数では二平面と四元群](../../sections/divisor_bellbase.tex)、
[奇数位数では三成分と対合または四成分と重み付き射影空間](../../sections/divisor_bellbase_odd.tex)
で記述できる。

この成分内では [通常の反標準体積だけで射影中心と分岐付き中心の同型類が戻る](../../sections/divisor_bellvolume.tex)。
各自己同型が分岐を保つとは限らない。

[位数16で許される二群と非退化な倍率](../../sections/divisor_exception.tex) を決めると、
[一次式の作用が線型化できない商は一つ](../../sections/divisor_exception_unique.tex) となる。
分岐因子は零で、圏の最小周期は一である。

[射影表現による一辺の六関係](../../sections/divisor_noflip.tex) は
[楕円八次被覆型と30節点四次三様体型の共通閉軌道](../../sections/divisor_noflip_member.tex) のものである。
[反標準環と二重被覆](../../sections/divisor_noflip_ring.tex) を求めた。
[体積32で射影三空間被覆を持つ圏](../../sections/divisor_noflip_result.tex) は
この一類と調和六直線型のPI点で尽きる。

楕円八次被覆型と30節点四次三様体型のこの交点で反標準切断を動かすと
[二組の接触と八横断点](../../sections/divisor_ruling.tex) があり、
[二本の四角形と八本の二角形を持つ楕円K3曲面](../../sections/divisor_ruling_kthree.tex)
を得る。[四次偏極に直交する根](../../sections/divisor_ruling_sections.tex) は
`2A3+10A1` である。

[高さ一の原始切断と全二捩れ](../../sections/divisor_height.tex) から
[判別式の絶対値256の原始格子](../../sections/divisor_height_lattice.tex) を得る。
[三次元の周期像](../../sections/divisor_height_period.tex) により、非常に一般の切断でこれがPicard格子となる。

[交点を二で割っても偶格子になる](../../sections/divisor_half.tex)。
[この格子の判別群の非零等方元](../../sections/divisor_half_discriminant.tex) は二つである。

[二つの真の偶拡大](../../sections/divisor_neighbors.tex) は主偏極の原始格子型である。
[Picard数十七の切断はKummer曲面ではない](../../sections/divisor_neighbors_kummer.tex)。

[二つの拡大の種数二曲線はRichelot同種写像で結ばれる](../../sections/divisor_richelot.tex)。
[このPicard格子型の抽象K3曲面と二曲線の順序のない組](../../sections/divisor_richelot_inverse.tex) が自然に一対一に対応する。

[四面体型の判別曲面で得た格子型との関係](../../sections/divisor_richelot_incidence.tex) は
Richelot辺の包含と同値で、[両方のファイバーは三類と八類](../../sections/divisor_richelot_incidence_count.tex) である。

[Picard格子からの楕円鉛筆と六切断](../../sections/divisor_return.tex) を移送し、
[無限遠からHirzebruch曲面へ写す](../../sections/divisor_return_system.tex) と、
[全てのRichelot辺が実際の反標準切断として実現する](../../sections/divisor_return_graphs.tex)。

[中心の全自己同型を圏に持ち上げる](../../sections/divisor_extend.tex) ことができる。
[偏極同型は中心に一意に延びる](../../sections/divisor_extend_hyperplane.tex) ため、
[切断の軌道、偏極、六切断の配置](../../sections/divisor_extend_class.tex) が互いに戻る。

[判別形式の直交群と三点集合](../../sections/divisor_three.tex) への作用と
[豊富錐と自己同型の像](../../sections/divisor_three_cone.tex) を決める。

[二角形の二成分の半和](../../sections/divisor_threecuts.tex) は三点のうち一つを選び、
[配置の安定群](../../sections/divisor_threecuts_stabilizer.tex) がその一点の安定群になる。
従って [各Richelot辺が与える切断は三軌道](../../sections/divisor_threecuts_degree.tex) である。

[三点は核の三つの非零元](../../sections/divisor_pairmark.tex) となる。
[圏の反標準切断を二曲線と一つのWeierstrass点対で分類](../../sections/divisor_pairmark_category.tex) できる。

四面体型で得た格子型の [四曲面は四分裂](../../sections/divisor_pairlift.tex) に対応する。
[印の二点を交換して組にする](../../sections/divisor_pairlift_mark.tex) と、
[二曲面からも元の切断を復元できる](../../sections/divisor_pairlift_inverse.tex)。

反標準切断の [十二点での安定群](../../sections/divisor_symaction.tex) と
[滑らかな四次K3による被覆](../../sections/divisor_symaction_cover.tex) も求まる。

[二次の有限係数のリンクでの制限](../../sections/divisor_link.tex) と
[被覆群の持上げの符号](../../sections/divisor_link_table.tex) により
切断のBrauer類が解消上で二で消えることが分かる。

[超越格子の元を法二で例外鎖に移す](../../sections/divisor_twist.tex) と、
[非零Brauer類は抽象K3曲面だけで決まる](../../sections/divisor_twist_formula.tex)。
[この類を残しても三つの切断軌道は合流する](../../sections/divisor_twist_forget.tex)。

[捻った核の判別群からもとの超越格子を復元](../../sections/divisor_ker.tex) できる。
[量子側の格子との指数は二](../../sections/divisor_ker_incidence.tex) となり、
[捻った切断の積分変換による同値](../../sections/divisor_ker_transform.tex) もRichelot辺を区別する。

[有限列の畳込み](../../sections/divisor_kernelproof.tex) と
[一様な振幅](../../sections/divisor_kernelproof_bound.tex) を用い、
[零次元の層の像を保つ核](../../sections/divisor_kernelproof_point.tex) を作る。

[非分裂拡大での点の検査](../../sections/divisor_pointtest.tex) により
[積分変換による同値の存在](../../sections/divisor_pointtest_equivalence.tex) を示す。
[捻ったアーベル圏も三角圏も印を忘れた辺をちょうど区別する](../../sections/divisor_pointtest_richelot.tex)。

[二次サイクルの指数の上界](../../sections/divisor_transfer.tex) と
[印を検出する倍率](../../sections/divisor_transfer_mark.tex) により
[被覆からの像と二種類の核](../../sections/divisor_transfer_image.tex) を決定する。

[不変部分の整数構造](../../sections/divisor_above.tex) から
[四次被覆の超越周期](../../sections/divisor_above_unimodular.tex) を求める。
[同じ解消に対応する三被覆は抽象曲面として相異なる](../../sections/divisor_above_distinct.tex)。

[分裂二次空間の九点](../../sections/divisor_grid.tex) から
[拡大と印](../../sections/divisor_grid_extension.tex) を復元すると、
[一つの抽象四次被覆には九つの切断軌道が対応する](../../sections/divisor_grid_nine.tex)。

[六つの主偏極原始格子](../../sections/divisor_sixcurves.tex) は
[六曲線の完全二部グラフ](../../sections/divisor_sixcurves_graph.tex) を与える。
[片側の二曲線から被覆と九軌道を復元](../../sections/divisor_sixcurves_recover.tex) できる。

[長さ二の道と二つの商群](../../sections/divisor_common.tex) から
[共通隣接頂点は一つか三つ](../../sections/divisor_common_count.tex) と分かる。
[四辺の閉路の拡張が一意](../../sections/divisor_common_unique.tex) なので完全二部グラフから必ず被覆が戻る。

[各頂点で三辺が共有する点対](../../sections/divisor_pointpair.tex) は
[切断の印そのもの](../../sections/divisor_pointpair_mark.tex) である。
[完全二部グラフとその中の一辺で切断を分類](../../sections/divisor_pointpair_incidence.tex) する。

[印でRichelot同種写像を二段に分ける](../../sections/divisor_twoform.tex) と
[型 (1,2) の偏極曲面と双対の各三つの商](../../sections/divisor_twoform_quotients.tex) が六頂点を与える。
[双対化を除くと抽象四次被覆が戻る](../../sections/divisor_twoform_sides.tex)。

[四次被覆の格子の偶部分](../../sections/divisor_evenpart.tex) が偏極曲面の超越格子である。
[抽象Kummer曲面も同じ双対の組を区別する](../../sections/divisor_evenpart_kummer.tex)。

[二組の三点と二つの偏極核](../../sections/divisor_spin.tex) によって
[種数二曲線と順序付きの二つの偶シータ標数](../../sections/divisor_spin_two.tex) が切断を決める。
[第一の標数は反転の二三角形の圏を与える](../../sections/divisor_spin_triangles.tex)。

[二捩れ点付き楕円四次型の楕円域からのファイバー](../../sections/divisor_negativeline.tex) は二点を除く射影直線である。
[二つの標数の交換と商直線の二点](../../sections/divisor_negativeline_swap.tex) もこの表示で読める。

[負の二点と周期から七次の貼合せを検査](../../sections/divisor_septic.tex) する。
[七次の二節点の圏から切断への写像](../../sections/divisor_septic_inverse.tex) は高々四対一であり、
[一般の四次被覆には三十六類](../../sections/divisor_septic_degree.tex) が対応する。

[十分一般の一つの種数二曲線](../../sections/divisor_branched.tex) に
[十の抽象四次被覆と三百六十の七次の圏](../../sections/divisor_branched_count.tex) を得る。
[印を動かす群](../../sections/divisor_branched_action.tex) は六文字対称群である。

[二点の規格化](../../sections/divisor_binomial.tex) による
[百八十の既約分岐因子](../../sections/divisor_binomial_orbit.tex) が
[四十五の四辺形](../../sections/divisor_binomial_cycle.tex) を作る。
[整数と有理式による再現](../../computations/verify_septic_six.py)。

[四つの貼合せの積](../../sections/divisor_fourproduct.tex) は
[種数二曲線の二捩れ](../../sections/divisor_fourproduct_cuts.tex) を表す。
[独立な交換は百三十九](../../sections/divisor_fourproduct_rank.tex) である。

[六根の微分の平方根](../../sections/divisor_signs.tex) で
[積の符号](../../sections/divisor_signs_choice.tex) をそろえると
[三百六十類のモノドロミー全体](../../sections/divisor_signs_group.tex) が決まる。

[六文字の置換の持上げは非分裂](../../sections/divisor_heisenberg.tex) である。
[二次外積と符号の交換子](../../sections/divisor_heisenberg_exterior.tex) から
[二倍のシータ系の平行移動群の正規化群](../../sections/divisor_heisenberg_theta.tex) が商として得られる。

[六接線で分岐する対角型K3](../../sections/divisor_kuquad.tex) には
[三十二本の直線](../../sections/divisor_kuquad_lines.tex) があり、
[そのモノドロミー](../../sections/divisor_kuquad_action.tex) が上の商に一致する。

[二倍写像での平方根](../../sections/divisor_kujac.tex) から
[Kummer曲面と同定](../../sections/divisor_kujac_isom.tex) し、
[十六の例外曲線と十六のシータ曲線](../../sections/divisor_kujac_tropes.tex) を得る。

[三点の符号を替える自由対合](../../sections/divisor_switch.tex) で
[十六の差により反不変側の根を構成](../../sections/divisor_switch_roots.tex) し、
[位数四の貼合せを復元](../../sections/divisor_switch_glue.tex) する。

[符号と二捩れの同一視](../../sections/divisor_switchmark.tex) の下、
[一行の指示関数](../../sections/divisor_switchmark_row.tex) で元の三点分割が戻り、
[十の二三角形の商を一つの対角模型で実現](../../sections/divisor_switchmark_quotient.tex) できる。

[網の判別六直線から対角化](../../sections/divisor_recnet.tex) して
[符号商とのGale双対](../../sections/divisor_recnet_gale.tex) を得る。
[一本の直線の存在](../../sections/divisor_recnet_line.tex) は六接線条件と同値である。

[十の自由対合と十五の積](../../sections/divisor_signpair.tex) を区別する。
[対合付き偏極から楕円八次被覆型と二捩れ点付き楕円四次型の圏](../../sections/divisor_signpair_abelian.tex) が戻り、
[二つの対合から切断の軌道](../../sections/divisor_signpair_cut.tex) も戻る。

## 導来同値の一方をWalshまたは反転の反対階数6に固定する

[反射的延長](../../sections/derived_reflexive.tex)の仮定は一方の表示だけに課す。標準対象の像の射の層が次数零に集中し、余次元2以下で剰余体上の単純が一種類なら、共通シフトを除いて局所射影加群となる。有限点を越えた反射的延長について第一拡大の有限性と自己Euler数を確認し、モナドから標準列を得る。Walshでは[独立稿](../../papers/walsh-equivalences.tex)の代数層を使う。相手は十七成分の任意のAS点でよい。

反対階数6では[偶Clifford代数と特異曲線](../../sections/derived_clifford.tex)で剰余体条件を証明する。曲線が三重点を通れば因子の入替えの被覆はそこで分岐し、通らなければ楕円曲線の連結なエタール二重被覆となる。[反標準環と四元数代数](../../sections/derived_quaternion.tex)では、被覆三次元多様体の同型の持上げまで扱う。錐と平面の例外での二捩れが、吹上げの例外因子での一般Brauer類の留数に現れる。個々の導来同値の有限点での挙動を分類する主張は含まない。

```sh
python3 computations/verify_derived_clifford.py
python3 -m unittest discover -s tests -p test_derived_clifford.py
PYTHONPATH=computations python3 - <<'PY'
from derived_clifford import residue_on_cubic, linear_syzygies, X
for a in (0, 1, 3):
    r = residue_on_cubic(3, a)
    assert r == X-a
    print(a, r)
n, pivots = linear_syzygies({(0, 0): 1, (4, 4): 1, (7, 7): 1, (9, 9): 1})
assert n == 64 and pivots == tuple(range(20))
print(n, len(pivots))
PY
```

最後の例は平面三次の切断と、一次関係の縮約の二つの独立した計算。後者では二次Veroneseの十座標を辞書式順序に並べ、次数四の式をその二次式で表す。入力できる四次式は対称表示を持つものに限らない。これらの検算は局所双対性、非分裂性の一般証明や導来同値の判定を代行しない。

## 全成分に共通する射影三空間の安定束

二つの射の合成を固定し、後の射を動かす。零因子がないため、像の余核は射影三空間上で階数六のSteiner束になる。[第三外冪の切断](../../sections/steiner_prolongation.tex)は反転の反対階数六を検出する。[安定性](../../sections/steiner_stability.tex)はここだけ傾き半安定で、二因子の非分裂拡大としてGieseker安定になる。他はすべて傾き安定である。[束のモジュライ](../../sections/steiner_moduli.tex)で底を固定すると、45次元の中の余次元21の滑らかな軌跡がこの例外となる。

[隣接する束](../../sections/steiner_incidence.tex)の双対のテンソル積を一つ負に捻った第二コホモロジーが四次元になれば、第四位置が戻る。四辺有限では新しい入力から始める場合だけ全次数検査を併用する。[対合のグラフ](../../sections/steiner_involution.tex)として現れる十七成分には同じ反転判定と可換判定が使える。起点の移動は対合を二つ合成した操作で、圏の全同値を決めるにはその整数移動量も保つ。

```sh
python3 computations/verify_steiner_bundles.py
python3 -m unittest discover -s tests -p test_steiner_bundles.py
PYTHONPATH=computations python3 - <<'PY'
from steiner_bundles import quantum, second_powers, incidence, normal_rank
system = quantum(1)
print(incidence(system, system), second_powers(system))
system[-1][3, 2] = 2
print(incidence(system, [m.T for m in system]), second_powers(system))
print(second_powers(quantum(-1)), normal_rank(quantum(-1)))
PY
```

上の第二行は六つの交換関係のうち一組だけを変えた例である。第二対称冪のコホモロジーの次元は可換で4、非可換では高々2であり、この例で2を取る。最後の階数は第三外冪の退化条件を微分し、80次元から100次元への写像の余核で測った値である。

## K3と種数十一の曲線で任意の二つの圏を比較する

[積の一般切断](../../sections/product_k3.tex)では、射の空間の積に基点のない十切断を得る。四つを選べば二つの四次偏極を持つK3、五つを選べば次数十の互いに残余な二束を持つ種数十一の曲線となる。どのAS点でも滑らかな切断が取れる。各々に残る六次元、五次元の切断部分空間も保つ。

[曲線を共有する曲面の間の変更](../../sections/product_links.tex)を許すと、連結成分が一つの起点付きの類となる。曲線データの同型が一組あれば、対応する切断の族は同型である。起点を外すには安定束の二つの対合の合成による巡回を取る。[積の次数](../../sections/product_double_locus.tex)と[像の節点](../../sections/product_nodes.tex)から、可換性や曲面因子の総次数が二か否かを読める。[同じ曲面での二つの圏](../../sections/product_reye.tex)では、交換の対合の不変系から可換の圏、反不変系から反転の反対階数六が得られる。

```sh
python3 computations/verify_product_sections.py
python3 -m unittest discover -s tests -p test_product_sections.py
PYTHONPATH=computations python3 - <<'PY'
from product_sections import node_chart
p, bad = node_chart()
print(p.as_expr())
print(p.degree(), p.is_sqf, bad)
PY
```

二重平面の例の十対を有理数上のGröbner基底で調べる。`bad` は第四座標を含む小行列式が消える根に対応する最大公約数の次数である。滑らかさの証明では、整数行列を法1009で全階数と確認し、有理数上の全射性を得る。K3の二つの四次模型と曲線の二つの決定式表示を別々に検算する。

## 一般型曲面から種数十一の族を取り出す

[一般型曲面](../../sections/product_quintic_surface.tex) は、K3 上の六切断の一次結合を
有理正規五次曲線に沿って動かしたときの零因子の全空間である。
どの許容 K3 でも滑らかに取れ、標準束は非常に豊富で自乗が 220 となる。
[ファイブレーションの一意性](../../sections/product_quintic_surface_pencil.tex) には
Hodge 指数定理と、種数十一の曲線が二次式で切り出されることを使う。
全てのファイバーが被約になるので、可約なものも成分を一度ずつ数えればよい。

[Hodge 束](../../sections/product_quintic_hodge.tex) の最大傾き部分を取ると、
滑らかな各ファイバーで必要な五次元の部分空間が戻る。
相対 Brill–Noether スキームの二成分の一方を指定すれば、
この段階で起点付きの類が分かる。
[垂直因子による変更の排除](../../sections/product_quintic_hodge_vertical.tex) は
二つの非常に豊富な束を同時に延ばすことを使う。
[逆構成](../../sections/product_quintic_hodge_inverse.tex) で
K3、二束、残余系、有理正規五次曲線とその間の同型が戻る。

### 向きも忘れる

第一偏極の六倍を分岐にして [二重被覆](../../sections/product_quintic_double.tex) を取ると、
種数五十一の曲線が現れる。ゴナリティは 12 であり、
種数十一の商を与える対合は一つしかない。
[双有理類からの復元](../../sections/product_quintic_double_recovery.tex) は
ファイバーの交点数の上界が 11 であることを使う。
被覆の底と分岐が戻るので、二偏極の順序も決まる。
自己同型群には被覆の符号が残る。

### 圏を固定した閉部分

[標準束](../../sections/product_quintic_moduli.tex) で曲面を 308 次元射影空間に埋め込める。
滑らかな標準偏極曲面のモジュライで [一つの起点から得た曲面を全て動かす](../../sections/product_quintic_moduli_locus.tex)。
その被約閉包は単有理で、次元は 225 から移動量零の自己同値群の次元を引いた数である。
各起点の閉包は稠密開部分で区別できる。
[起点を忘れた和](../../sections/product_quintic_moduli_period.tex) では既約成分の個数が最小周期を与え、
既約成分の共有が圏同値を判定する。閉部分にはモジュライへの包含を残す。

### 曲面の軌跡の特殊化

滑らかな曲面族の両端が構成の範囲にあるとする。
[種数五十一の射](../../sections/product_quintic_limit.tex) は
一般側のファイバーの線束を延ばし、特殊側のゴナリティで固定部分を排除して得る。
[対合と分岐](../../sections/product_quintic_limit_quotient.tex) は相対標準環と
固定曲線の次数から戻る。商が単連結なので、分岐の六乗根に曖昧さがない。

[二束の切断とその積](../../sections/product_quintic_closure.tex) から
K3 と五次曲線が族として戻る。これを [閉包の比較](../../sections/product_quintic_closure_order.tex) に使う。
曲面から起点付きの類への写像は開かつ連続で、どの部分集合についても逆像が相対閉包を保つ。
[起点を忘れた特殊化](../../sections/product_quintic_closure_cycle.tex) は
閉部分の包含と同値である。一点を共有する二つの閉部分では、その点が構成の範囲にあるなら
両方からその点の圏へ特殊化できる。

### モジュライへの埋込み

[分岐と平方根を取る族](../../sections/product_quintic_stack.tex) は
起点付きスタックの上で相対次元 225 の滑らかな族となる。
[Artin 局所環上の同型](../../sections/product_quintic_stack_rigidity.tex) は
閉点での復元と線束の無限小変形の一意性で戻る。
[局所閉埋込み](../../sections/product_quintic_stack_immersion.tex) には
曲線上の族の延長も必要になる。これにより標準埋込みの空間の中では
非被約構造も含めた軌跡を扱える。

[曲面の軌跡の十七成分](../../sections/product_quintic_components.tex) は
四窓の射影表示次元に 165 を加えた次元を持つ。成分の交叉も滑らかな引戻しである。
[圏の微小変形](../../sections/product_quintic_components_formal.tex) は
消去条件の下でどれも選んだ一枚の曲面の変形から得られる。
曲面の側で許すのはこの局所閉部分に入る変形であり、
起点付きスタックの滑らかな表示と完備局所環を比較できる。

### 一般型曲面の全変形

[二偏極の Chern 類](../../sections/product_quintic_anti.tex) の作用は三倍の第一偏極で違いが見える。
第一偏極との積が零になり、第二偏極との積は四次元の空間を覆う。
これを [余接列](../../sections/product_quintic_anti_conormal.tex) に入れると
二重被覆対合に反不変な一次変形は消える。
[対合は全ての微小変形に一意に延びる](../../sections/product_quintic_anti_involution.tex)。
各小拡大で持上げのトーサーへの作用が自明なことを使う。

[商曲面の接空間](../../sections/product_quintic_tangent.tex) では、
二偏極の和が延びない K3 の変形と、和は延びて第一偏極が延びない変形を別々に使う。
前者は因子を延ばす際に、後者は分岐を延ばす際に障害になる。
[分岐の自由度](../../sections/product_quintic_tangent_branch.tex) が 169 なので、
一般型曲面の全変形の接次元は 102 と 169 の和以下となる。

### 一つの単有理な成分

[次数五の写像](../../sections/product_quintic_grassmann.tex) で
種数十一の五つの双一次式を動かす。一般には五式全てが底の変数で一次となる。
[二重被覆](../../sections/product_quintic_grassmann_presentation.tex) の同型からは
動く五空間も含めた同型が復元できる。
[曲面スタックの滑らかな近傍](../../sections/product_quintic_grassmann_versal.tex) では
全ての微小変形がこのように得られる。周囲の同じ 271 次元の単有理な成分の中に
十七成分と交叉が入る。粗空間での滑らかさは含意しない。

[相対 Koszul 解消](../../sections/product_quintic_moving.tex) で
四次の切断の関係式が五空間の第四外冪から来ることが分かる。
[全分裂型での反不変部分](../../sections/product_quintic_moving_euler.tex) には
第二因子の Euler 列と方程式の微分を使う。
四つの式が一定となる条件を外しても被覆対合は延びる。

[三つの射の持上げ](../../sections/product_quintic_open.tex) では
射影直線への射の障害を相対双対で消す。分岐の六乗根と相対標準束から二つの偏極が戻り、
変形した曲面でも五式がイデアルを生成する。
従って開条件を満たす全ての分裂型を合わせたスタックが
標準偏極曲面のスタックの開部分になる。

### 三重一次式から圏を復元する

[五空間の線型包](../../sections/product_quintic_span.tex) は高々十次元である。
十次元となり、支持条件と隣接条件を通る部分で
[起点付きの圏](../../sections/product_quintic_span_categories.tex) が一意に戻る。
各圏の上で五つの三重一次式を使う表示が稠密となり、起点付きスタックに対する
相対次元は 241 に増える。これで得る大きい軌跡でも閉包の包含が特殊化を表す。
[二つの Segre 多様体](../../sections/product_quintic_span_trilinear.tex) の表示では
商曲面は有限射の下での射影直線と射影四次元空間の積の逆像であり、
相異なる二枚のファイバーが線型包を生成する。

[商曲面上の乗法](../../sections/product_quintic_determinant.tex) は
十六次の正方行列で、余階数は底に依存しない式の本数である。
起点付きの圏を固定しても、余階数 s 以上の部分の余次元は s の二乗となる。
[四本が一定となる軌跡](../../sections/product_quintic_determinant_k3.tex) は
もとの K3 を使う構成にスキームとして一致する。
従って増えた十六方向は四次正方行列の成分で測定できる。

### 商曲面を二偏極で写す

[七つの分裂型](../../sections/product_quintic_roots.tex) は各圏で全て現れる。
正の次数だけを順に書くと、11111 と 2111 では一般に二つの写像の積が埋込みになる。
[221 と 311 の多重点](../../sections/product_quintic_roots_points.tex) は
それぞれ六十の二重点と二十の三重点である。共通根の集合の長さを係数空間で測り、
有限射による逆像を取る。三枝の関数を一致させるには一次項にも条件が残る。

### 四重曲線と種数 101

[次数四と一次の終結式](../../sections/product_quintic_fourfold.tex) では
Fano 三次元多様体上の像が種数十一の曲線に沿って四重になる。
この曲線の爆発により商曲面が戻り、例外因子上に種数 101 の曲線が残る。
[四次被覆](../../sections/product_quintic_fourfold_monodromy.tex) は
単純分岐し、モノドロミーは全対称群である。
二つの射が独立なら種数が 97 以下になるので、四次被覆は抽象曲線から決まる。

[相対標準系](../../sections/product_quintic_torelli.tex) は
四次被覆の上で一つの平面二次曲線を復元し、次数 20 の唯一の鉛筆を与える。
この鉛筆のファイバーを種数十一の曲線へ押し出すと、
[標準系の中の有理正規四次曲線](../../sections/product_quintic_torelli_inverse.tex) が得られる。
その線型包が圏の比較に必要な残余五空間となる。
印を外した種数 101 の曲線は起点付きの類を転置の違いまで決める。

### 印のない種数 241 の曲線

向きを記録するため、一方の次数十の埋込みで二次曲面切断を取り、
その二十点で分岐する [種数 31 の二重被覆](../../sections/product_quintic_orientation.tex) を作る。
分岐を保つ底の自己同型が自明となるよう選ぶ。
[四次被覆とのファイバー積](../../sections/product_quintic_orientation_product.tex) からは
種数十一への八次被覆と二つの中間曲線が一意に戻る。
二重被覆のトレース零の束が向きを指定するので、印のない曲線で共変同値を扱える。

### 曲線と Jacobi 多様体のモジュライ

[曲線の軌跡と主偏極](../../sections/product_quintic_curves.tex) では、五空間、四次曲線、分岐の自由度はそれぞれ 25, 21, 9 である。
各起点の閉包は単有理で次元は 55 から移動量零の自己同値群の次元を引いた数になる。
巡回させた和では、一成分を共有することが圏同値と同値になる。
周囲のモジュライ空間への包含を保ち、閉包の一般の一点から逆構成する。

### 被覆の同型と行先の変形

[八次被覆を作るスタック](../../sections/product_quintic_hurwitz.tex) は基点自由な十空間の上で滑らかで、相対次元 55 である。
[有限射の行先の一意性](../../sections/product_quintic_hurwitz_maps.tex) はトレース分裂から従う。
Artin 局所環上で二つの中間被覆が戻り、種数 101 の鉛筆の動きは射影変換に限られる。
従って曲線への忘却はモノ射であり、根の符号は曲線の被覆対合として残る。

### 行先の良還元

[滑らかな族からの有限射](../../sections/product_quintic_reduction.tex) で行先の種数が 2 以上なら、安定還元後の行先は滑らかである。
出発側の解消では正種数の成分は一つに限られ、行先の双対グラフの閉路は一次コホモロジーの単射で排除できる。
行先を忘れる射は分岐型を固定しなければ有限非分岐である。

### 滑らかな特殊化と局所閉埋込み

[二つの商と鉛筆](../../sections/product_quintic_curve_limit.tex) は両端が構成に入るとき同時に延びる。
次数 20 の束は特殊点でも切断を二つ以上持つため、一意な鉛筆の束になる。
これで種数 241 の曲線のスタックの中に、基点自由な系、支持条件を課した系、圏を与える系の三つが局所閉に入る。

### 十七成分の曲線の交叉と変形

[曲線の局所閉部分](../../sections/product_quintic_curve_components.tex) に 17 成分と 53 の所属集合が入る。
その内部で各起点の像は滑らかで、特殊化は閉包の包含に等しい。
[同じ圏を与える曲面との同時変形](../../sections/product_quintic_curve_components_formal.tex) では、圏に消去条件を課す。
曲線の部分の完備局所環に 225 変数、曲面の部分の完備局所環に 55 変数を加えると同型になる。

### 終結式曲面の三重点とピンチ点

型 32 では [二次式と三次式](../../sections/product_quintic_resultant.tex) の共通因子が特異曲線を決める。
二次式が恒等的に零となる二十点では三つの座標平面が交わる。
[共通二次因子を指定した正規化](../../sections/product_quintic_resultant_normal.tex) は種数 181 で、反標準束の制限は標準束の三乗根である。
二次因子の判別式は 120 のピンチ点を与える。

### 導手と二つの平面

[共通二根の順序](../../sections/product_quintic_conductor.tex) を選ぶと種数 421 の二重被覆になる。
三重点の上で導手の節点が一つずつ三枚に生じ、その正規化がこの被覆である。
種数 181 の曲線の三乗根には、三次元射影空間の対と平面の対による二つの分解がある。

### 標準束の三乗根と二つの Segre 多様体

[結合の線型切断](../../sections/product_cubic_join.tex) は、次数 20 と次数 6 の Segre 多様体を使う。
三つの固定式のある型のほか、二式または一式の場合でも同じ構成を使える。
[種数 181 の曲線の切断環](../../sections/product_cubic_join_ring.tex) は標準束の三乗根を持つ。
この束と四つの次数 60 の束は各々 Brill–Noether スキームの被約孤立点である。

### 45 本の二次式の分離

[一次関係を保つ自己準同型](../../sections/product_cubic_relations.tex) の代数は複素数体二つの積になる。
正則列で切っても二組を混ぜる一次関係は生じない。
逆に行の外積の恒等式と共通因子の非存在から、各組にはスカラーしか作用できない。
二つの原始冪等元の像は次元 36 と 9 で識別できる。

### 三乗根から圏へ戻る条件

[偏微分の張る二空間](../../sections/product_cubic_inverse.tex) から偏極多様体を二つ作る。
第一の側では Picard 群の二つの交点条件で二束が決まる。
[曲線と三乗根に課す条件](../../sections/product_cubic_inverse_test.tex) を満たせば、
二つの空間の共通部分を乗法で引き戻すと十空間が戻る。
第一の二束に順序を入れると転置が除ける。

### 三乗根を動かす鉛筆

[九式で切った単連結曲面](../../sections/product_cubic_pencil.tex) は標準束が超平面束の二倍で、第二 Chern 数は 624 である。
[一般の鉛筆](../../sections/product_cubic_pencil_cycles.tex) は非可換の場合 1464 個の節点を別々に持ち、可換の場合は交換される二節点を 732 組持つ。
その消滅サイクルが整係数の一次ホモロジー全体を生成する。

### 三捩れの有限群

[方向の生成](../../sections/product_cubic_transvections.tex) と [三捩れのモノドロミー](../../sections/product_cubic_transvections_group.tex) を使う。
非可換のときは法 3 の 362 次元シンプレクティック群となる。
可換のときは交換対合の正負の空間で 182 次元と 180 次元の群の直積となる。
二つの群の独立性は方向の個数の差と非直交グラフを使って示す。

### 非零三捩れでの有効性

[テータ切断の検出](../../sections/product_cubic_theta.tex) により、主偏極またはその二倍を持つ族で三捩れ全体を検査できる。
[エタール二重被覆](../../sections/product_cubic_theta_prym.tex) では Prym 部分が 90 次元である一方、
同じノルムの次数 120 の有効因子は高々 60 次元をなす。
非零のどの軌道にも超平面束を非有効な束に変える点がある。

### 三乗根を指定しない復元

[唯一の有効な三乗根](../../sections/product_cubic_unique.tex) は、各圏を固定した一般の階数 9 の切断で成立する。
三捩れの各非零軌道の有限被覆上で有効性が真の閉条件だからである。
印のない種数 181 の曲線から起点が転置を除いて戻る。圏ごとの閉包の成分数はこの転置と巡回の関係を測る。

### 一方の射影が同一視する二点

非可換の圏では、[二つの三次元射影空間への写像](../../sections/product_cubic_pairs.tex) は曲面でそれぞれ一次元の二点の族を持つ。
[第一の射影の一般の対](../../sections/product_cubic_pairs_base.tex) には第三の点がなく、第二の射影では各々が他の点と同一視されない。
両点での接平面の動きは九式の二点での評価を固定しても調べられる。

### 割線を通る超平面

[平面の積の割線からの射影](../../sections/product_cubic_secant.tex) で二つの対角成分を忘れる。
[補助曲面の二点の爆発](../../sections/product_cubic_secant_surface.tex) 上で射影は像に双有理で、微分の階数は少なくとも 1 である。
この部分族でも三捩れの全シンプレクティック群と有効な三乗根の一意性が保たれる。

### 節点を使った順序

[他の割線の排除](../../sections/product_cubic_one_node.tex) により、一般の切断では第一の対だけが残る。
[一つの通常二重点](../../sections/product_cubic_one_node_order.tex) がある方を第一の束として選ぶ。
切断自身は滑らかで、節点は二つの空間曲線の像の一方にだけある。
可換の一般の切断では両方が埋込みになり、順序を替えても起点付きの類は同じである。

### 可換な圏における二つの節点

[四点の爆発と交換対合](../../sections/product_cubic_exchange.tex) により、可換の圏でも第一の節点条件を課せる。
このとき第二の像にも一つの節点があり、両モデルは曲線上の自由な対合で交換される。
階数九と有効な三乗根の一意性はこの選択でも成り立つ。

### 一節点の条件を族で読む

[相対次元 73 と 72](../../sections/product_cubic_divisor.tex) の二つのスタックを使う。
第一の線型系の長さ二への評価の退化点を使うと、[節点条件のスキーム構造](../../sections/product_cubic_divisor_scheme.tex) が定まる。
各起点付きの類の上の幾何ファイバーは非空で既約かつ単有理である。

### 種数 181 の曲線のモジュライにおける共変同値

[一節点の軌跡の閉包](../../sections/product_cubic_classes.tex) を各起点で取り、巡回に沿って合わせる。
一成分の一般の一点から唯一の有効な三乗根、二つの偏極多様体、二つの空間像を復元する。
第一に節点、第二に埋込みがあれば順序が決まる。可換の場合は二つの順序が同じ類になる。
各成分の次元は 72 から移動量零の自己同値群の次元を引いた数で、成分数が最小周期である。

### 三乗根と二つの偏極の変形

[一次関係を保つ代数](../../sections/product_cubic_stack.tex) の二つの射影子は Artin 局所環上で一意に戻る。
[曲線のモジュライへの局所閉埋込み](../../sections/product_cubic_stack_limit.tex) は両端が構成の中にある滑らかな特殊化での復元を使う。
第一の二束の順序は像のスタック上の次数 2 のエタール被覆を定める。

### 一節点の族の特殊化と変形

[特殊化の向き](../../sections/product_cubic_order.tex) は一節点の曲線の閉部分の包含で読める。
[十七成分と微小変形](../../sections/product_cubic_order_components.tex) では、順序を忘れた後にも各成分が残ることを、他の成分の閉包に入らない曲線で確かめる。
交叉の個数は順序を保った族の中での結果である。閉点で順序を選ぶと、局所閉部分内の曲線の変形から圏の変形が戻る。

### 可換点の二つの節点条件

[二つの枝の共法線](../../sections/product_cubic_gap.tex) から [節点条件の差](../../sections/product_cubic_gap_normal.tex) を作る。
一方の節点を保ったとき他方が消えるかどうかは、圏の一次変形だけに依存する。
二つの条件は可換な圏上では一致するが、圏を動かすと相異なる接超平面を持つ。

### 射影枠と節点の位置

[節点の位置を固定した差](../../sections/product_cubic_plane.tex) は双対な平面上の法成分の双対を張る。
平面の方程式と線型関数の括弧を平面に制限し、Euler 場の分を除いて得る十五次元の空間である。
[五点の検出](../../sections/product_cubic_plane_frame.tex) では各点で順に 15, 12, 9, 6, 3 本を使う。
四点で残るのは座標を選んだ量子多項式環の三方向である。

### 共通な射影三空間

[二族の像の一致](../../sections/product_cubic_rulings.tex) を、常に共通な積の直線を除いて調べる。
相手の位置を消去すると十五式となり、[第二の節点を保つ条件](../../sections/product_cubic_rulings_nodes.tex) とイデアルが一致する。
これは第一の位置を指定して可換点で変形する場合の結果である。正則正規一次直線列の全条件のうち一辺分を判定する。

### 四点と五点の違い

[同時に指定した三空間](../../sections/product_cubic_axes.tex) の条件は、正規化の後、AS 条件を課す前に次元 30, 18, 9, 3 の滑らかな芽となる。
[量子形の三変数](../../sections/product_cubic_axes_quantum.tex) は四点で第二の節点まで持ち上げる条件そのものを与える。
第五点でさらに三本を検査すれば任意の Artin 局所環上で自明変形を検出できる。

### 全 AS 点での共通部分

[二族の Grassmann 多様体での交叉](../../sections/product_cubic_global.tex) では両側で点の線型独立性が一致する。
共通な射影三空間二つが直線を含んで交わるなら、辺の評価が階数 2 以下になる。
[量子形の判定](../../sections/product_cubic_global_quantum.tex) は交叉の台が第一の射影三空間を張ることと同値である。
四点での二つの射影同型の比較から、面値が固有値の比として得られる。

### 量子形の特殊値

[二族に共通な部分](../../sections/product_cubic_triangles.tex) は四点、直線と二点、射影三空間のいずれかである。
面値が 1 となる面が一つあるだけなら、点対応と違って共通部分の四点は変わらない。
[相対判定](../../sections/product_cubic_triangles_frame.tex) では台の点に替えて切断を用いる。射影枠があれば基底の上で可換な一辺に戻る。

### 二曲線の交わりの因子

一般の五平面は同じ射影三空間内に次数 10、種数 11 の曲線を与える。
[二曲線が交わる条件](../../sections/product_meeting.tex) は二つの Grassmann 多様体の積の既約な有理因子である。
[二つの次数](../../sections/product_meeting_degree.tex) はともに 40 で、双対化層は非常に豊富である。
一般点の交わりは被約な一点であり、解消の標準束と因子の双対化層の正値性を区別する。

### 二つの Grassmann 多様体の向き

[Picard 群と nef 錐](../../sections/product_meeting_intrinsic.tex) から二つの射影を復元する。
[四通りの入射の比較](../../sections/product_meeting_intrinsic_dual.tex) で、両側で点を含む型だけが次元 9 になる。
片側を超平面に替えると空で、両側を替えると元の点対応の台の対角が残る。

### 因子の抽象同型だけによる分類

[二つの三空間の直積](../../sections/product_meeting_recovery.tex) を対応の中で全て探すと、三空間の族と安定束が戻る。
因子の自己同型は安定束の同型類を保つ底の自己同型と二曲線の交換の直積である。
[許容条件と逆構成](../../sections/product_meeting_recovery_unmarked.tex) では、再構成した因子が与えられた既約因子に含まれることから一致を得る。
起点を忘れるには異なる同型類を一度ずつ使う非交和を取ればよい。その上に巡回や順序を付けない。

### 行列式四次と二つの解消

[双線型形式の右核](../../sections/product_weak_fano.tex) を選ぶと、射影三空間の上の射影五空間束になる。
この弱 Fano 八次元多様体の反標準模型は行列式四次超曲面である。
[例外集合の次元](../../sections/product_weak_fano_exceptional.tex) は階数 2 の関係の右支持から決まり、非可換の全点では小解消、可換点では因子の収縮となる。

### 一つの滑らかな多様体での分類

[八次元多様体の復元](../../sections/product_weak_fano_recovery.tex) は反標準束の六分の一と nef 錐のもう一辺を使う。
[四つの積](../../sections/product_weak_fano_recovery_four.tex) は全十七成分で一つの連結な滑らかな有理弱 Fano 多様体を与える。
二種類の線型系の和による像の次元は、同じ因子では 8、異なる因子では 11 である。
この区別で積分解が戻り、無標識の圏の共変同値と最小周期を抽象同型から判定できる。

### フロップと反標準模型

[行列式四次の小解消](../../sections/product_weak_fano_flop.tex) は非可換なら二つである。両側の底の超平面類の和は行列式四次の超平面類の三倍である。
[四つの反標準模型の積](../../sections/product_weak_fano_flop_cycle.tex) は無標識の圏を矢の順序の反転まで記憶する。
この反転は一辺の積を転置してから尾部の圏を作る操作である。

### 二つの解消を結ぶ導来同値

通常のファイバー積の構造層を核とし、[二つの生成系](../../sections/product_weak_fano_kernel.tex) を三式の Koszul 解消で対応させる。
[射の直像の反射性](../../sections/product_weak_fano_kernel_hom.tex) を使うと [導来同値](../../sections/product_weak_fano_kernel_equivalence.tex) が得られる。
可換点では階数 2 の上にも八次元の部分があり、核にはこれを含める。例外直線上で射の束の次数は高々 1、例外因子は次数 −2 なので極が残らない。

### 積の滑らかな射影導来同値先

[反標準環の復元](../../sections/product_weak_fano_partners.tex) により、任意の滑らかな射影導来同値先は同じ反標準模型のクレパント解消になる。
[射影的な全解消](../../sections/product_weak_fano_partners_all.tex) は各因子で独立に左右を選んだ積である。
最初から積を仮定する必要はない。可換な位置での負の係数は固定因子を与え、零の係数は特異な模型を残すため除かれる。

### 全十七成分の導来同値先の個数

[全点の計数](../../sections/product_weak_fano_count.tex) は起点の巡回と転置の作用を用いる。
[一般点の表](../../sections/product_weak_fano_count_general.tex) では七成分で 1、九成分で 5、Walsh で 16 となる。
この個数には自分自身と非許容な積を含める。
Walsh の一般点で許容される二つの積は導来同値だが、対応する二つの元の圏は有界導来同値でも区別される。

### K3 曲面を通る三つの四次表示

[行列式四次の一般切断](../../sections/product_weak_fano_k3.tex) と二つの核を使うと、積の K3 曲面が二つの仕方で戻る。
[三表示を一周する自己同型](../../sections/product_weak_fano_k3_map.tex) は非可換なら固定点も周期曲線もなく、第一力学次数は 9 + 4√5 である。
可換点では十節点の四次曲面の最小解消を経由し、Enriques 対合を得る。三表示の古典的構成自体について新規性を主張しない。

### K3 切断に制限した解消の導来同値

[二つの底変換](../../sections/product_weak_fano_twists.tex) では共通の六式を一度使う。非可換点で自己同型のグラフを与えた核が、可換点では十本の例外曲線の自己積を含む。
[対角への制限の拡大類](../../sections/product_weak_fano_twists_inverse.tex) は十成分とも非零で、交換の後に各直線の次数 −1 の束で逆球面捻りを施す。

### 節点のある四次曲面と K3 の自己対応

[二つの射影で埋め込まれた滑らかな K3](../../sections/product_weak_fano_nodes.tex) について、第三の四次曲面に現れうる特異点は通常二重点に限られる。
[節点ごとの反射を含めた作用](../../sections/product_weak_fano_nodes_action.tex) の跡は偏極平面で 18、直交補で −20 となり、後者の作用そのものが −1 になる。
[平坦極限と固定点](../../sections/product_weak_fano_nodes_family.tex) では節点のない場合の二乗の固定点の長さが 344 と分かる。重複度を含む。

### 節点数が決める三つの力学

[節点上の直線の格子](../../sections/product_weak_fano_entropy.tex) から、節点は十個以下で九個だけは起こらない。
[自己同型の分類](../../sections/product_weak_fano_entropy_types.tex) は 0〜7 個で正のエントロピー、8 個で二つの次数が共に 4 の種数一の曲線束、10 個で交換対合となる。
十個であることは四式を同時に対称にできることと同値である。各個数の実現は三重線型形式全体に対する主張である。

### 正のエントロピーと周期曲線

[周期曲線の必要十分条件](../../sections/product_weak_fano_periodic.tex) は四節点の共面性、または七節点のうち一点で二重に消えて残りを通る二次式の存在である。
周期曲線は二つずつ交換される有理曲線で、二重次数は (1,1) または (2,2) である。
[固定点の長さ](../../sections/product_weak_fano_periodic_lengths.tex) は奇数乗で常に求まり、三節点以下では全ての正の冪で求まる。

### 一節点切断と二つに分かれる因子

[階数二以下の形式の五次元多様体](../../sections/product_weak_fano_chow.tex) は各非可換点で次数 20 である。点対応の曲面部分が重複込みで次数 2 のときに限り、次数 10 の二成分に分かれる。
[節点出現の Chow 因子](../../sections/product_weak_fano_chow_sections.tex) にも同じ分解が現れる。どの階数二の形式を指定しても、それだけを節点とする切断が取れる。

### 五次元の節点空間を抽象スキームとして読む

[双対化層と三点を通る直線](../../sections/product_weak_fano_trisecants.tex) によって、偏極も行列も指定せずに行列式四次超曲面を復元する。
平方根の一意性には右核の二平面の入射、三点を通る直線の稠密性には左右の核を固定した平面三次曲線を使う。
[同型条件](../../sections/product_weak_fano_trisecants_inverse.tex) は全ての非可換点で、一辺の向きを除いた起点付き分類に一致する。

### 収縮直線の抽象五次元空間が向きを決める

[直線空間の反標準模型](../../sections/product_weak_fano_lines.tex) は節点空間である。
[左右の非同型性](../../sections/product_weak_fano_lines_sides.tex) は階数一の上の曲線で判定できる。点対応の曲面部分が次数二の場合には等方二平面の上の成分で判定する。
[一意な持上げ](../../sections/product_weak_fano_lines_inverse.tex) により全非可換点で直線空間の抽象同型類が向きを含む起点付きの類を決定する。自己同型群も復元する。

### 無標識の圏と直線空間の連結成分

[許容条件と逆構成](../../sections/product_weak_fano_unmarked.tex) では一つの巡回に現れる相異なる直線空間を一回ずつ取る。その非交和が全十七成分の圏を分類し、連結成分数が最小周期になる。可換点では六次元の射影平面束が現れる。
[Grassmann 多様体上の直像](../../sections/product_weak_fano_unmarked_sheaf.tex) は非可換点で一般階数二であり、負の Plücker 束による一次拡大は全て分裂する。

### 可換点へ近付くときの平坦極限

[収縮直線の Hilbert スキームへのグラフ閉包](../../sections/product_weak_fano_blowup.tex) は、二枠で動かした可換部分に沿うブローアップになる。可換点の上には射影 44 空間が現れ、一次変形の方向に対応する因子が平坦極限になる。
[AS 族への制限](../../sections/product_weak_fano_blowup_graph.tex) では引戻しイデアルを用いる。接触次数が高くても最初の非零法方向で決まる。全方向の AS 族への積分可能性は仮定しない。

### 埋込みを指定しない一次変形の幾何

[二つの線束と拡大](../../sections/product_weak_fano_direction.tex) は可換点での五次元極限が特異、可約あるいは非被約でも復元できる。
[抽象同型と一次変形](../../sections/product_weak_fano_direction_inverse.tex) では方向が射影変換を除いて一意に戻る。非可換点の直線空間とは一次拡大の有無で区別できる。

### 五次元空間の変形を層の変形で記述する

[直像層の自己拡大](../../sections/product_weak_fano_sheaf.tex) は非可換点でも可換点上の極限でも一次が 45 次元、二次以上は零である。極限では因子を動かす 44 方向と一次元の商が現れる。
[局所 Artin 環上の対応](../../sections/product_weak_fano_sheaf_artin.tex) では、底の四次元二次曲面の同定を選ぶと抽象変形と層の平坦変形が同じになる。ここでは五次元空間自体の変形を扱う。

### 五次元空間の局所モジュライ

[評価核の拡大](../../sections/product_weak_fano_slice.tex) がブローアップの法方向の微分を検出する。
[形式近傍の同定](../../sections/product_weak_fano_slice_moduli.tex) により、底を固定した五次元スキームの全変形は非可換点で一枠を除いた辺の切片、境界で原点をブローアップした切片で表される。評価核が定数のままの部分が例外因子である。

### 五次元の境界に現れる六つの成分

[圏の部分の狭義変換](../../sections/product_weak_fano_poisson.tex) は射影化した Poisson スキーム上の普遍直線束の零切断に沿う完備化である。被約化せずに例外因子との交叉を取れる。
[極限の実現](../../sections/product_weak_fano_poisson_arcs.tex) では、復元される射影二重ベクトル場が Poisson であることが必要十分である。指定された六枝の共通部分から作る場合も、方向を対応する錐の共通部分に制限すればよい。

### 滑らかな収縮直線空間と種数 21 の曲線

[滑らかさの判定](../../sections/product_weak_fano_spin.tex) は Grassmann 多様体への射のファイバーが平面になるスキームを使う。非可換点では階数二の関係の曲線、可換点の極限では二重ベクトル場の接する直線のスキームが現れる。実際の AS 極限は必ず特異である。
[二つの残余線型系](../../sections/product_weak_fano_spin_classes.tex) はそれぞれ次数 20 で、埋込み像を含む滑らかな二次超曲面は一つである。

### 一次元の関係スキームで向きも戻す

[半標準束で二種類の平面族を区別](../../sections/product_weak_fano_ruling.tex) する。二つの階数二の束を半標準束で捻ると切断数は 4 と 0 になる。
[許容三つ組と逆構成](../../sections/product_weak_fano_ruling_inverse.tex) は算術種数 21 の曲線、半標準束、一つの全次数零の線束を用いる。向きの反転は最後の束の逆で、二乗が自明になることはない。一次元なら非被約な場合も含む。

### 平面ファイバーが与える整係数の対応

[中間 Jacobi 多様体と Chow 群](../../sections/product_weak_fano_jacobian.tex) は滑らかな五次元空間で計算できる。
[平面の法束と超過交叉](../../sections/product_weak_fano_jacobian_proof.tex) による分解は整数係数で任意の滑らかな射影多様体との直積にも保たれる。五次の原始部分は曲線の一次の Tate 捻りであり、余次元三のホモロジー的に自明な部分は Abel–Jacobi 写像で中間 Jacobi 多様体に同型となる。

### 主偏極に加える余次元三のサイクル

[平面ファイバーの族による三次式](../../sections/product_weak_fano_cycle.tex) は整コホモロジーで消え、Chow 群では Abel–Jacobi 像が二つの偏極の差になる。非可換点で滑らかな場合には二倍しても零にならない。
[標識を付けた中間 Jacobi 多様体](../../sections/product_weak_fano_cycle_torelli.tex) はテータ因子とこの点から一辺を向きを除いて復元する。さらに平面ファイバーの Abel 像の平行移動類を残せば向きも戻る。

### 楕円八次被覆型の一定の周期と動く一点

[一般の次数八の楕円鉛筆](../../sections/product_weak_fano_reflection.tex) の上で、中間 Jacobi 多様体を固定したまま Abel–Jacobi 像が次数 6 の楕円曲線の平行移動上を動く。原点を通らず、四つの二捩れ点が抜ける。
[主偏極と一点](../../sections/product_weak_fano_reflection_inverse.tex) から無標識の圏が戻る。余次元三サイクルは無限位数も四以上の任意の偶数位数も取る。

### 楕円八次被覆型の四つの分岐と Enriques 曲面

[四枚の Enriques 曲面の上の同一曲線](../../sections/product_weak_fano_enriques.tex) は第一偏極の二倍に標準束を加えた線型系に属する。標準束の制限が中間 Jacobi 多様体で除かれた四つの二捩れ点になる。
[標準 K3 被覆の制限](../../sections/product_weak_fano_enriques_cover.tex) は種数 41 の連結エタール二重被覆を与え、十二切断の半標準束を持つ。

### 楕円鉛筆から同時に作る七つの被覆

[次数 56 の被覆](../../sections/product_weak_fano_weyl.tex) は八点のうち二点の相対符号を取る。四つの平方根と三つの非零二捩れから、どれも型 D₈ の根直線への作用を得る。
[共通の八枚被覆](../../sections/product_weak_fano_weyl_monodromy.tex) は種数 161 で、第一コホモロジーが楕円部分、二点の曲線の直交補、七つの反不変部分に分かれる。

### 七つの Prym 多様体の独立性

[符号付きの組紐](../../sections/product_weak_fano_signed.tex) と
[八つのシンプレクティック群の直積](../../sections/product_weak_fano_signed_group.tex) を参照。

```sh
python3 computations/product_weak_fano_signed.py
python3 -m unittest discover -s tests -p test_product_weak_fano_signed.py
PYTHONPATH=computations python3 - <<'PY'
from product_weak_fano_signed import SignedChords
print(SignedChords(1, -1, 1).certificate())
PY
```

各出力は整数行列式の平方根を 2 の 22 乗で割った値、連結な頂点数、三つの積の跡に長さに応じた 2 冪を掛けた値である。全八通りで直接の Hurwitz 作用も全方向について照合する。

### 被覆変換を指定しない復元

[八つの単純因子と主偏極の一意性](../../sections/product_weak_fano_torelli.tex) は非常に一般の楕円鉛筆で成り立つ。曲線の自己同型群が被覆変換群に一致することは稠密開集合で成り立つ。
[十六の抽象曲線](../../sections/product_weak_fano_torelli_inverse.tex) の各々から鉛筆と部分空間が戻る。非常に一般なら、非分岐の反転の圏の分類には偏極を忘れた中間 Jacobi 多様体と一点で足りる。

### 直線を含む鉛筆の曲面

[二つ目の直線の合同](../../sections/product_weak_fano_congruence.tex) は次数 40 で、二種類の Schubert 数が 12 と 28 になる。
[抽象曲面の正規化と特異軌跡](../../sections/product_weak_fano_congruence_inverse.tex) から数値偏極と圏が戻る。点対スキームが被約有限な反対階数 6 の全域で、二十本の三次曲線の可約化も許す。

### 共通の接触二次曲線を持つ二本の三次曲線

[判別三次から二次曲線のネットを戻す](../../sections/product_weak_fano_contact.tex)。
[二つのネットの貼合せ](../../sections/product_weak_fano_contact_nodes.tex) により、残る九節点は二本の三次曲線の交叉で与えられる。
[節点を選び直して得る分類](../../sections/product_weak_fano_contact_inverse.tex) は三次曲線が二次曲線を含む場合も許し、接点にある交点は二節点を与える。

### 十個の種数一束と二重底変換

[三次の鉛筆の九回の吹上げ](../../sections/product_weak_fano_halves.tex) は有理楕円曲面となる。二本の値での二重底変換が標準 K3 被覆を与える。
[交線を軸とする平面の鉛筆](../../sections/product_weak_fano_halves_fibres.tex) の固定成分を求めると、二十本の三次曲線が十組の半ファイバーとして戻る。

### 分岐三次と半ファイバーの同種写像

[二つの同種写像](../../sections/product_weak_fano_dual.tex) の合成は Jacobi 多様体上で負の二倍写像となる。滑らかな判別三次で接触因子から一次切断を引いた二捩れが、標準被覆の自由な対合を与える。

### 接触六点と偶シータ標数

[種数二曲線と六つの値](../../sections/product_weak_fano_six.tex) は二つの三角形の族を零関数に持つ。各接点の値が零ならその頂点の特異点が残る。
[接触二次曲線の一意性](../../sections/product_weak_fano_six_unique.tex) は一般の許容対で成り立つ。
[一節点を選んだ母数](../../sections/product_weak_fano_six_rational.tex) は有理で、一般の偶シータ標数上の六次元空間に双有理である。

### 切断と Enriques 対合

[Picard 数 11 の切断格子](../../sections/product_weak_fano_mordell.tex) は E₈ の二倍と高さ 4 の一項に直交分解する。
[反不変切断の平行移動](../../sections/product_weak_fano_mordell_translation.tex) と底変換の合成で Enriques 対合が戻る。逆は相対 Jacobi 曲面と二重ファイバーの値を取る。

### 九本の互いに交わらない切断を選ぶ

[有理楕円曲面と二つの滑らかな分岐ファイバー](../../sections/product_weak_fano_split.tex) で、二重底変換の Picard 数と反不変切断の高さを条件にする。
[九切断の吹下げと接触二次曲線の復元](../../sections/product_weak_fano_split_inverse.tex) により、節点を一つ選んだ圏と両方向の対応を得る。

### 136 個の種数一束と 960 通りの九切断

[二分岐値を保つ自己同型](../../sections/product_weak_fano_nine.tex) を除いた九切断は E₈ の A₈ 部分格子に対応する。
[Picard 数 11 の場合の数え上げ](../../sections/product_weak_fano_nine_count.tex) では、136 個の束の各々が 960 個の圏に現れ、一つの圏は十個の束を持つ。

### 種数一束と偶二次形式の基本系

[八次元の交代空間の偶な二次細分](../../sections/product_weak_fano_azygetic.tex) が 136 個の束を与える。どの三つの和も奇となる十個の集合が一意の圏を与える。
[四つの束を共有する圏を結ぶグラフ](../../sections/product_weak_fano_azygetic_graph.tex) は連結で各頂点の次数は 210 である。

### 四つの束を固定する平面の Cremona 変換

[四節点のうち一つを射影の中心とし残る三点で二次変換する](../../sections/product_weak_fano_cremona.tex)。十個の等方類の格子では一つの根による鏡映である。
[必要な回数](../../sections/product_weak_fano_cremona_distance.tex) は二圏の共通の束の数だけで決まり、最大三回となる。

### 十節点の付番と Galois 閉包

[同じ抽象 Enriques 曲面への忘却](../../sections/product_weak_fano_galois.tex) は一般に次数 13,056 で、Galois 閉包は十節点を順序付けた空間になる。
[二つの極大部分群](../../sections/product_weak_fano_galois_maps.tex) は十節点と一つの束に対応する。圏とその一束の関数体の合成体は有理である。

### 積の全変形を記述する開集合

[最上次交叉多項式と標準類](../../sections/product_weak_fano_families.tex) で因子ごとの二束が分かる。積分解を指定することなく各評価列がエタール局所で延びる。
[安定束の商と置換](../../sections/product_weak_fano_families_descent.tex) で全ての変形を得る。隣接条件を課す前の一因子当たりのスタック次元は 30 となる。

### 圏から作った積の特殊化

[積の像の相対位相](../../sections/product_weak_fano_topology.tex) は無標識の圏の商位相と一致する。圏の特殊化は標準偏極を持つ一般型曲面や種数 181 の滑らかな曲線のモジュライで対応する閉部分の包含と同値になる。
[像が局所閉にならない例](../../sections/product_weak_fano_topology_mixed.tex) は位数四の楕円曲線の成分にある。四因子の一つだけを先に特殊化した積が、異なる二つの圏の間に入る。

### 四つの旗を結んだ弱 Fano 多様体

[四位置の点と超平面](../../sections/product_weak_fano_flags.tex) を別々の旗にし、超平面と次の点を射影束で結ぶ。滑らかな有理弱 Fano 多様体の次元は 44 で、反標準類の係数が点・超平面・双一次式を区別する。
[評価核と行列式](../../sections/product_weak_fano_flags_recovery.tex) から向きまで戻る。全同型に対応するのは圏同値関手を自然同型と標準の四移動で割ったものである。

### 全変形で旗と相対評価を戻す

[二つの線束の乗法](../../sections/product_weak_fano_linked.tex) の核が点と超平面の旗を復元し、四つの射影束が族の中で戻る。
[評価核の剛性](../../sections/product_weak_fano_linked_kernel.tex) から、四つの線型系を動かせば全変形が得られる。基点自由性だけを課した開スタックは滑らかで次元 180 である。

### コホモロジーによる圏の位置の検出

[階数 39 の評価核](../../sections/product_weak_fano_jump.tex) を四つの点の超平面束の和で捻る。両側の支持条件のもとで第一コホモロジーは高々一次元であり、非零ならその双対直線が四系を同時に復元する。
[局所閉埋込み](../../sections/product_weak_fano_jump_stack.tex) は最大小行列式のスキーム構造を使う。四辺全て有限なら AS 開条件も課す。Artin 変形では第一コホモロジーが自由な階数 1 となる条件を使う。

### 四つの三次行列式と小解消

[三次行列式の零点](../../sections/product_weak_fano_cubics.tex) は各辺で二つの超平面への制限を取って作る。階数が 1 以下と 0 の所を二平面への制限で評価する。
[反標準模型](../../sections/product_weak_fano_cubics_models.tex) は端末特異点を持つ Fano 完全交叉である。四辺それぞれで選ぶ核を入れ替えて得る 16 通りの解消は可換点も含めて小さく、一辺ずつフロップで移れる。

### フロップの同値核と滑らかな同値先

[一辺のフロップ](../../sections/product_weak_fano_edges.tex) はグラフの閉包の構造層を核とする導来同値を与える。階数が落ちる所にも余分な成分はない。
[十六の解消が全て](../../sections/product_weak_fano_edges_all.tex) であることは、相対豊富な束を各辺の点の超平面束で表し、相対 Proj を取ることによる。反標準模型への射を保ったときの個数である。

### 巡回の反転と導来同値

[解消と反標準模型の全同型](../../sections/product_weak_fano_dihedral.tex) と [反変同値の判定](../../sections/product_weak_fano_dihedral_reverse.tex) を使う。辺の向きを捨てた模型では、反転と共変同値を区別して比較できる。

```sh
python3 computations/product_weak_fano_dihedral.py
python3 -m unittest discover -s tests -p test_product_weak_fano_dihedral.py
PYTHONPATH=computations python3 - <<'PY'
from product_weak_fano_dihedral import resolution_orbits
print([min(group) for group in resolution_orbits(2, 1)])
PY
```

[向きの軌道](../../sections/product_weak_fano_dihedral_number.tex) の表を十六通りの直接列挙でも確認する。第一引数は最小周期、第二引数は第零辺が反転で移る辺の添字で、省略すれば反転なし。反転による桁の交換と値の反転の両方が必要である。

### 八次元多様体上の三対象と次の射

[構造層、普遍商、相対超平面束](../../sections/product_weak_fano_host.tex) は三つの連続する標準対象の全ての射と合成を再現する。
[第四項への写像が全射にならない部分](../../sections/product_weak_fano_host_points.tex) は非被約構造を含めて点スキーム上の射影平面束である。相対超平面束の双対を点スキームの次元に 1 を加えた本数だけ使えば全射にでき、この形では最小である。

### 非可換射影三空間の有界導来圏を許容部分圏として埋め込む

[全射の核の射影束](../../sections/product_weak_fano_embedding.tex) で、最初の三対象を引き戻し、相対超平面束を一つ移動して加える。第四項への射は連続四対象の射と積を含めて一致する。
[直交補と逆構成](../../sections/product_weak_fano_embedding_complement.tex) により、滑らかな有理射影多様体の抽象同型類から、起点付きの類と四つの対象、許容部分圏まで戻る。点スキームの次元を d として次元 18+d で実現できる。埋込み先には補助切断の選択がある。

### 補助切断の取り替えと抽象同型

[二つの表示の間の射](../../sections/product_weak_fano_extension.tex) を持ち上げると、多様体の同型を判定するのは、点スキーム上の直線束の切断に写る余核の中の基点自由な部分空間になる。切断への写像の単射性を要しない。
[余核を全部使う構成](../../sections/product_weak_fano_extension_full.tex) は選択によらない。核の次元を k と書くと多様体の次元は 37+k であり、多様体の自己同型群から移動量零の自己同値群への全射の核は、余核から核への線型写像の加法群である。

### 全成分で次元を 17 に揃え、余分な自己同型を除く

[中央の射影三空間で隣接する二束](../../sections/product_weak_fano_seventeen.tex) を取る。第一の束の射影束 X 上で、直線束 D から第二の束への射は一次に四次元、二次に二十次元ある。一次の空間の恒等写像を [普遍拡張](../../sections/product_weak_fano_seventeen_recovery.tex) に使うと一次だけが消え、その射影束 Z 上に四項が強例外列として実現する。両直交補は長さ 236 の充満例外列を持つ。
Z の抽象同型から X と四項を復元でき、X の同型は Z に一意に持ち上がる。起点を保つ圏の分類と自己同型群がともに一致する。点スキームの次元にも補助切断にも依存しない。

### 起点を忘れたときの四つの像

[四つの起点で十七次元多様体を作った積](../../sections/product_weak_fano_seventeen_four.tex) は、抽象同型だけを用いて無標識の圏の同値を判定する。射影九空間の積の底を取り出すと、各射影束がどの八次元因子に属するかを第一 Chern 類で検出できる。四つの許容部分圏は順序を除き内在的で、二つずつの交わりは構造層の生成する一項である。この一項を先頭に出すと、各々に残る三項は他の三項と両方向に直交する。

### 多様体の全変形が圏から来る

[拡張の四本の列](../../sections/product_weak_fano_seventeen_deformations.tex) が延びると、隣接の小行列式は非被約な底でも消える。
[十七次元多様体の変形](../../sections/product_weak_fano_seventeen_deformations_stack.tex) からは二つの射影束、第二の安定束、四本の拡張を順に復元できる。起点付きの射影枠の商は、滑らかで固有な局所射影的十七次元多様体の開部分を与える。偏極や部分圏を変形データに加えずに全ての交叉と無限小変形を保存する。

### 三種類の変形を一緒に扱う

[四項の自己準同型環](../../sections/product_weak_fano_seventeen_algebra.tex) は、Artin 局所環上の十七次元多様体の変形を、有限自由な結合代数の変形と結ぶ。代数に次数や冪等元は指定しない。射では内自己同型を除く。アーベル圏では剰余圏に起点を取り、Tor の消去条件を用いる。三つの群oidは同値であり、多様体のベクトル場と一次変形は、代数の一次と二次の Hochschild コホモロジーにそれぞれ一致する。

### 障害類の照合

[接層の第二コホモロジーと四頂点代数の第三 Hochschild コホモロジー](../../sections/product_weak_fano_seventeen_obstruction.tex) は、二束の隣接を表す写像の核から余核への線型写像を、二辺の動きで割った空間である。接層の上の次数は消え、オイラー標数は 5 となる。
[小拡大での明示式](../../sections/product_weak_fano_seventeen_obstruction_class.tex) では、二辺を任意に持ち上げたときの残りの 20 行 4 列が、結合性と多様体の貼り合わせの両方の障害類を代表する。障害空間が非零でも、個別の変形で障害が出るとは限らない。

### 隣接する二束の交換と Segre 多様体

[二束のテンソル積の普遍拡張](../../sections/product_weak_fano_segre.tex) を使うと、階数一以下の行列の錐の族を共通の収縮先として、十七次元多様体の間に射影五空間を取り替えるフロップが得られる。特異点の台は射影三空間二つの積である。
[二解消と抽象同型](../../sections/product_weak_fano_segre_inverse.tex) により、収縮先を固定した射影的クレパント解消はこの二つに限る。収縮先の抽象同型で同一視されるのは、起点付きの類と隣接相手である。

### 二方向の圏が交わる Kronecker 箙

[グラフの構造層による導来同値](../../sections/product_weak_fano_segre_kernel.tex) を使うと、同じ十七次元多様体上に [元の向きと逆の向きの二つの圏](../../sections/product_weak_fano_segre_kernel_pair.tex) が現れる。両者は互いに反対三角圏と同値であり、中央の二項で生成される四本矢の Kronecker 箙の導来圏でちょうど交わる。二つの像の合併で生成される許容部分圏は長さ 6 の充満例外列を持つ。

### 残余圏だけで反転の軸を検査する

共通の Kronecker 箙を取り除くと、[二つの始点と二つの終点を持つ次数付き箙](../../sections/product_weak_fano_segre_residual.tex) が残る。その [例外列を忘れた三角同値類](../../sections/product_weak_fano_segre_residual_invariant.tex) は、二束の第二外冪から得る二つの次元の平方和で決まる。これは残余圏の第二 Hochschild コホモロジーの次元であり、連続する二つの起点でともに 32 になることと楕円八次被覆型に入ることが同値である。

### 特異点を固定せずに収縮先を変形する

[滑らかな開部分の変形](../../sections/product_weak_fano_segre_stack.tex) を使うと、各解消と収縮先の変形は剰余の同定を付ければ同じになる。収縮先の変形は局所的に自明である。
[収縮先のモジュライ](../../sections/product_weak_fano_segre_stack_open.tex) は、起点付きの射影枠の商で二束を交換できるようにした商であり、平坦な局所射影的固有族で開条件を与える。解消の一方を選ぶ操作は、自己同型を残したスタック上で有限エタール二重被覆となる。

### 六次元のホロノミーと普遍商の対称二乗

[テンソル因子と対称二乗の持上げ](../../sections/product_weak_fano_holonomy.tex) により、階数六で傾き安定な束の [射影ホロノミー](../../sections/product_weak_fano_holonomy_six.tex) は可換点で PU(3) の対称二乗、それ以外で PU(6) になる。前者では点と直線の旗多様体から普遍商を復元する。傾き安定でない場合の二つの階数三の因子はそれぞれ PU(3) を与える。
ここではコンパクト Kähler 多様体の傾き安定な正則ベクトル束に対する Donaldson–Uhlenbeck–Yau 定理を使う。出版社の原文は今回再照合できていない。

### テンソル積から任意個の束を復元する

[束の一意因子分解](../../sections/product_weak_fano_holonomy_tensor.tex) は隣接する二束に限らず、同じ射影三空間上の指定の Steiner 束の任意の有限個のテンソル積で成り立つ。安定因子の直和に替えてもよい。[共通のホロノミー群での証明と特異点への応用](../../sections/product_weak_fano_holonomy_tensor_proof.tex) では、基本指標を変数とする多項式環の一意分解を使う。Segre 錐の収縮先は、特異部分の被約な台と余法束のみで分類できる。第一無限小近傍の抽象同型類だけでも十分である。

### 積が安定になる条件と行列代数の極限

[相異なる傾き安定束の組](../../sections/product_weak_fano_holonomy_factors.tex) を取ることが、積の傾き安定性の必要十分条件になる。一次変形は各因子への部分トレースで分けられる。
[積の自己準同型環の中の行列代数](../../sections/product_weak_fano_holonomy_factors_limit.tex) を固定した Hilbert 多項式で追跡すると、互いに可換な部分代数の組は各因子の自己準同型環に限る。局所自由性や飽和性を仮定しない。

### 相異なる安定束の積の局所閉性

[テンソル積の写像](../../sections/product_weak_fano_holonomy_immersion.tex) は、相異なる傾き安定な因子の順序を忘れた組から安定束のモジュライへの局所閉埋込みである。相対 Quot で延ばした行列代数を、完備離散付値環上で分裂させる。
[二因子への適用](../../sections/product_weak_fano_holonomy_immersion_graph.tex) により、相異なる隣接二束に対応する収縮先は、階数 36 の安定束のモジュライでコホモロジーの跳躍を課した部分の AS 開集合を用いて、族としても扱える。

### 収縮先の同型を延ばす次数

[第一無限小近傍](../../sections/product_weak_fano_segre_neighbourhood.tex) の拡張類は四次元のコホモロジー空間の恒等写像であり、同型は二束の積の射影同型に一致する。二束が異なればこれで収縮先の同型も戻る。
[第二近傍での一意延長](../../sections/product_weak_fano_segre_neighbourhood_second.tex) では二次式から Segre 像の二方向を復元する。全ての高次近傍と形式完備化でも同じ結論である。二束が一致するときは第一近傍だけでは余分な自己同型が残る。

### 向かい合う二位置を結ぶ線型系

収縮先の特異部分で [直線束 M−2h の切断](../../sections/product_weak_fano_segre_opposite.tex) を制限すると、反対切断の核が与える双一次式になる。零次と一次のコホモロジーはともに 16 から反対階数を引いた次元で、相対直像複体が階数条件の小行列式も復元する。[二偏極と反標準束](../../sections/product_weak_fano_segre_opposite_linear.tex) では、反対階数 12 の滑らかな完全交叉の場合の K3 条件を記した。十七次元の両解消と収縮先の反標準束は nef でない。

### 標準 Cremona 変換のグラフの K3 鉛筆

[八平面と六枚の二次曲面](../../sections/product_quantum_cremona.tex) は、一般の量子閉代表の向かい合う二位置で切り出される。この十四成分を境界とする標準 Cremona 変換のグラフを取り、反標準鉛筆を作る。
[全ての量子係数での一般の K3 曲面](../../sections/product_quantum_cremona_k3.tex) は二つの平方 4 の偏極を持つ。二つの四次模型での節点数はどちらも 16 から反対階数を引いた数で、4、6、8、10 のいずれかである。特別な係数では二次曲面上の切断が二直線に分かれる。

### 一つの準偏極だけから量子閉代表へ戻る

[節点四面体の個数](../../sections/product_quantum_tetrahedron.tex) は、十節点の場合だけ五つで、それ以外は一つである。十節点の例外では、五平面表示の五つの係数のうち四つが一致し、残る一つが二つの圏を区別する。
[量子閉代表の往復](../../sections/product_quantum_tetrahedron_polarized.tex) では、母数 λ を固定した幾何学的一般ファイバーの K3 曲面と平方 4 の準偏極一つを使う。四面体も頂点の名前も第二の射影も指定しない。母数の符号変更まで許すと可換類と反可換類が同一視される。

### 十四成分のIII型退化

[四平面の吹上げ](../../sections/product_quantum_kulikov.tex) で四面体の境界の重心細分が現れる。さらに全空間に残る二十四節点を六枚の二次曲面で小解消すると、[Kulikov 模型](../../sections/product_quantum_kulikov_model.tex) の二重曲線は全て両側で自己交叉 −1 となる。六枚の次数 4 の弱 del Pezzo 曲面に現れる収縮曲線は、小行列式の消滅で A₁ から A₂ に変わる。

### 平滑化の一次の切断

[四つの六角形](../../sections/product_quantum_hexagons.tex) では、多重次数零の束の輸送は三角積の平方になる。二つの射影を残した III 型の中心ファイバーでは、十二本の例外直線での貼合せも使うと係数の一斉符号変更まで区別できる。
[平滑化の一次の切断](../../sections/product_quantum_hexagons_smoothing.tex) はこの最後の符号も検出する。収縮した十四成分の曲面では、四つの六角形上の切断の頂点での値によって許容条件と逆構成を記述できる。

### 一般の量子 K3 鉛筆の Picard 群

[二十個の臨界値](../../sections/product_quantum_lefschetz.tex) を持つ場合、有限部分のモノドロミーは一つずつの反射で生成される。反射が代数的な類を動かせば、豊富な類に直交する平方 −2 の代数的な類が生じてしまう。
[一般ファイバーの Picard 群](../../sections/product_quantum_lefschetz_picard.tex) は十四曲線で整数係数で生成され、階数 11、判別式の絶対値 128 である。

```sh
python3 computations/product_quantum_lefschetz.py
python3 -m unittest discover -s tests -p test_product_quantum_lefschetz.py
PYTHONPATH=computations python3 - <<'PY'
from product_quantum_lefschetz import coefficients, critical_polynomial
f = critical_polynomial(coefficients(2, 3, 5))
print(f.degree(), f.gcd(f.derivative()))
PY
```

上三角の最初の三係数を 1 にする。残りを 2, 3, 5 とした場合の標数 1009 での計算が、標数零の開条件の証明書である。関数は六小行列式のいずれかが零の入力を除く。

### 複素数上の一枚の準偏極 K3 曲面

[有限の特異値の上界と四面体の復元](../../sections/product_quantum_complex.tex) は全量子係数で成り立つ。13 から 33 までで最初に滑らかになる整数を取れば、[複素準偏極 K3 曲面一枚](../../sections/product_quantum_complex_intrinsic.tex) から圏が復元できる。整数はデータに含めず、四次式の偏極または五平面の係数から復元する。これは複素点上の分類であり、選ぶ整数の変わる所をまたぐ族は別の問題である。

### 母数を 13 に固定した正規 K3 模型

[対数 Hessian](../../sections/product_quantum_fixed.tex) の階数が 1 以下のとき、実臨界値の絶対値は 8 以下である。[分裂点の局所式](../../sections/product_quantum_fixed_singularities.tex) では、絶対値が 8 を超える実母数に対し境界に A₁ と A₂ 以外の特異点はない。特異集合が射影的であることと合わせ、全係数で特異点は A 型の有理二重点に限り、最小解消は K3 曲面になる。

### 種数 23 の偏極で量子圏を分類する

[平方 44 の豊富な偏極](../../sections/product_quantum_genus_twenty_three.tex) から平方 4 の束が二つとも順序付きで戻る。第一射影が縮める曲線全体が滑らかな部分に入る点を使うと、特異な曲面でも四面体を復元できる。
[全量子閉代表との往復](../../sections/product_quantum_genus_twenty_three_moduli.tex) では母数を 13 に固定する。データは偏極正規 K3 曲面だけであり、最小解消と引戻し準偏極でも同じ同型判定になる。

### 偏極正規 K3 曲面の族

[二つの族の間の全同型](../../sections/product_quantum_genus_stack.tex) は共通の置換と対角変換であり、非被約な底でも成り立つ。偏極は相対 Picard 層の類としている。
[種数 23 の部分スタック](../../sections/product_quantum_genus_stack_image.tex) は相対四次式と第三次の Cremona 変換の条件で指定できる。圏同値類を比較するのに使えるが、圏の自己同値関手全体を与えるものではない。

### 普遍直線束と種数 39

[中央の重みと Brauer 障害](../../sections/product_quantum_genus_brauer.tex) は、四頂点の二重互換を持ち上げた二行列が反交換する例で検出できる。開集合に制限しても障害は消えない。
[普遍直線束](../../sections/product_quantum_genus_brauer_open.tex) となる二射影の束の組合せは係数の偶奇が同じもの。種数 39 の偏極を使えば二つの射影の順序を区別したまま普遍直線束が得られる。

## 二重平面を持つ二圏をCoble曲面で区別する

[曲面因子が二重平面](../../sections/product_symmetric_section.tex)のとき、一般の種数十一の曲線を含む対称な四切断には通常二重点が一つある。[解消したK3の商](../../sections/product_coble.tex)は平面の十点を吹き上げたCoble曲面である。分岐有理曲線は自己交点数が負の四。平面に戻すと[二次式の関係を一つ持つ有理六次](../../sections/product_coble_sextic.tex)になる。射影同型を除くとこの軌跡は八次元である。

圏の識別には、一般切断の[十節点曲線を含む三次式](../../sections/product_coble_nodes.tex)を使う。それらの零点スキームはBordiga曲面で、随伴系で平面に戻せる。吹上げの中心は十の通常六重点であり、別の十点が通常節点である。後者が共線なら交換子の交代形式が指定した直線を核に含む。逆に[節点からの鉛筆と接超平面](../../sections/product_coble_inverse.tex)で圏を構成できる。ここでは指定した一般の六次から作るBordiga曲面上での十分性を示す。任意の有理六次に対する主張ではない。

```sh
python3 computations/verify_coble_sections.py
python3 -m unittest discover -s tests -p test_coble_sections.py
PYTHONPATH=computations python3 - <<'PY'
from coble_sections import plane_equations, span_rank
q, b, g, w = plane_equations()
print(len(q), b.total_degree(), len(g), w.total_degree())
print(span_rank([s.rem(b) for s in g]))
print(sum(g[i]*g[i+3] for i in range(3)).is_zero)
PY
```

`node_basis` は二次曲線の二点を根とする二次式の係数を未知数として、十本の割線を求める。`plane_equations` は四次式の座標、分岐六次式、反不変な六つの七次式、ノルム系に補う一つの十次式を返す。七次式のうち前の三本が六次式の倍数で、残りの三本は六次式を法として独立である。

## 交叉の一周と起点の一移動

[全十七成分の比較](../../sections/geometric_classification.tex)では二つの圏の種数十一の曲線、次数十の束、標準系の五次元部分空間を照合する。起点を付ければ[切断の空間](../../sections/geometric_families.tex)から[安定束の商](../../sections/geometric_stack.tex)への射は滑らかである。起点を動かすときには、整数移動、四回巡回、それぞれの自己同型を区別する。

[二つの置換](../../sections/geometric_monodromy.tex)は各既約成分の枠付きの空間で自明となる被覆だけを扱う。`verify_higher_incidence.facets` の負を C、反転を B、Walsh を W と表す。B から C または W へ進むときだけ 1 を足し、逆向きでは引く。三重交叉での和は零であり、Q、B、C、Q の閉路での和は 1 である。

```sh
python3 computations/verify_geometric_monodromy.py
python3 -m unittest discover -s tests -p test_geometric_monodromy.py
PYTHONPATH=computations python3 - <<'PY'
from verify_geometric_monodromy import cocycle, cover_counts, enumerate_covers
print(cocycle())
print(enumerate_covers(5))
print(cover_counts(12))
PY
```

境界行列の階数は 10 と 19 で、辺は 30 本。起点固定、四回巡回、整数移動の順に、次数五の連結被覆は 1, 1, 6 個である。次数五までは可換で推移的な置換対を全て取り、共役の軌道の大きさで割った。次数十二の 1, 7, 28 個は公式からの計算である。スタックへの降下と滑らかな切断での閉路は本文で証明する。

## 導来同値から標準列を得る

[一般点](../../sections/derived_generic_rank.tex)で全ての標準対象の像に共通のコホモロジー次数を選ぶ。心で右から左、左から右と[二重双対](../../sections/derived_bidual.tex)を取る。階数一の対象の数値を四連続項で $(1-a-b-c,a,b,c)$ と書くと、各項の次数が $0,-1,-2,-3$ のとき二次の差は
$(a+2b+3c)^2-a-4b-9c$ である。反標準方向へ $n$ 回動かすと、Euler数の補正はこの値の $4n+2$ 倍である。

```sh
python3 computations/verify_derived_bidual.py
python3 -m unittest discover -s tests -p test_derived_bidual.py
PYTHONPATH=computations python3 - <<'PY'
from verify_derived_bidual import defect, line_ideal, tilt
print(defect((-1,-2),(2,-1)),defect((-1,-2,-3),(3,-3,1)))
print(line_ideal(4),line_ideal(8))
print(tilt())
PY
```

直線と点のイデアルの二次の差はそれぞれ 2 と 0 である。直線のイデアルでは 4 捻りへの射と第一拡大は 35 次元と 12 次元である。単項式を使って二生成の表示の階数を求める。反転の二次中心二つで割った商では、傾けた心の数値 $(a,d)$ を二位置で $(a,d-2a)$ に送る行列を照合する。

有界性の証明は[正規元と二色](../../sections/derived_negative_sections.tex)、[種数一曲線と十七成分](../../sections/derived_curve_sections.tex)にある。数値と一般点での単射を組み合わせると、[二重双対で得られた標準対象間の射](../../sections/derived_all_components.tex)が全ての次数で戻る。Walsh同値稿が引用するMizunoの定理はこの証明の入力には使わない。存在の含意の初出性を主張しない。

## 曲線と点を除く心と、点対象どうしの拡大

[Hilbert多項式の次数](../../sections/derived_filtration.tex)で定義した導来圏の部分圏を使う。[切断三角による障害の上界](../../sections/derived_divisorial.tex)から、アーベル圏同値とシフトを除いた後の差を一次元以下に限定できる。この取り方は[合成と両立](../../sections/derived_functorial.tex)する。

```sh
python3 computations/verify_derived_points.py
python3 -m unittest discover -s tests -p test_derived_points.py
PYTHONPATH=computations python3 - <<'PY'
from verify_derived_points import move, normal_pair, pairing, extensions
p=(1,1,0,0)
print(move(p),move(p,-1))
for k in (2,3):
    q=normal_pair(0,1,k)
    print(q,pairing(p,q),extensions(p,q))
PY
```

[数値格子](../../sections/derived_lattice.tex)では標準列の移動、Serre関手、長さ一の球面捻りの行列を照合する。[点の拡大](../../sections/derived_rigid_points.tex)では $x_i x_j=q_{ij}x_j x_i$ とし、$i<j$ の六個の係数を辞書式順に $2,3,5,7,11,13$ と取る。辺 $01$ の比が1の点では四位置の戻りが $308/15$ であり、第三拡大が残る相手の比は $15/308$ になる。法方向の二つの相手については対辺の縮約の階数も第一拡大の次元も1である。四頂点と各辺上の四点の全順序対で、拡大を直接解き、縮約による式と比較する。

## 一点の反復拡大から読む七点と四面体

[第一自己拡大が三次元の点](../../sections/point_completion.tex)で、組成因子がその点だけの対象を取る。根基の三乗が零の部分圏から、[拡大の積と三生成部分](../../sections/point_third_order.tex)が得られる。全ての一次拡大の平方が零となる点の存在は、十七成分を通じて [S(2,3) の判定](../../sections/point_plane_seven.tex)になる。そこでは根基の四乗が零の部分圏から平面の葉層と固定因子が戻る。ほかの三生成部分では、三次で消える補正がある。

```sh
python3 computations/verify_point_completion.py
python3 computations/klein_geiser.py
python3 -m unittest discover -s tests -p test_point_completion.py
PYTHONPATH=computations python3 - <<'PY'
from verify_point_completion import plane, ribbon
from klein_geiser import bitangents, orbits, conjugation
print(plane()[1])
g=bitangents(29,16)
rows=orbits(g)
print([(n,m) for _,n,m,_ in rows],conjugation(g,rows))
print(ribbon(-1,2,-2))
PY
```

三文字の可換と反可換の場合に、六次未満で切った局所代数で各層の次元が $1,3,6,10,15,21$ になることを有理数上の行消去で照合する。巡回する二乗の補正は前者で三次に残り、後者では三次までで消える。

[Klein 四次](../../sections/point_klein.tex)が分岐曲線になる例は $(y^2,z^2,x^2)$ から作れる。曲線を保つ対合を円分多項式で検算し、区別できる28本の双接線上で三置換を求める。許容な七本組288個の軌道長は $8,168,56,56$ で、最後の二類を複素共役が交換する。これらは同じ分岐四次と互いに異なる導来圏を持つ。

[四面体と二重直線](../../sections/point_quantum.tex)では根基の三乗までで十分である。二重直線の端で補空間と基底を変えても、実際の関係式の積から閉路の倍率と二つの加法的な貼合せの比が得られる。最後の例でどちらも $-1$ となり、二成分との交叉に当たる。

## 一点を指定した Cayley 八点と固定因子

[射影三空間の基点スキーム](../../sections/plane_cayley.tex) と被約孤立点一つで
S(2,3) の無標識圏を全域で分類する。固定直線側で平面の零スキームだけから消えた母数も戻る。
[正次元の基点での再指定](../../sections/plane_cayley_poles.tex) は
固定直線の場合に射影直線の四点のうち無限遠点を選び直す操作である。
固定二次曲線では取り替えによって圏は変わらない。
[指定点に対する標準平面](../../sections/plane_cayley_central.tex) を
二次曲面の一成分とできることが三次曲面鉛筆型との交叉を特徴付ける。

```sh
python3 computations/plane_cayley.py
python3 -m unittest discover -s tests -p test_plane_cayley.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley import affine_orbits
print(affine_orbits((0, 2, 4)))
PY
```

### 偶シータ標数と八つの圏のデータ

滑らかな [判別四次と二十八辺](../../sections/plane_cayley_theta.tex) から
[二重平面の類の制限](../../sections/plane_cayley_theta_restriction.tex) で全シータ標数を得る。
[頂点の六次曲線](../../sections/plane_cayley_theta_vertex.tex) は一点を忘れた Cayley 八点の
偶シータ標数を与える。一つの偶シータ標数の上で八点に対称群全体が作用し、
[六点で二重となる五次変換](../../sections/plane_cayley_theta_walsh.tex) で平面を取り替える。
Walsh の十六の線型系の八対が、この一つの八点の頂点に対応する。曲線の自己同型があるときは同一視を行う。

```sh
python3 computations/plane_cayley_theta.py
python3 -m unittest discover -s tests -p test_plane_cayley_theta.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_theta import lines
print([lines()[0, i] for i in range(1, 8)])
PY
```

### 例外束とその射影化における最小切断

七点の圏から [次数二の del Pezzo 曲面と階数二の例外束](../../sections/plane_cayley_bundle.tex) を得る。
非分裂拡大の行列式に反標準類を足すと、七点への吹下げが定まる。
[直線束での捻り](../../sections/plane_cayley_bundle_twist.tex) を許すと偶シータ標数に戻る。
[二次曲面上の直線族](../../sections/plane_cayley_bundle_lines.tex) はその射影化であり、
[法束の次数が最小な切断](../../sections/plane_cayley_bundle_sections.tex) が八点を復元する。

```sh
python3 computations/plane_cayley_bundle.py
python3 -m unittest discover -s tests -p test_plane_cayley_bundle.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_bundle import plane_groups, minimal, inner, K
g = next(iter(plane_groups().values()))
d, lines, divs = minimal(g, 0)
assert [inner(K, m) for m in lines] == [0]*8
assert all(inner(d, e) == -1 for (i, j), e in divs.items() if i == 0)
PY
```

### 反標準像に含まれる平面からの復元

上の射影直線束から [二十八節点の三次直線複体](../../sections/plane_cayley_fano.tex) へは小解消になる。
[平面の二種類](../../sections/plane_cayley_fano_planes.tex) から点を通る直線族を識別する。
[七平面を通る条件](../../sections/plane_cayley_fano_seven.tex) で行列式を強制し、
[一平面を指定した Fano 三次元多様体](../../sections/plane_cayley_fano_category.tex) から圏に戻る。
逆定理では滑らかな四次元二次超曲面上の整な三次切断、特異点の有限性と
平面が七つ以上あり、全ての平面のどの二つも一点で交わる条件を使う。

```sh
python3 computations/plane_cayley_fano.py
python3 -m unittest discover -s tests -p test_plane_cayley_fano.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_fano import CUBICS, conditions, octad, rank
rows = [r for p in octad() for r in conditions(p)]
assert len(CUBICS) - 6 - rank(rows) == 1
PY
```

### 三次対合のグラフと八つの商特異点

[三次対合](../../sections/plane_cayley_graph.tex) は頂点の種数三の六次を吹き上げると正則になる。
[滑らかなグラフの抽象同型類](../../sections/plane_cayley_graph_cover.tex) から、
ネフ錐の二辺を交換し有限個の固定点を持つ対合と八点を復元する。
[商三次元多様体](../../sections/plane_cayley_graph_quotient.tex) においても商の滑らかな部分の普遍被覆で戻れる。
[八特異点の吹上げ](../../sections/plane_cayley_graph_flop.tex) が二十八節点のもう一方の小解消である。

```sh
python3 computations/plane_cayley_graph.py
python3 -m unittest discover -s tests -p test_plane_cayley_graph.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_graph import X, involution, equations
from sympy import Matrix
assert (equations(X)*Matrix(involution())).expand().is_zero_matrix
PY
```

### 平面七点型の圏と楕円八次被覆型の圏の入射

[商の超平面切断](../../sections/plane_cayley_reye.tex) を二十八本のフロップで移すと、
偏極に標準束を加えた Reye 合同が得られる。
[二十八節点を通る線型系](../../sections/plane_cayley_reye_divisor.tex) は八平面から一意に決まる。
滑らかな Enriques 曲面では、二十八点での吹上げが次数二の del Pezzo 曲面に
次数六で写り、分岐因子は反標準類の二十倍である。
[両側の切断の対応](../../sections/plane_cayley_reye_incidence.tex) で、滑らかな判別四次を
持つ平面七点型と、点対が有限な反転の反対階数六を結ぶ。
[選択の空間](../../sections/plane_cayley_reye_fibres.tex) では自己同型による同一視を行う。
この入射は二圏が同値となる条件ではない。

```sh
python3 computations/plane_cayley_reye.py
python3 -m unittest discover -s tests -p test_plane_cayley_reye.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_reye import K, add, plane_groups, edges
g = next(iter(plane_groups().values()))
assert add(*edges(g).values()) == tuple(14*x for x in K)
PY
```

### 八点が重なる場合の商と反転側の全域

[三次元の商](../../sections/plane_cayley_degenerate.tex) では、固定点が有限なら
[偏極と二重被覆](../../sections/plane_cayley_degenerate_dual.tex) が抽象スキームから決まる。
[被覆の二束の一意性](../../sections/plane_cayley_degenerate_unique.tex) を超平面切断に帰着すると
一点を指定した商から七点の圏を復元できる。
[反対階数六の全圏と有限な基点の全退化](../../sections/plane_cayley_degenerate_fibre.tex)
を結ぶ。有限射の指定点でのエタール性を要し、ほかの点での分岐は許す。
基点が正次元なら一つの二次式の追加で基点自由にはできない。

```sh
python3 computations/plane_cayley_degenerate.py
python3 -m unittest discover -s tests -p test_plane_cayley_degenerate.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_degenerate import fibre, ranks
print([p for p, k in zip(fibre(), ranks()) if k == 3])
PY
```

### 平方を加える写像と三次式の停留点

基点を避ける標準平面の平方を網に追加すると、反対階数六の圏が選択なしに決まる。
[逆像](../../sections/plane_cayley_critical.tex) は平方の無限遠平面を外した
二次写像のヤコビアンの停留点であり、ヤコビアンの値が零のものは除く。
[一般の停留点](../../sections/plane_cayley_critical_eight.tex) は相異なる八点で、
[射影同型を許しても八つの圏](../../sections/plane_cayley_critical_group.tex) がある。
これは個々の圏を表示する Cayley 八点の内部で印を替える操作と区別する。

```sh
python3 computations/plane_cayley_critical.py
python3 -m unittest discover -s tests -p test_plane_cayley_critical.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_critical import sample
basis, poly, value = sample()
assert poly.is_sqf and poly.gcd(value).degree() == 0
PY
```

### 八重対応の置換群

[一般の勾配写像の単純分岐](../../sections/plane_cayley_monodromy.tex) と
[無限遠の双対曲線](../../sections/plane_cayley_monodromy_dual.tex) を使う。
二つの分岐面に共通の成分がないので、停留点の方程式へ引き戻しても
[全対称群](../../sections/plane_cayley_monodromy_eight.tex) が残る。

```sh
python3 computations/plane_cayley_monodromy.py
python3 -m unittest discover -s tests -p test_plane_cayley_monodromy.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_monodromy import forms, collision
assert forms().det() != 0 and collision() == (0, 0)
PY
```

## 七点の重なり、弦と射影直線の力学系

非被約な七点でも [平面対合](../../sections/plane_chord.tex) の一般点とその像を結ぶ弦から三次の網と七点が戻る。対合の次数から被約な固定曲線の総次数を引いた差が2であることが正確な像である。射影共役と双有理共役を区別する。

```sh
python3 computations/verify_plane_dynamics.py
python3 -m unittest discover -s tests -p test_plane_dynamics.py
PYTHONPATH=computations python3 - <<'PY'
from plane_geiser import x, y, branch
from verify_plane_dynamics import chord, noncurvilinear
for f in [(x*x,y*y,x*y),(x*x,y*y,0)]:
    print(noncurvilinear(f),branch(f),chord(f)[:2])
PY
```

[分岐四次が非被約の場合](../../sections/plane_dynamics.tex)は埋込み次元2の点が一意で、そこからの射影で四つの場合に分かれる。例の二組は同じ二乗写像を与えるが、残りの二次曲線が滑らかか二直線かで区別され、対合の次数も3と2で異なる。

[中心と軸の衝突](../../sections/plane_dynamics_harmonic.tex) から二直線一二次式の成分を、[対数微分の極](../../sections/plane_dynamics_log.tex) から四直線の成分を判定する。[二次と三次の鉛筆、例外型](../../sections/plane_dynamics_pencils.tex) では、既存の例外の有限表と中央二類を全てのアフィンチャートで検査して十一類を得る。コードの table_entry は本文の例外代表用であり、力学系の一般の分類と交叉条件は本文で証明する。

## 二重平面、階数一の層と許される分岐四次

平面七点型の可換な一類を除く全域で、[二重平面とその上の層](../../sections/plane_spectral.tex) による同値な分類がある。被覆が非被約でも、一般点で自由階数一であり直像が接束の $-1$ 捻りになる層を使う。被約な分岐では、[解消上の直線類](../../sections/plane_ade_surface.tex) を [重なりのある七点](../../sections/plane_ade_inverse.tex) に戻すことができる。

```sh
python3 computations/ade_geiser.py
python3 -m unittest discover -s tests -p test_ade_geiser.py
PYTHONPATH=computations python3 - <<'PY'
from ade_geiser import enumeration
for r in enumeration():
    if r.types in (('A1',),('A6',),('E6',)):
        print(r.types,r.total,r.weight,r.histogram)
PY
```

[全表](../../sections/plane_ade_count.tex) の個数は分岐四次の射影自己同型で割る前の値。例えば節点一つでは相異なる七点が80通り、長さ2の点を持つものが96通りで、[平滑化での合流](../../sections/plane_ade_limits.tex) を込めると256通り。$A_6$ では長さ $4,3$ と長さ $7$ が各一通りで、合流を込めると36通り。$E_6$ は像に入らない。全表の各行は根の部分系で分類し、与えられた曲線には例外曲線の図と直線成分数を使う。

## 七次の全域と純平方・反転の共通部分

七次の圏の種数五の標準曲線は、[滑らかな種数一曲線または五種類の節点の輪](../../sections/septic_elliptic_pencil.tex) 上の二重被覆である。商曲線と次数四の線束と非自明二捩れを残すと、[Sklyanin型と楕円八次被覆型の交叉](../../sections/square_picard.tex) を分類するデータが戻る。これは七次の圏から別の成分の圏への全射である。

```sh
python3 computations/septic_elliptic.py
python3 -m unittest discover -s tests -p test_septic_elliptic.py
PYTHONPATH=computations python3 - <<'PY'
from septic_elliptic import from_chart
from septic_category import key
from septic_inverse import ordered_edge
for seed in ["0101110","0101010","0001101","0101001","0001001","0000001"]:
    z = tuple(map(int, seed+"1"))
    data = from_chart(z)
    print(seed, data.profile(), data.category_key() == key(ordered_edge(z)))
PY
```

[八係数](septic-inverse.md) の順で入力する。二つの二元二次形式の判別因子について零点の重なりを検査し、商の節点数と各成分の次数を返す。二節点でも二次曲線二本の場合とねじれ三次と割線の場合がある。最後の列は [許される切断](../../sections/septic_elliptic_system.tex) から平方根の座標を加えた [二重被覆と二点による逆構成](../../sections/septic_elliptic_inverse.tex) を、元の六関係からの復元と比較する。

二捩れで移り合う二点を動かすと、[楕円曲線上では非自明なトーサー](../../sections/septic_elliptic_fiber.tex)、[輪の各成分では自明な束](../../sections/septic_elliptic_cycles.tex) になる。上の最後の例で末尾の1を0に変えると四角形の向かい側の辺全体で切断が消え、調和六直線型との交点になる。

## 七次で二点を忘れた種数五曲線

滑らかな曲線に対して、[楕円対合と印](../../sections/septic_bielliptic_marks.tex) を調べると、双楕円七次曲線型の圏を与える組が分かる。粗モジュライの [五次元の像の正規化と四枝](../../sections/septic_normalization.tex) によって同じ曲線の上の圏の数を枝の数として読める。

```sh
python3 computations/septic_marks.py
python3 -m unittest discover -s tests -p test_septic_marks.py
PYTHONPATH=computations python3 - <<'PY'
from septic_marks import examples, marks, rational_lift
for name, L, Q in examples():
    if name.startswith("triangle"):
        keys = {rational_lift(L,Q,k).category_key() for k in marks(L,Q)}
        print(name, len(keys))
PY
```

上の計算ではまず商が滑らかな楕円四次となる七例について、分岐の単純性、楕円対合の数と、指定した一つの対合に対する印の数を調べる。二つの [三角形](../../sections/septic_bielliptic_triangle.tex) の例は各三類を与える。次に [五点配置](../../sections/septic_humbert.tex) と [三組の六点](../../sections/septic_bielliptic_six.tex) に対して、点数、射影安定群の位数、軌道数、各軌道の長さを出力する。五点なら一点と残りの分割を選ぶ十五通り、六点なら一点を選ぶ六通りが対象である。空の場合を除く全ての枝数 $1,2,3,4,5,6,9,15$ が現れる。

## 七次で標準曲線に節点がある場合

[極と二重被覆](../../sections/septic_stable.tex) は安定な標準完全交叉全体で使える。極の条件は、曲線外の点で三二次式を極化して得る一次式の張る空間が一次元という条件である。[第二の極](../../sections/septic_stable_reflections.tex) があれば、圏が存在する限り分岐切断は二捩れで不変であり、極は三つまたは五つになる。五つのときは [五点のうち単純な一点](../../sections/septic_stable_humbert.tex) を指定する。

極が三つなら商は [三角形と被約二次曲線](../../sections/septic_stable_triples.tex) となり、各辺が相異なる二点で交わる場合に [頂点でない一交点](../../sections/septic_stable_conic.tex) を指定する。二次曲線が二直線に割れる場合も同じである。[二本の楕円曲線を四点で貼る場合](../../sections/septic_stable_lines.tex) に最大六類となる。全体の [空でないファイバーの個数](../../sections/septic_stable_fibers.tex) は 1,2,3,4,6 である。これは実際に AS 条件を満たす印の数を同型で割ったものである。

```sh
python3 computations/septic_stable.py
python3 -m unittest discover -s tests -p test_septic_stable.py
PYTHONPATH=computations python3 - <<'PY'
from septic_stable import conic_orbits, examples, net, orbits
a,b = examples()[0]
print(net(a,b))
sizes = {len(orbits(a,b)[1]) for a,b in examples()}
sizes.add(conic_orbits((-1,1),(-2,2)))
print(sorted(sizes))
PY
```

二直線を交点からの二つの方向で与え、二行を保つ三文字の置換と印の軌道を求める。有理数の例では、四、六、八節点での接空間上の二次形式の階数も検算する。三式に関して同時に自己共役な作用素の空間の次元は4となる。これは二変数の部分での一つの倍率と三つの極の各倍率で尽きる次元である。

## 七次の安定な極限と四次元のPrym

[印を広げた空間](../../sections/septic_branches.tex) を [滑らかな枠付き母数](../../sections/septic_branches_normal.tex) で作る。これは像の正規化の開部分で、標準曲線が整なら [全ての枝](../../sections/septic_branches_limit.tex) を含む。同じ成分の上で印の二点が単純な分岐点なら圏が戻る。二重零になる因子の一般点では、[楕円商を持つ種数三の超楕円曲線](../../sections/septic_branches_three.tex) の二組の点を貼る。[像は滑らかでも圏は残らない](../../sections/septic_branches_generic.tex)。安定曲線の [境界の重複度](../../sections/septic_branches_contact.tex) は印の外の二重零で1、楕円商の節点で2、印の二点の二重零で4である。

この最後の因子を通る [具体的な鉛筆](../../sections/septic_branches_pencil.tex) で、動く六点は楕円曲線の次数六の射のファイバーになる。[十二の消滅サイクル](../../sections/septic_branches_graph.tex) は反不変部分全体を張る。[モノドロミーのZariski閉包](../../sections/septic_branches_prym.tex) はPrymで全シンプレクティック群であり、非常に一般の種数五のJacobi多様体の自己準同型環は被覆対合で生成される。

```sh
python3 computations/septic_branches.py
python3 -m unittest discover -s tests -p test_septic_branches.py
PYTHONPATH=computations python3 - <<'PY'
from septic_branches import critical
h, _ = critical()
print(h.as_expr())
PY
```

二重零をほどいた超楕円八次式、固定部分の二次の値、動く六点の方程式と臨界値の十二次式を検算する。母数が零のとき消去に用いた座標は使えず、六次式の判別式の四次の因子は次数六の射の分岐に数えない。

## 七次の一般型曲面と次数八の判定

滑らかな標準曲線の範囲で、[四次元の偏極Prym](../../sections/septic_prym.tex) のシータの鉛筆を取る。[基底曲面](../../sections/septic_prym_base.tex) は四つの特異点を持ち、[射影接錐](../../sections/septic_prym_cones.tex) は同じ楕円四次となる。[解消](../../sections/septic_prym_resolution.tex) の上の [Gauss写像](../../sections/septic_prym_gauss.tex) で割線を記録し、対角以外の分岐から八点を得る。[原点を保つ偏極同型](../../sections/septic_prym_torelli.tex) はちょうど被覆同型から来る。

[双対四次元多様体を生成する種数五曲線](../../sections/septic_prym_degree.tex) の偏極次数は8以上で、等号がこのPrymを特徴付ける。曲線は平行移動を除いて一意である。解消の [Albanese像の類](../../sections/septic_prym_albanese.tex) から積偏極を復元し、[抽象曲面だけ](../../sections/septic_prym_surface.tex) から被覆が戻る。七次の圏にはさらに [二点の印](../../sections/septic_prym_category.tex) を付ける。曲面は不正則数5、幾何種数28、標準類の平方176の一般型曲面である。

```sh
python3 computations/septic_prym.py
python3 -m unittest discover -s tests -p test_septic_prym.py
PYTHONPATH=computations python3 - <<'PY'
from septic_prym import branch, cones, inverse
print(cones())
print(8*inverse(branch()[0]))
PY
```

Weierstrass三次上の二切断ずつの乗法で接錐の鉛筆を確認する。有限部分の三つの階数3の元に無限遠の一つを加える。具体的な八点から切断を復元し、一つの二捩れに対する四つの組を確認する。出力はこの二捩れでの組の個数で、曲線の全自己同型で割る前の値である。

## 七次の一般型曲面に載る種数七の曲線

Albanese多様体の楕円因子に送ると、八分岐点の二点和によって [合計112個の節点](../../sections/septic_bigonal.tex) が現れる。各ファイバーの対合で [種数七と種数三の二段の被覆](../../sections/septic_bigonal_fibers.tex) を得る。四節点では上の曲線は種数1と3または2と2の二成分となる。節点をほどく前の [反不変部分](../../sections/septic_bigonal_abelian.tex) は一定で、[正規化による同種写像](../../sections/septic_bigonal_lattice.tex) は [節点で重なる二点](../../sections/septic_bigonal_pairs.tex) の差を核に持つ。

[節点を選んで圏を指定する条件](../../sections/septic_bigonal_marks.tex) には、曲線上での差の位数と反不変切断の零因子を使う。非常に一般には二十八の同種なPrymが全て異なり、一つだけが印を与える。種数三の部分の [モノドロミー](../../sections/septic_bigonal_monodromy.tex) はZariski稠密である。

```sh
python3 computations/septic_bigonal.py
python3 -m unittest discover -s tests -p test_septic_bigonal.py
PYTHONPATH=computations python3 - <<'PY'
from septic_bigonal import examples
for _, mult, split in examples():
    print(4*sum(k*c for k,c in mult.items()), split)
PY
```

八点の偶数部分集合を補集合を除いて取り、交叉形式、二点差で張る部分群、偏極型と次数を調べる。最後の二例は楕円曲線の独立な二点と位数4の一点の生成する群での計算である。二つの自由な点をそれぞれ符号で対にするか、符号を変えて位数4の点を足して対にする。さらにその倍の二捩れで移して八点を作る。

## 全ての複比が次数二になる曲線

七点以上の有標射影直線のモジュライで、滑らかな配置を一般点に持つ曲線を取り、どの四点に忘れても次数2となることを課す。[各対の合流](../../sections/crossratio_curves.tex) は一回で、三点以上を両側に持つ境界は通らない。正の種数なら [楕円曲線の埋込み](../../sections/crossratio_elliptic.tex) に限る。[二点和の逆](../../sections/crossratio_inverse.tex) で全ての点を戻せる。[Hilbertスキームの開部分](../../sections/crossratio_deformation.tex) は滑らかで M₁,ₙ と同型である。

[番号を忘れた超楕円曲線の軌跡](../../sections/crossratio_hyperelliptic.tex) からも元の配置を戻せる。七次の八点では種数三、中央の十二点では種数五の軌跡を用いる。[二成分の圏](../../sections/crossratio_categories.tex) への逆は前者で平方根と二文字、後者で四乗根と微分を付ける。

```sh
python3 computations/crossratio_curves.py
python3 -m unittest discover -s tests -p test_crossratio_curves.py
PYTHONPATH=computations python3 - <<'PY'
from crossratio_curves import recovery
print(recovery([1,2,4,8,16,32,64,128],300))
PY
```

五点、六点の制約の階数と七点への両立を確認する。楕円曲線内の巡回部分群を使い、七、八、十二点での同時衝突と八点で二十八の合流点が全て異なる場合の両方を検算する。

## 動く射影中心と平面七点

正規化が有理で全複比が次数2のときは、[平面の点と直線](../../sections/crossratio_plane.tex) が戻る。全ての点が二次曲線に載ると [像は節点または尖点を持つ](../../sections/crossratio_singular.tex)。[整な平面三次からの構成](../../sections/crossratio_cubic.tex) がこれら二つの退化も含む。[Hilbertスキームの二つの開部分](../../sections/crossratio_integral.tex) は滑らかである。

七点のときは三点の衝突も許し、一部の四点への次数が1になる。境界への交叉数と六点に忘れる七つの射の条件で [被約七点と補助直線](../../sections/crossratio_seven.tex) を認識できる。[圏への全射のファイバー](../../sections/crossratio_seven_category.tex) は直線の選択を自己同型で割ったものである。

```sh
python3 computations/crossratio_plane.py
python3 -m unittest discover -s tests -p test_crossratio_plane.py
PYTHONPATH=computations python3 - <<'PY'
from crossratio_plane import conic_projection
print(conic_projection(), conic_projection(True))
PY
```

三点直線が零本から六本までの例を平面の圏の逆構成に通し、四点への三十五の射で固定因子を除いた次数を計算する。節点では二枝の微分、尖点では二次と三次の係数を二つの複比から取り、行列式が消えないことを確認する。

## 平面七点の圏を表す有標射影直線の空間内の曲面

[七点の爆発](../../sections/crossratio_blowup.tex) を、七点を載せた射影直線の空間と [その安定化](../../sections/crossratio_surface.tex) の両方に埋め込む。三点が共線なら、そのうち二点の境界に残りの点の例外曲線が入る。

- [標準類と境界の交叉表](../../sections/crossratio_lattice.tex) から、三対への分け方を使って七本の例外曲線を一意に決定する。
- [圏への逆構成](../../sections/crossratio_intrinsic.tex) で要る六点の二次曲線の検査は、七つの線束に非零切断がないことで判定できる。
- [曲面のHilbert開部分](../../sections/crossratio_strata.tex) では共線三点組を保つ変形が全てである。各組が次元を一つずつ下げる。

```sh
python3 computations/crossratio_surface.py
python3 -m unittest discover -s tests -p test_crossratio_surface.py
PYTHONPATH=computations python3 - <<'PY'
from crossratio_surface import projection_kernel
print(projection_kernel([(i*i, i, 1) for i in range(7)], (1, 1, 1)))
PY
```

交叉表だけから百五通りの表示の独立性と単模基底を検算する。零組から六組の例で共線条件の微分の階数と、各中心で射影を比較する一次方程式の解空間を求める。最後は七点も中心も同じ二次曲線上に置いた対照例で、解空間が二次元になる。

## 一つの有標楕円曲線を共有する七点の圏

[曲面を一つ固定](../../sections/crossratio_incidence.tex) すれば整な算術種数1の軌跡は反標準系。軌跡を固定すれば、番号付き曲面は三次への埋込みで決まり、除く点は滑らかな場合に28、節点で14、尖点で7である。

滑らかな場合に七点の配置空間で [全ての曲面の合併を閉じる](../../sections/crossratio_threefold.tex) と、この軌跡に沿って三重の [ただ一つの反標準因子](../../sections/crossratio_anticanonical.tex) が得られる。横断切断の [例外曲線](../../sections/crossratio_exceptional.tex) は自己交叉数が $-3$ の平面三次である。特異点集合から有標楕円曲線を戻し、[解消のAlbanese写像のファイバー](../../sections/crossratio_albanese.tex) を一つ指定して圏に戻る。

```sh
python3 computations/crossratio_threefold.py
python3 -m unittest discover -s tests -p test_crossratio_threefold.py
PYTHONPATH=computations python3 - <<'PY'
from crossratio_threefold import marks, normal_matrix, pt
print(marks, normal_matrix()[:, 2]/normal_matrix()[0, 2], pt(marks[2]))
PY
```

$y^2=x^3-2$ 上の点 $(3,5)$ の整数倍を使う。最初の六点の和は三倍、七点の和は零。次数3の二つの鉛筆が六点で補間でき、七点目で区別できる。次数2の射を $x$ として、七点での値から四次元の接方向を除き、極の位置を動かした法方向と平面三次の座標の外積を曲線上で検算する。

## 配置空間の反標準系と特異点の反復

[値を替えた個数と射の次数の和](../../sections/interpolation_flags.tex) を最小にする。最小値が $m$ 以下の場所を $W_m$ とすると、[局所方程式](../../sections/interpolation_slice.tex) は楕円曲線の割線多様体から得られ、特異点集合はちょうど $W_{m-1}$ となる。重複度は [割線の次数](../../sections/interpolation_degree.tex) で決まる。

- [奇数個の印](../../sections/interpolation_odd.tex) では反標準因子が一つ、[偶数個の印](../../sections/interpolation_even.tex) では半反標準系の鉛筆が得られる。どちらも [楕円曲線に沿う消滅次数](../../sections/interpolation_vanishing.tex) だけで決まる。
- 逆に因子または鉛筆の基底から出発し、特異点集合を反復して最後に滑らかな楕円曲線を取り出す。[横断切断の階数3の二次錐](../../sections/interpolation_branch.tex) が四つの平方根を区別する。八点では七次の圏の線束、十二点では中央の圏の三次偏極の二乗が戻る。

```sh
python3 computations/interpolation_pencil.py
python3 -m unittest discover -s tests -p test_interpolation_pencil.py
PYTHONPATH=computations python3 - <<'PY'
from interpolation_pencil import pencil
print(pencil(6)[2])
PY
```

$y^2=x^3-25x$ の相異なる八点と十二点で、四つの平方根とそれ以外の一つの束の評価行列式を調べる。全ての相補小行列式の積から張る空間の次元を求める。核から余核への微分の行列式を用いると、五つの二次項の階数は順に $3,3,3,3,4$ になる。最後の出力は十二点の場合のこの列である。

## 配置空間上の大域Poisson構造

七点以上を載せた射影直線の安定な配置空間で、[全ての大域双ベクトル](../../sections/pointed_poisson.tex) を求める。[Jacobi恒等式](../../sections/pointed_jacobi.tex) を満たすと、[三次方程式](../../sections/pointed_weierstrass.tex) が戻る。非特異なら [正則微分付き有標楕円曲線](../../sections/pointed_elliptic.tex) が戻り、微分の倍率の逆がPoisson構造の倍率に一致する。

[節点では巡回順序を持つ乗法群、尖点では順序を持たない加法群の組](../../sections/pointed_boundary.tex) を用いる。これらは全て [滑らかな楕円曲線からの極限](../../sections/pointed_smoothing.tex) である。対象は配置空間上のPoisson構造であり、圏の表示に伴う三次元空間上の括弧と区別する。

```sh
python3 computations/pointed_poisson.py
python3 -m unittest discover -s tests -p test_pointed_poisson.py
PYTHONPATH=computations python3 - <<'PY'
from pointed_poisson import boundary, recover
print(recover(boundary((2, 3, 2), 3)))
PY
```

三文字の平方から二文字の係数を解き、横座標が同じ二点を含む七点、八点、十二点で有標曲線を復元する。三対の交代差の核の次元、原点や切る位置への独立性、節点・尖点・零構造とJacobi恒等式を外れた例を検査する。

## 配置空間のPoisson階数と圏

滑らかな楕円曲線の場合は [Poisson構造の核](../../sections/pointed_kernel.tex) が補間の束の跡零自己準同型である。[階数表](../../sections/pointed_rank.tex) から零スキームが元の楕円曲線の軌跡そのものとなり、[シンプレクティック葉](../../sections/pointed_leaves.tex) は補間の束の同型類を固定した部分の連結成分である。

[最高外積](../../sections/pointed_casimir.tex) は奇数では反標準因子、偶数では鉛筆の微分を与える。零曲線の余法束への作用から正則微分の倍率まで復元する。[七次と中央への逆構成](../../sections/pointed_categories.tex) では、中央の微分はPoisson構造の直線上の線型汎関数となる。二点の一致する有限個の位置だけでこの直線は一意に決まる。

```sh
python3 computations/pointed_kernel.py
python3 -m unittest discover -s tests -p test_pointed_kernel.py
PYTHONPATH=computations python3 - <<'PY'
from pointed_kernel import rigidity
print(rigidity(12))
PY
```

同時に何対も一致する有標曲線の零点で、商を取る前の双ベクトルと余接空間の制約の両方を微分する。七点、八点、十二点で倍率と符号を検査し、八点と十二点で行列式の比がCasimir関数であることを確認する。最後は五十五個の係数に対する有限個の零条件の階数が五十四になる。

## 八点の分裂する葉と平面七点の圏

偶数個の印で [分裂する葉から一つ忘れる](../../sections/pointed_split.tex) と、奇数個の配置空間で一つの葉の開部分になる。補間の核を評価すれば忘れた値が戻る。[全ての葉の有理性](../../sections/pointed_rational.tex) も従う。

八点のときは [四つの閉包](../../sections/pointed_closures.tex) が楕円曲線で交わる。その一つから一文字を忘れると [七点の弱del Pezzo曲面](../../sections/pointed_octad.tex) から反標準写像が縮める曲線を除いた部分を得る。逆に [七点の圏と反標準曲線から八点目が決まる](../../sections/pointed_seven.tex)。復元した一点ともう一点に七次の条件を課し、二点を交換することで七次の圏に戻る。

```sh
python3 computations/pointed_split.py
python3 -m unittest discover -s tests -p test_pointed_split.py
PYTHONPATH=computations python3 - <<'PY'
from pointed_split import roots, split_test
print([split_test(q) for q in roots])
PY
```

四つの平方根の各々で一つの配置を作り、八通りの忘却の後に全ての位置を戻す。階数、四点分割と三点直線の対応、残った七点での六点の二次曲線の不在を検査する。例では階数は全て2で、一つが四節点、三つは滑らかな分岐四次になる。境界の共通楕円曲線での八通りの評価も調べる。[二次曲面の網](../../sections/pointed_net.tex) の被覆対合を行列の転置で計算し、[忘れる印の交換](../../sections/pointed_exchange.tex) を鏡映の積で計算する。共線三点組の本数が零から六の各例で、八通りの表示の間の全合成が直接の変更と一致することを確認する。

## 楕円曲線のChow形式と鉛筆のGrassmann多様体

[配置からのPoisson構造の延長](../../sections/pencil_poisson.tex) は一般に非退化で、最高外積は基点を持つ鉛筆の因子を切る。[葉](../../sections/pencil_leaves.tex) は非被約な基点の因子全体まで固定して得られる。零スキームは楕円曲線の対称積である。[逆形式の留数](../../sections/pencil_residue.tex) が微分を決め、[Chow形式から偏極を復元](../../sections/pencil_inverse.tex) できる。

[中央の六次元のモデル](../../sections/pencil_central.tex) では、十一個の基点の条件を指定して選んだ十二点目を戻す。三次偏極は零スキームのAbel写像のファイバーとして指定する。十二点目の変更はPoisson双有理写像で行う。

```sh
python3 computations/pencil_poisson.py
python3 -m unittest discover -s tests -p test_pencil_poisson.py
PYTHONPATH=computations python3 - <<'PY'
from pencil_poisson import affine_form
print(affine_form())
PY
```

五次の線束に対して $1+uxy,x^2-1$ が張る鉛筆を取る。十一点の評価で商を取る微分を有理関数体上で解き、六行の交代行列を得る。そのPfaffianは $u(1-576u^4)$ である。第二の切断の零は無限遠と $x=\pm1$ にある四点なので、ここで第一の切断を評価した積に一致する。別に十二点による計算との一致と、十二通りの忘却の逆を検査する。

## 標準曲線を含むK3曲面を全て戻す

[Wahl写像](../../sections/product_wahl.tex) の余核の双対を使う。
[二次式の二次の項](../../sections/product_extension.tex) まで一致するので、
[二つの線束](../../sections/product_rulings.tex) が順序を除いて決まる。
曲面は [二偏極の交点数](../../sections/product_ulrich.tex)、
曲線は [異なる非常に豊富な残余対](../../sections/product_residual.tex)
から積の中の完全交叉になる。[Picard群が二束で生成されるときの証明](../../sections/product_brill_noether.tex) と、以下の全切断での証明がある。

```sh
python3 computations/product_wahl.py
python3 -m unittest discover -s tests -p test_product_wahl.py
PYTHONPATH=computations python3 - <<'PY'
from product_wahl import POLAR, contractions, symmetric_forms, rank_test
print(len(list(contractions())), rank_test([*symmetric_forms(), POLAR.T]))
PY
```

[斉次Weylの切断](../../sections/product_nodes.tex) でSegreの36個の二次式を制限する。
三列の展開と転置から取った96個の関係式に、各二次式の変分として定数または一次式を代入する。
二次式の独立数、定数解の次元、一次解の次元、周囲の十六方向の微分の階数が
順に36、0、16、16になる。一次解では制限した二次式で割り、十六方向が
全ての条件を満たすことも検査する。標数零の上界を検算するための二素数での階数であり、
滑らかさや一般性をこの計算から推論しない。

## 種数十一の二点、二本のAbel曲線、次数六の鉛筆

[傾きと向井平方](../../sections/product_slopes.tex) で固定部分を除いた低次数の三切断と四切断を調べ、
[二つのBrill--Noetherスキーム](../../sections/product_complete_series.tex) を全ての滑らかな切断で決める。
[鉛筆の空間](../../sections/product_pencils.tex) は階数二の式で、
[過剰交叉と二十本の例](../../sections/product_excess.tex) によって正次元の場合も比較できる。

```sh
python3 computations/product_pencils.py
python3 -m unittest discover -s tests -p test_product_pencils.py
PYTHONPATH=computations python3 - <<'PY'
from product_pencils import maxima, weyl_test
print(maxima(3, 9)[1, 2], maxima(4, 10)[1, 3])
print(weyl_test(1013))
PY
```

傾き順の正の次数を足して20にする。必要な和に届くのは次数10と10の二項のみ。
二重平面の標本では小行列式で割った次数3、4、5の次元が19、20、20となり、
選んだ一次式の乗法は階数20、その逆と別の一次式の乗法の積には重複固有値がなく、
非対称の係数の乗法は階数10である。二十本と対称な十本の次数は本文で計算した。
特殊な切断で種数4、5が実現するとはこの計算からは言えない。

## 双対な種数六の曲線から反転の圏を作る

[対称な五式とその直交補](../../sections/product_duality.tex) から、
[次数四と六の対応](../../sections/product_correspondence.tex) と
[三点の和の二捩れ移動による交換](../../sections/product_triples.tex) ができる。
[同種写像](../../sections/product_isogeny.tex) は転置との合成が4倍であり、
二捩れ点を割ると [偏極付きの同型](../../sections/product_quotient.tex) になる。
一方の曲線の [ノルムでない因子](../../sections/product_norms.tex) は
反転の反対階数六で正規な商曲面を持つ圏と他方の曲線の切断を与える。

```sh
python3 computations/product_duality.py
python3 -m unittest discover -s tests -p test_product_duality.py
PYTHONPATH=computations python3 - <<'PY'
from product_duality import divisor_polynomials, norm_web, section
q, a, b, c, d = section()
print([f.degree() for f in divisor_polynomials([q, a, b, c, d])])
print(norm_web([q, b, 2*c+3*a, d-a]))
PY
```

有理数上の一つの五空間と直交補を使う。両切断の射影の五つの四次式と
Jacobianの二行二列小行列式の倍は法1009で七次の120次元を張る。
従って階数が二以下の射影点もなく、両切断とも滑らかである。
最初の式を除くと、二次式の倍は五次で56次元、行列式四次の微分の倍は九次で220次元を張る。
これで基点がなく、四次曲面も滑らかな例を得る。
一方、最初の座標点で消える四空間を取ると55と219に下がり、この点が基点である。

最初の式は二一次式の積である。両因子で消える直線では残り四式の評価の行列式が四点を切る。
各因子の平面で残り四式を消す対称行列の鉛筆では、行列式が三点を切る。
三つの多項式が重根を持たないことを有理数上で検算する。
格子の検査は半格子元の置換を伴うシンプレクティック写像の一つの標準例であり、
一般の同種性には本文の消滅サイクルによる証明を使う。

## 残余線型系を忘れるときの十七成分の比較

[切断の変形](../../sections/product_variation.tex) で枠を動かす写像の階数を見る。
[二平面の同定](../../sections/product_plane_condition.tex) は七次と平面七点に共通する。
[標本の明示](../../sections/product_witnesses.tex) に各関係の出典と五行の係数を、
[成分別の次元](../../sections/product_dimensions.tex) と
[切断を共有する圏](../../sections/product_common.tex) に幾何的帰結を記した。

```sh
python3 computations/product_variation.py
python3 -m unittest discover -s tests -p test_product_variation.py
PYTHONPATH=computations python3 - <<'PY'
from product_variation import samples, variation
data = dict(samples())
print(len(data), sum(3 if k == "W/B/negative" else 1 for k in data))
print(variation([f.T for f in data["septic"]]))
PY
```

順に四切断、五切断、十空間全体での微分の階数を法109で求め、標数零の下界とする。
十空間では自己同値群から上界を得る。四切断は全て24で最大。
五切断の階数は七次で29と十空間の30を下回り、他では十空間と等しい。
各下界は非空開部分で使い、特定の切断が滑らかかどうかをこれで判定しない。
同じ圏からの全ての切断が同じ像を持つという主張もしていない。

## 種数十一の平面切断を有理自己写像の二周期軌道として読む

七次と平面七点に共通する因子の一般点では、[二次曲線](../../sections/product_conic.tex) 上の
[二つの次数五の自己写像](../../sections/product_maps.tex) と四次式を使える。
[二周期の十組](../../sections/product_cycles.tex) はCoble曲面の平面模型の十節点に当たる。
鉛筆で動かすと [平面五次曲線](../../sections/product_quintic.tex) と
[種数十六の二重被覆](../../sections/product_periods.tex) を得る。
[二十点のモノドロミー](../../sections/product_wreath.tex) と
[次数190の判別式](../../sections/product_dynatomic.tex) は分岐と次数低下を区別する。

```sh
python3 computations/product_dynamics.py
python3 -m unittest discover -s tests -p test_product_dynamics.py
PYTHONPATH=computations python3 - <<'PY'
from product_dynamics import discriminant
print(sorted((int(e), f.degree()) for f, e in discriminant().factor_squarefree()[1]))
PY
```

二つの3行5列の整数行列は、二次曲線の上の三つの四次式の係数を昇冪順に与える。
二次曲線を $[1:x:x^2]$ として、二点を結ぶ直線を使った行列式と束の行列式を整数上で比較する。
平面五次の三偏微分の倍は法1009で十次の66次元を張る。
両端の二周期点の式は次数20で重根がない。
一般の二周期点の式の判別式は鉛筆の母数で次数190以下なので、連続する191整数での整数判別式から復元する。
重複度1、2、12で次数10、30、10に分かれる。
最初と最後は固定点の倍率が負一の条件と二つの五次式の終結式に独立に照合する。
固定点が無限遠になるときの共通最高次係数は先に割る。

## 平面五次曲線で二次曲線と平面七点の圏を読む

[次数十の基点のない鉛筆](../../sections/product_inverse_pencil.tex) の評価核の双対を取り、一つ負に捻る。
一つ負に捻った直線束に切断がなく、束の双対が直線上で切断を持つ条件に滑らかな二次曲線が含まれることが [認識条件](../../sections/product_restriction.tex) になる。
二つのファイバーを指定すると、一般にはこの二次曲線の次数五の二つの自己写像が戻る。種数十一にはほかに五次元の係数を残す。
[平面七点の圏への全補完](../../sections/product_lifts.tex) は四次元射影空間から二超平面を除いたもの。一般の五切断では圏同値で割っても [一般に一対一](../../sections/product_separation.tex)。
[三次曲面鉛筆型に入る十五点](../../sections/product_fifteen.tex) は五次曲線の平面切断と鉛筆の一ファイバーの和に線型同値で、一般には全て異なる圏を与える。

```sh
python3 computations/product_lifts.py
python3 -m unittest discover -s tests -p test_product_lifts.py
PYTHONPATH=computations python3 - <<'PY'
from product_lifts import central_matrix, minors, U
import sympy as sp
print([sp.Poly(f, *U).total_degree() for f in minors(central_matrix())])
PY
```

最初の計算は不安定な直線を一つの座標開集合で求める。逆順にした開集合を加え、残りの一点では階数5である。
次に前項の二つの切断と制限の核の三切断を発散零にし、六行五列の行列の五次の最大小行列式六つで中央の条件を課す。
無限遠を除外し、有理数上で消去して五次曲線上の長さ15、被約な長さ15、鉛筆の座標の冪の階数15を得る。
この標本の計算は、一般の圏が相異なることやモノドロミーの証明には使わない。

## 五次曲線のJacobi多様体と二つの鉛筆

滑らかな平面五次曲線を一つ固定する。平面の普遍商束の対称平方が [三倍シータ系の素因子](../../sections/product_theta.tex) を定める。
シータとの交わりは二点の和と二点の和の差全体で被約。[原点の接錐](../../sections/product_tangent.tex) は対称三行の行列式の二乗。
[一般点の線束から鉛筆を復元する定理](../../sections/product_jacobian.tex) は五次曲線の一般性を仮定しない。
平面切断の二乗で捻った次数十の束の五行の線型表示で [交代化の核](../../sections/product_alternation.tex) を取り、その対称な積の核が定める二次曲線を使う。
[四点を通る二次曲線の鉛筆](../../sections/product_bad_pencil.tex) と [次数七の射](../../sections/product_bad_pair.tex) が悪い部分の次元を抑える。
反転した線束は転置行列から得る。二つのファイバーの交換とは別に作用する。

```sh
python3 computations/product_theta.py
python3 -m unittest discover -s tests -p test_product_theta.py
PYTHONPATH=computations python3 - <<'PY'
from product_theta import presentation, recover
import sympy as sp
m = presentation()
a, b = (recover(x)[1] for x in (m, m.T))
print(sp.Matrix.hstack(a.reshape(9, 1), b.reshape(9, 1)).rank())
PY
```

前項と同じ標本で両方の交代化の階数は14、復元した二次式はともに非退化で互いに独立。
対角行列でカップ積を六つの平方の基底で計算すると、行列式の二乗との比は −65536 である。
検算は双有理性や全ての五次曲線についての証明から独立である。

## 二つの鉛筆から楕円八次被覆型の九つの圏へ

[共通の三次式](../../sections/product_cubic.tex) は五次曲線の束とその反転から得た二平面に制限して作る。
[Hessianのエタール二重被覆](../../sections/product_elliptic_cover.tex) は共通の三次式が消す二次式の網の中の特異な元の二因子を選ぶ被覆であり、これから三次式が戻る。
[二本の二次曲線の交わる四点](../../sections/product_frame.tex) で三次式を四つの立方の和にすると、束と五次曲線の族も、反転商も、種数十一の因子も [有理](../../sections/product_rationality.tex) と分かる。
二本を結ぶ鉛筆の三つの特異な元に対し、二つずつの差で [楕円八次被覆型の九つの圏](../../sections/product_reflection.tex) を得る。
第三行の三つは楕円曲線上の三角形の辺として [G₂ のWeyl群による商から逆構成](../../sections/product_weyl.tex) できる。
この構成は各成分の圏の間の対応である。異なる成分の一般の圏を同値とするものではない。

```sh
python3 computations/product_frame.py
python3 -m unittest discover -s tests -p test_product_frame.py
PYTHONPATH=computations python3 - <<'PY'
from product_frame import FIRST_Q, SECOND_Q
print([(r*FIRST_Q+s*SECOND_Q).rank() for r,s in [(-2,1),(3,2),(1,3)]])
PY
```

四係数 1, 2, 4, 7 は共通倍率を残した値である。
二つの二次式、四つの一次式から行列を作り、転置の前後で二次式と埋込みを有理数上で復元する。
五次、三次、Hessianの滑らかさは標数1009でJacobiイデアルが指定次数を埋めることから従う。
三つの特異な元はいずれも階数2である。四点の全置換で、六つの差のラベルが二元部分集合の作用と一致することも検算する。

## 同じ種数十一の曲線に七次の圏を持たせる

[一般の五切断を共有する七次の全補完](../../sections/product_septic.tex) では、二つの固有方向と比を一般に固定すると [三つの右辺の同じ方向だけを変える直線](../../sections/product_septic_projection.tex) を得る。
[十二次の式と十六の単純分岐](../../sections/product_septic_degree.tex) が直線の個数を決める。
[十二の楕円曲線](../../sections/product_septic_elliptic.tex) は一般に異なり、各々で [分岐切断の二次曲線](../../sections/product_septic_branch.tex) が圏を決める。
二つの固有方向と比を固定したこの範囲では重複はなく、一本ごとに周期一の点が二つある。
[種数十一の曲線を固定した後の群](../../sections/product_septic_monodromy.tex) も全対称群であり、補完の空間は既約六次元である。
固有方向と比を動かした全体の圏同値には七次の二点付き標準曲線の分類を使う。

```sh
python3 computations/product_septic.py
python3 -m unittest discover -s tests -p test_product_septic.py
PYTHONPATH=computations python3 - <<'PY'
from product_septic import projection, T, Z
import sympy as sp
p, q, f = projection()
print(p, q)
print(sp.degree(f, T), sp.degree(f, Z))
PY
```

有理数上で、四次分母と分子の互いに素なこと、無限遠を含む六つの二重極と十六個の有限分岐値を検査する。
同じ整数標本の z=0 で標数1009に落とし、長さ12の代数で二つの二行行列式から得る四次式の判別式が単元で、周期一の二根と分岐切断の係数も退化しないことを確認する。
楕円曲線の j 不変量の冪の階数12が十二の曲線を分ける。数値近似や根の順序付けは不要である。

### 三成分と四成分の四次曲線上の八点

[成分による共面条件](../../sections/octad_split.tex) を分けると、各成分上で次数零の [D5とD4の周期](../../sections/octad_split_roots.tex) が得られる。[高さの制約](../../sections/octad_split_height.tex) は四角形と一点に集まる四直線で異なる。

[二平面の四点変換](../../sections/octad_split_move.tex) は、同じ直線上の二点を中心に含むと分裂する側を交換する。[交線での特殊化](../../sections/octad_split_move_period.tex) で周期への作用が決まり、[残る座標](../../sections/octad_split_move_signs.tex) で変換の定義域が分かる。

[通常の変換だけで短縮できない配置](../../sections/octad_split_short.tex) は、位数二の閉路と位数四または二の一座標の場合に限る。[二対の選び方](../../sections/octad_split_short_pairs.tex) と [二鏡映の積の終点](../../sections/octad_split_short_product.tex) で、成分の変化と点の分離が決まる。

[射影後の六点からの積](../../sections/octad_split_double.tex) を用い、直線の上に射影の中心を取る場合も扱う。[二段の特殊化](../../sections/octad_split_double_limit.tex) と [二単項を心に戻す証明](../../sections/octad_split_double_heart.tex) により、残る三場合を全てアーベル圏で短縮できる。

[三成分の向き](../../sections/octad_five.tex) は交点の順序と除いた座標の符号を一緒に使う。[五座標の双対格子](../../sections/octad_five_lift.tex) を持ち上げると [D5周期による一対一対応](../../sections/octad_five_class.tex) が全位数で成り立つ。三角形では周期全体の反転を独立に課さない。

[四直線と三対性](../../sections/octad_four.tex) では、四角形の対辺が判別群の非零元を一つ決める。[二重互換による全ての平行移動](../../sections/octad_four_lift.tex) により [D4周期での分類](../../sections/octad_four_class.tex) が成立する。四重点では全ての三対性を使う。

[被約八点の全五型](../../sections/octad_all.tex) は有限大域次元の商を尽くす。[全ての被約商が一致する条件](../../sections/octad_all_constant.tex) は、各成分で冪写像となる環状の鉛筆である。[一元集合の全逆像](../../sections/octad_all_vertices.tex) は四角形で節点の像の複比を残す。

### 三成分と四成分の商を古典曲面に移す

[五点と四点の跡](../../sections/octad_trace.tex) に [重複度の条件](../../sections/octad_trace_lifts.tex) を課すと、三角形と四角形で偏極の差が有限位数なら [種数二と一の二重被覆](../../sections/octad_trace_curve.tex) が得られる。三重点では三角形の二点の持上げを忘れる。

[節点の接錐](../../sections/octad_quartic.tex) と [五次式からの逆構成](../../sections/octad_quartic_pencil.tex) で、上の種数二のデータは [次数四の del Pezzo 曲面と節点を持つ反標準曲線](../../sections/octad_quartic_branch.tex) に対応する。三角形では節点の一枝を指定し、三重点では枝を忘れる。

[三つの八項和](../../sections/octad_fricke.tex) と [三辺の判別式](../../sections/octad_fricke_triangle.tex) で、四角形の有限位数と四重点は [三角形付きの正規三次曲面](../../sections/octad_fricke_classes.tex) に対応する。[重根からの特異点](../../sections/octad_fricke_singular.tex) により、位数二の四角形でだけ D4 特異点を除く。

[五次から四次への極限](../../sections/octad_edge.tex) で、[節点からの射影](../../sections/octad_edge_projection.tex) の三次曲面は三角形を持つ三次曲面に退化する。[指定する辺](../../sections/octad_edge_limit.tex) は固有変換の極限の二直線のうち、枝の指定点を通らない方である。全ての四角形の有限位数の鉛筆をこう実現できる。

### 四重点での商の集合の全逆像

[四つの判別式](../../sections/octad_star.tex) は放物線または直線を描く。[平行移動の剰余類](../../sections/octad_star_affine.tex) と [平方根の曲線の中心](../../sections/octad_star_center.tex) を使うと、原点を通る直線以外では余分な三対性が消える。

[奇数の四つ組](../../sections/octad_star_fibres.tex) の交換まで許すと、[非可算個の共通部分](../../sections/octad_star_fibres_inverse.tex) だけで全ての商の集合が一致する。[一般値一、有限最大三](../../sections/octad_star_fibres_count.tex) で、直線の方向に和零の平方根を選べれば一母数族になる。

### 四角形での商の集合の逆像

[四つの有理関数](../../sections/octad_square.tex) に各辺の二点の比を記録する。[非可算個の商](../../sections/octad_square_orbit.tex) を共有すると、周期を持ち上げて得る曲線は可算群の一つの変換で一致する。除かれた値については同じ軌道の全ての持上げを調べる。

[平行移動の候補の有限性](../../sections/octad_square_inverse.tex) はトーラスの部分群を使う。分岐値と節点の像を補うと [全逆像](../../sections/octad_square_inverse_maps.tex) が得られる。[三母数となる唯一の集合](../../sections/octad_square_inverse_bound.tex) は一辺だけで二点の比が動く例から得られる。

[種数十七の順序付け](../../sections/octad_square_general.tex) では、直交する二つの半整数根の鏡映が誘導する二重互換を分岐値から排除できる。[一般の鉛筆](../../sections/octad_square_general_count.tex) は二束の差が四以上の偶数位数のときに二類、それ以外は一類に戻る。

### 環状曲線の共通の復元

[周期の曲線の有限性](../../sections/octad_cycle.tex) と [中間係数の冪](../../sections/octad_cycle_coefficients.tex) は節点のある整曲線から四角形まで共通である。零点と極、さらに一つの分岐値から [鉛筆の標的に残る自由度](../../sections/octad_cycle_cover.tex) は高々一と分かる。

[被約商の全逆像の自由度](../../sections/octad_cycle_fibres.tex) は八点の分配が 8、6+2、4+4、4+2+2、2+2+2+2 の順に最大 0、1、1、2、3 となる。6+2 と 4+2+2 では [被覆が動く場合](../../sections/octad_cycle_fibres_trinomial.tex) に [三項式](../../sections/octad_cycle_fibres_attain.tex) が現れる。

三角形では [二母数を残す三つの集合](../../sections/octad_cycle_extreme.tex) が、二点差の根、座標軸、四根の変動する三次元で区別される。ねじれ三次と割線では [全ての一母数族](../../sections/octad_cycle_extreme_secant.tex) が一つまたは二つの三項式から来る。

### 三重点と接線の鉛筆

[平均を引いた各組](../../sections/octad_tangent.tex) の大きさが異なると、周期曲線の中心は一意である。[点の和の傾き](../../sections/octad_tangent_lift.tex) が四点以上の組で戻るので、[ねじれ三次と接線では一類、三重点では一類または二類](../../sections/octad_tangent_residue.tex) になる。二類が戻る例では全ての被約値で個々の商の圏が同値である。

### 種数 145 と 2881 の被覆

三角形と割線での順序付き被覆では、[互換の固定点数](../../sections/octad_cycle_mark.tex) の差と [二つのアフィン鏡映](../../sections/octad_cycle_mark_reflections.tex) が組を混ぜる変換を排除する。[平行移動](../../sections/octad_cycle_mark_translation.tex) の可能性もなくなり、[一般の復元](../../sections/octad_cycle_mark_inverse.tex) では二束の差が四以上の偶数位数の場合だけ二類になる。

### 反転の被約商からどこまで復元できるか

[十一の型の表](../../sections/octad_summary.tex) は各被約商のアーベル圏だけを使う。一般の鉛筆から二類が戻るのは二束の差が四以上の偶数位数の場合だけで、この二類は母数を残しても同じ商を与える。特殊値では最大三母数の逆像があり、非被約曲線では集合は空である。

### 二つの中心元の共通商

[二つの Grothendieck 群](../../sections/octad_common.tex) から、単位成分の型、成分の数、重複度の最大公約数が戻る。[非被約の九表示](../../sections/octad_common_models.tex) で、これだけでは区別できないものを調べる。

[大域の二周期性に付く直線束](../../sections/octad_growth.tex) は特異点スキーム上で豊富である。二重成分の一般点での自由性から、[自己拡大が非有界で交叉拡大が有界な対象の数](../../sections/octad_growth_orthogonal.tex) に上限が得られる。

[四重直線の一次と二次の成長](../../sections/octad_growth_vertex.tex)、[埋込み次元三の点を加える構成](../../sections/octad_growth_vertex_modules.tex) により、[全ての非被約九型](../../sections/octad_growth_vertex_table.tex) を共通商の有界導来圏から復元できる。

[共通商の有界導来圏は抽象曲線](../../sections/octad_common_inverse.tex)、[アーベル圏は偏極曲線](../../sections/octad_common_inverse_heart.tex) と一対一に対応する。二成分では [単純対象の類](../../sections/octad_common_inverse_simple.tex) と完全複体の類で多重次数 (3,1) と (2,2) が区別できる。

### 一つの二次式商への包含が伝える二束の差

[共通商から増えた一次拡大](../../sections/octad_normal.tex) を表現する対象から、[完全複体の群に働く二移動](../../sections/octad_normal_action.tex) が戻る。[固定数値類のずれ](../../sections/octad_normal_difference.tex) は二束の差そのものである。

[動く因子への射影](../../sections/octad_normal_inverse.tex) を用いると、完全複体の同値が Picard 群の単位成分に誘導する同型は代数的である。非被約でも [共通商の心と二移動の群作用](../../sections/octad_normal_inverse_pair.tex) に残るのは曲線と順序のない二束の組である。

[線型行列因子分解からの三つの制限](../../sections/octad_restriction.tex) の初めはファイバー上の層をそのまま与える。[一つの有限部分圏](../../sections/octad_restriction_untilt.tex) と Euler 形式で傾斜前の心を取り出し、曲線とその上のファイバーをスキームとして復元できる。

[二つの部分圏と群の作用](../../sections/octad_diagram.tex) では二束の同時の二捩れを忘れる。[二つのファイバーの四関手](../../sections/octad_diagram_three.tex) では順序付きの二束が戻る。[全ての選択から図式を集めた集合](../../sections/octad_diagram_unmarked.tex) は、三次元の圏を反対階数 8 の全域で区別し、一つでも共通すれば一致する。

[節点の環の単純対象](../../sections/octad_simple.tex) は、動く直線束と節点で切った鎖からなる。[任意階数の排除](../../sections/octad_simple_complete.tex) には節点の両方向の射を使う。[二移動](../../sections/octad_simple_shift.tex) は鎖を固定する。

[両端の半安定極限](../../sections/octad_chain.tex) で同じ組の安定因子を貼ると一節点曲線または二本の環になる。[拡大による分割の復元](../../sections/octad_chain_ext.tex) は偏極の偶奇がどのように特異点に残るかを示す。

[直線束の単純対象と行列表示](../../sections/octad_vertex.tex) を同定し、[Walsh の特異曲線への二重被覆](../../sections/octad_vertex_cover.tex) を節点に延ばす。節点ごとの鎖の組は中心指標のファイバーになる。

[行列の層の次元比較](../../sections/octad_stack.tex) から、滑らかな楕円曲線と節点環では[共通商を種数一のスタック曲線の連接層](../../sections/octad_stack_curve.tex) で記述できる。安定化群の位数は節点に残る単純の数である。[有界導来圏](../../sections/octad_stack_torelli.tex) だけでは位数二の一節点と二本の通常の環を区別しない。

[重み零の枝に残る評価核](../../sections/octad_contract.tex) を使うと、楕円型・乗法型に加え加法型でも三成分までの共通商は[一成分上の傾斜](../../sections/octad_contract_heart.tex) に移る。整曲線と多重次数 (3,1) では通常の心が得られる。

[縮約の生成束](../../sections/octad_perverse.tex) は二指標を持つ。[符号作用の商](../../sections/octad_perverse_local.tex) によって[加法型で三成分までの共通商](../../sections/octad_perverse_stack.tex) を記述する。粗曲線の尖点と接点の上にはそれぞれ四次と六次の二枝の特異点が来る。

[共通商の心と偶 Clifford 代数](../../sections/octad_clifford.tex) は偏極曲線を切り出す鉛筆で全域を扱う。[単純対象の表](../../sections/octad_clifford_fibres.tex) と[共通の根基があるときの平方零拡大](../../sections/octad_clifford_volume.tex) は非被約でも成立する。

[判別因子の根スタック](../../sections/octad_ribbon.tex) の標準束方向に平方零拡大を取ると、[四枝加法型と二つの非被約円錐](../../sections/octad_ribbon_cone.tex) の共通商になる。[四枝の単純は全て非完全](../../sections/octad_ribbon_orbit.tex) で、[頂点の像](../../sections/octad_ribbon_vertex.tex) は根スタック上の階数二の束である。

[四枝の複比](../../sections/octad_cross.tex) による安定層に対し、[矢の行列式が同じ複比の二次曲線](../../sections/octad_cross_conic.tex) になる。[三つの境界での二方向の拡大](../../sections/octad_cross_limit.tex) は二枝の対を入れ替えて得られる。

[反転の円錐の共通商](../../sections/octad_shear.tex) で二移動は全単純の同型類を固定する。[開集合での中心](../../sections/octad_shear_center.tex) に対しては、[二束の差を係数とする微分](../../sections/octad_shear_action.tex) が平方零方向に現れる。

[三つの平方根と射影表現](../../sections/octad_spin.tex) から[捻れたスタック曲線](../../sections/octad_spin_global.tex) を作る。一般階数二で残る[四重直線は元の曲線自身の捻れた同変圏](../../sections/octad_spin_double.tex) になる。

[捻りなしで孤立した単純の射影被覆](../../sections/octad_twist.tex) を使うと、[Brauer 類が不可欠な五型](../../sections/octad_twist_necessity.tex) を無標識で判定できる。一般点に安定化群を許しても、階数一の二次式がある場合は捻りを除けない。

## 動く八点の吹き上げ

[鉛筆のグラフを吹き上げた四次元多様体](../../sections/octad_total.tex) は特異な八点を含む全ファイバーを持つ。[反標準束の一意な平方根の基底](../../sections/octad_total_base.tex) は曲線と直線の積で、偏極差の逆が制限として残る。[二つの線織の一方だけが射になる](../../sections/octad_total_ruling.tex) ので鉛筆の底は内在的である。

[次数一の平面](../../sections/octad_total_inverse.tex) を縮めて [冪零構造を含むグラフと二束を復元](../../sections/octad_total_inverse_graph.tex) する。[反対階数八の全域で二つの抽象四次元多様体の非順序対が無標識の圏を分類する](../../sections/octad_total_inverse_category.tex)。一つの多様体から相手を構成でき、最小周期一のときちょうど両者が同型となる。

[八点の吹き上げの全次数の切断](../../sections/octad_halphen.tex) は二束の差の位数で決まる。[反標準束の平方根](../../sections/octad_halphen_ring.tex) の数値次元は三で、位数無限なら飯高次元は二。有限なら位数が基点自由になる最小正次数である。[反標準束自体の基点自由性で Walsh との交叉を判定する](../../sections/octad_halphen_walsh.tex)。

[有限位数なら像は二つの射影直線の積の錐](../../sections/octad_cone.tex) である。[一般の母線には八点を吹き上げた二次曲面と種数一鉛筆が現れる](../../sections/octad_cone_pencil.tex)。[唯一の多重ファイバーの重複度と一般ファイバーの指数](../../sections/octad_cone_index.tex) は偏極差の位数である。

[一線織を保った基本変換](../../sections/octad_switch.tex) は八点を通る八本の母線を縮め、二束を交換する。[二点が同じ母線にあれば鏡映を補う](../../sections/octad_switch_pairs.tex)。[線織の二重被覆上では二つの四次元多様体が双有理に対応する](../../sections/octad_switch_family.tex)。

[二つの線織を交互に使う](../../sections/octad_walk.tex) と、線織の底では偏極差だけ動き、交点格子では E₈ の根による平行移動になる。[有限位数で線織が戻ると種数一鉛筆の底は固定される](../../sections/octad_walk_base.tex)。[例外曲線を使った移動量](../../sections/octad_walk_translation.tex) は二つの線織の差で測れる。

[八点の E₇ の周期を E₈ に延長する表](../../sections/octad_roots.tex) を使うと、有限位数での [可約ファイバーの成分格子](../../sections/octad_roots_fibers.tex) と [一般ファイバーの Jacobi 曲線の有理点の群](../../sections/octad_roots_group.tex) が分かる。

[制限の消える根の壁は局所有限](../../sections/octad_chamber.tex) で、[有効性を保つ収縮](../../sections/octad_chamber_contraction.tex) によって [滑らかな反標準曲線付き有理曲面を全周期で復元する](../../sections/octad_chamber_period.tex)。法束の位数一と有限位数、根が消える場合も含む。

[反標準曲線の補空間のホモロジー](../../sections/octad_residue.tex) で、根基の積分の全体は法束で広げた格子となる。[法束が自明なら対数二形式の直線を保つ補空間の双正則同型から、元の組の代数的同型が従う](../../sections/octad_residue_inverse.tex)。

[多重ファイバーを局所的に替え](../../sections/octad_jacobian.tex)、[射影的な相対Jacobi曲面を得る](../../sections/octad_jacobian_projective.tex)。[法束が有限位数のとき補空間の双正則同型類は滑らかな一ファイバー付きのJacobi曲面で決まる](../../sections/octad_jacobian_period.tex)。[同じ解析的補空間の代数的実現](../../sections/octad_jacobian_lifts.tex) は巡回核の生成元と商周期で分類できる。

[二つの線織や八点の重なりを許す](../../sections/octad_norm.tex) と、[同種写像による八点の像の吹き上げが相対Jacobi曲面を与える](../../sections/octad_norm_image.tex)。[位数九以上では全ての有理楕円曲面と指定した滑らかなファイバーを得る](../../sections/octad_norm_lift.tex)。位数八での障害は零周期だけである。

[線織を動かすと周期の全延長を得る](../../sections/octad_rulings.tex)。[二つの集合に有理曲面と反標準曲線の組が無限個共通することと、八点の圏の同値は同値](../../sections/octad_rulings_inverse.tex)。[一組に対応する圏は高々百二十で、上限に達する](../../sections/octad_rulings_count.tex)。

[開曲面の双正則同型類の集合](../../sections/octad_analytic.tex) は商楕円曲線の上のE₇周期を復元する。[各位数の八点の圏への持ち上げ](../../sections/octad_analytic_cover.tex) と [解析的な集合の全像](../../sections/octad_analytic_moduli.tex) を参照。

[二つの母数を忘れた有理曲面の集合](../../sections/octad_union.tex) から [四次同種写像の例外](../../sections/octad_union_one.tex) も含めて [被約商の圏の集合と三次元の圏の候補を復元](../../sections/octad_union_three.tex) できる。

[商楕円曲線で八点の差を揃え](../../sections/octad_projected.tex)、[八点の像の軌跡とノルム偏極](../../sections/octad_projected_trace.tex) を得る。[軌跡と入射の正規化](../../sections/octad_projected_normal.tex) は元の被覆と同種写像に共通な巡回作用による商を与える。

[巡回基底変換で連結エタール被覆を得る条件](../../sections/octad_basechange.tex) と [特殊値を含む有限復元](../../sections/octad_basechange_inverse.tex) により、分解できない場合の開曲面の集合の全逆像が得られる。[一般の鉛筆で位数と逆像の個数を決める](../../sections/octad_basechange_count.tex)。

[偶ファイバーの本数](../../sections/octad_even.tex) と [巡回核の二捩れ条件](../../sections/octad_even_kernel.tex) から、[30節点四次三様体型との交叉を含む場合の七類の上界](../../sections/octad_even_bound.tex) を得る。

[二つの八重点](../../sections/octad_seven.tex) を使うと [次数二、四の基底変換の圏](../../sections/octad_seven_count.tex) と合わせて [同じ開曲面の集合を与える七類](../../sections/octad_seven_intersection.tex) が得られる。30節点四次三様体型との交叉はこのうち一類である。

[グラフのイデアルから二次関係を復元し](../../sections/octad_ambient.tex)、[Euler列で三次の合成を計算](../../sections/octad_ambient_euler.tex) する。[四つの束が三次元の圏の有界導来圏を許容部分圏として実現する](../../sections/octad_ambient_four.tex)。曲線もファイバーも非被約でよい。

[例外因子からの曲線の圏と相対例外対](../../sections/octad_relative.tex) に [変異](../../sections/octad_relative_mutation.tex) を施すと、[三次元の圏と共通商の圏による半直交分解](../../sections/octad_relative_inverse.tex) を得る。いずれも四次元多様体から作れる。

[自己入射的な隅を持つ代数の有界加群](../../sections/octad_glue.tex) と [線型分解の射の計算](../../sections/octad_glue_matrix.tex) により、[非被約な全ファイバーで二次式商を吹き上げに実現](../../sections/octad_glue_fiber.tex) した。三成分を残せば長さ八のスキームの埋込みも戻る。

[相対射の代数と各点への制限](../../sections/octad_sheaf.tex)、[有界連接加群による相対的な同値](../../sections/octad_sheaf_equivalence.tex)、[特異ファイバーへの制限の厚い生成](../../sections/octad_sheaf_special.tex) を区別する。

[有限射の双対性で第二の四矢を取り出し](../../sections/octad_rotation.tex)、[曲線の成分を変異して第二の偏極の評価を得る](../../sections/octad_rotation_gluing.tex)。[Gale双対の底上の同値](../../sections/octad_rotation_equivalence.tex) は重複したファイバーでも成立する。

[曲線の両側の変異を球面捻りで比較](../../sections/octad_spherical.tex) すると、[共通商の心には対角イデアルの変換による起点の移動](../../sections/octad_spherical_diagonal.tex)、[三次元の圏には全標準対象の一歩の移動](../../sections/octad_spherical_helix.tex) を得る。

[曲線への左随伴の二項](../../sections/octad_joining.tex) と [四項上の全ての矢と積](../../sections/octad_joining_arrows.tex) を求めると、[共通商への導来制限で三次元の圏と曲線の圏を貼る](../../sections/octad_joining_derived.tex) ことが分かる。

[七関係の片側の剛性](../../sections/octad_specialize.tex) と [中心元の直線](../../sections/octad_specialize_relation.tex) を使い、[四つの標準対象を比較](../../sections/octad_specialize_objects.tex) する。[吹き上げのファイバーへの制限は一つの二次式商への導来制限](../../sections/octad_specialize_functor.tex) に一致する。

[八点の曲面の Serre 関手](../../sections/octad_section.tex) と [整な四次曲線での反標準切断の一意性](../../sections/octad_section_unique.tex) を使う。導来同値の両方向で [共通商の像のコホモロジー](../../sections/octad_section_transport.tex) が対応する。

[点の逆像の有限長性](../../sections/octad_phase.tex)、[二移動と負の射による点の対応](../../sections/octad_phase_simple.tex)、[曲線上の束による検査](../../sections/octad_phase_bundle.tex) から、[全体の一シフトで共通商の心が戻る](../../sections/octad_phase_uniform.tex)。節点と尖点を含み、相手には整性を仮定しない。

[標準対象と八項の制限](../../sections/octad_torelli.tex) を比較すると、[制限の行列式がアフィン周期そのもの](../../sections/octad_torelli_period.tex) となる。[整な四次曲線の許容八点で導来同値とアーベル圏同値の存在は同値](../../sections/octad_torelli_class.tex) である。

[曲線外の単純](../../sections/octad_exact.tex) と [余分なコホモロジーの剛性](../../sections/octad_exact_rigid.tex) を調べ、[周期零の根から共面四点を作る](../../sections/octad_exact_wall.tex)。[全ての導来同値が全体シフトを除いて心を保つ条件](../../sections/octad_exact_criterion.tex) は周期零の根がないことである。

[零周期の正根を有限型とアフィン型に整理し](../../sections/octad_radical.tex)、[各変換でその符号が保たれる](../../sections/octad_radical_sign.tex) ことを使って、[指定した単純根を高さ二以下へ下げる](../../sections/octad_radical_descent.tex)。

[平面と二次曲線から全ての球面単純を実現](../../sections/octad_dynkin.tex) すると、[拡大グラフは無限位数なら有限型、有限位数ならアフィン型](../../sections/octad_dynkin_graph.tex) となる。[周期を固定する実根の鏡映は全て球面捻りで実現できる](../../sections/octad_dynkin_action.tex)。

[曲線外の単純の導来自己射代数の双対性](../../sections/octad_traceform.tex) から [Hochschild 鎖上の巡回和](../../sections/octad_traceform_cycle.tex) を計算し、[高次積を座標変換で全て消す](../../sections/octad_traceform_formal.tex)。

[拡大を捻り複体で移す](../../sections/octad_localmodel.tex) と [球面単純の各ブロックは前射影代数、孤立する等方単純の各ブロックは滑らかな曲面の一点](../../sections/octad_localmodel_blocks.tex) である。[周囲の曲面の中で生成する導来圏](../../sections/octad_localmodel_derived.tex) も決まる。

[必要な McKay 図形](../../sections/octad_mckay.tex) から、[位数が有限なら同変な曲面の原点、無限なら不変部分が零の部分圏](../../sections/octad_mckay_equivalence.tex) を得る。

[反標準環の局所化](../../sections/octad_open.tex) の [随伴次数環は曲線の束で記述できる](../../sections/octad_open_grade.tex)。有限位数で中心上有限なら [中心の特異点は周期零の根系の各因子と一致する](../../sections/octad_open_complete.tex)。

[無限位数では局所化の中心は体](../../sections/octad_symbol.tex) であり、[有限位数の随伴次数環の中心は商曲線の次数二の錐](../../sections/octad_symbol_cone.tex) である。滑らかな場合に [錐の負次数の二重導分と中心を消す導分](../../sections/octad_symbol_derivation.tex) を調べる。

[交換子の次数を下げる議論](../../sections/octad_filtered.tex) と [節点の平滑化](../../sections/octad_filtered_smoothing.tex) を合わせて [中心元を全て持ち上げる](../../sections/octad_filtered_finite.tex)。反標準環が中心上有限になるのは二束の差が有限位数のときに限る。

[中心の二重平面](../../sections/octad_centralmodel.tex) に [曲面の心を与える有限代数](../../sections/octad_centralmodel_order.tex) と [商曲線への巡回被覆を記録するイデアル](../../sections/octad_centralmodel_ideal.tex) が載る。

境界の [可逆両側イデアルを局所で一元にし](../../sections/octad_border.tex)、[滑らかな点では歪群環](../../sections/octad_border_regular.tex)、[節点では完備量子平面](../../sections/octad_border_node.tex) を得る。[中心の全特異点は境界と交わらない](../../sections/octad_border_result.tex)。

[中心上の射影加群の局所型](../../sections/octad_reducednorm.tex) と [被約ノルム](../../sections/octad_reducednorm_line.tex) を使う。[分岐上の補正が相殺する](../../sections/octad_reducednorm_euler.tex) ので、[中心が滑らかなら格子全体の周期が一致する](../../sections/octad_reducednorm_pair.tex)。

[固定した直線の逆像を用いる極限](../../sections/octad_markedcenter.tex) と [二つの構成の同時変形](../../sections/octad_markedcenter_family.tex) により、[有理二重点を含め反標準中心が周期の二重平面と一致する](../../sections/octad_markedcenter_result.tex)。

[有理二重点の上で分裂](../../sections/octad_residual.tex) し [境界では巡回代数](../../sections/octad_residual_cycle.tex) になる。[一般点の Brauer 類の位数と指数は偏極差の位数](../../sections/octad_residual_index.tex) である。

[剰余の一意性と被覆対合](../../sections/octad_brauerpair.tex) を使うと、[例外列を使わずにアーベル圏から復元できる](../../sections/octad_brauerpair_intrinsic.tex) [中心の二重平面と一般点の一つの Brauer 類で有限位数の八点を分類できる](../../sections/octad_brauerpair_class.tex)。

[一般ファイバーの導来圏の数値作用はガロア同変](../../sections/octad_generic.tex) に取れる。[推移性がアフィン方向を消す](../../sections/octad_generic_height.tex) ので、[一つの函数体上の導来圏が整な鉛筆と二束を復元する](../../sections/octad_generic_recover.tex)。

[函数体の指定も復元](../../sections/octad_unlinear.tex) できる。[相対部分圏の局所化](../../sections/octad_unlinear_restrict.tex) により、[三次元の圏、底上の相対部分圏、一つの一般ファイバーの導来圏は同じ分類を与える](../../sections/octad_unlinear_theorem.tex)。

[二頂点と両方の隅の曲線表示](../../sections/octad_fold.tex) に、[複数の中心元の同時持上げ](../../sections/octad_fold_lift.tex) を適用する。[中心は重複を許す全ての一次切断と可換](../../sections/octad_fold_reduction.tex) である。

[三次元の中心は重み付き二重被覆](../../sections/octad_threecenter.tex) で、[一般点の可除代数の指数は位数の二倍](../../sections/octad_threecenter_division.tex) になる。[有限代数の層による表示と無標識の圏からの復元](../../sections/octad_threecenter_sheaf.tex) は二つの頂点で同じ Brauer 類を与える。

[八点が相異なるときに反標準環と比較](../../sections/octad_threefiber.tex) し、[函数体上の導来圏を得る](../../sections/octad_threefiber_field.tex)。[底変更で指数が半減する条件](../../sections/octad_threefiber_index.tex) は八枚被覆の奇数枚の成分の存在である。

[全空間の正規性](../../sections/octad_fanopencil.tex) と[反標準写像](../../sections/octad_fanopencil_canonical.tex) から抽象多様体の鉛筆を読み、[基底曲線の吹上げで二重平面の平坦族を復元する](../../sections/octad_fanopencil_graph.tex)。位数二でのみこの吹上げはクレパントである。

[三つの局所表示での反射的加群の射影性](../../sections/octad_order.tex) と[余次元一での極大性](../../sections/octad_order_higher.tex) から、[一般点の森田同値が二重平面上に延びる](../../sections/octad_order_lattice.tex)。節点と有理二重点を含む。

[反射的加群の生成対象から心を構成](../../sections/octad_fanoclass.tex) し、[函数体上の二重平面とBrauer類](../../sections/octad_fanoclass_generic.tex)、さらに [抽象的なFano三次元多様体と一つのBrauer類](../../sections/octad_fanoclass_result.tex) による分類を得る。値域は構成の像。

[全ての切断での巡回表示](../../sections/octad_exceptional.tex) と[例外曲面での完備化](../../sections/octad_exceptional_generic.tex) から、[三次元の中心には素因子での分岐がなく、曲線の吹上げで一つ現れる](../../sections/octad_exceptional_result.tex)。全域に Azumaya 代数としては延びない。

[境界上の周期の偶奇](../../sections/octad_exponent.tex) と [Brauer類が消えるときの行列式](../../sections/octad_exponent_norm.tex) を使う。[八つの同変な因子](../../sections/octad_exponent_classes.tex) の存在と矛盾し、[三次元での位数と指数がともに `2m`](../../sections/octad_exponent_result.tex) と分かる。`m` 倍類は幾何学的一般ファイバーでは消える非零の二捩れである。

[奇数の分岐指数](../../sections/octad_unramified.tex) と [一般ファイバーの滑らかさ](../../sections/octad_unramified_stable.tex) で不分岐な二捩れを得る。[単純分岐では有限位数ごとに安定非有理](../../sections/octad_unramified_simple.tex) で、定数曲線の節点も許す。

[一般ファイバーからの上界](../../sections/octad_picbrauer.tex) を [八点の置換と Picard 群](../../sections/octad_picbrauer_lattice.tex) で評価する。[単純分岐で不分岐 Brauer 群全体が位数二](../../sections/octad_picbrauer_result.tex) となる。偶数位数で剰余と位数を固定しても二つの類が残る。

[完全線型系上で中心の斉次係数を求め](../../sections/octad_linear.tex)、[境界を固定した重み付き射影空間](../../sections/octad_linear_weights.tex) に移す。[周期と Weyl 群による一般次数の下界](../../sections/octad_linear_degree.tex) は滑らかな楕円曲線で `288m⁷` となる。

[次数の上界で基点を排除](../../sections/octad_weighted.tex) し、[長さ八の全因子の中心を E7 周期で求める](../../sections/octad_weighted_limits.tex)。[境界を保つ一般ファイバーの同型は全域に延びる](../../sections/octad_weighted_extension.tex)。

[関数体上の格子同型を置換に戻し](../../sections/octad_bare.tex)、[八枚被覆と巡回部分群、四次の束の剰余を得る](../../sections/octad_bare_recover.tex)。[抽象的な中心の同型判定](../../sections/octad_bare_converse.tex) は滑らかな楕円曲線で全対称群の場合に成立する。

[同じ中心を持つ圏の数](../../sections/octad_baremult.tex) と [被覆対合による符号](../../sections/octad_baremult_deck.tex) から、[巡回群の全生成元が実現される](../../sections/octad_baremult_generator.tex)。[全ての被約商で見えなかった差](../../sections/octad_baremult_example.tex) は不分岐な非零二捩れである。

[全 Picard 格子での周期を取った同種写像](../../sections/octad_abelian.tex) により [境界上での恒等を指定](../../sections/octad_abelian_mark.tex) できる。[始域の置換群と終域の Weyl 群で割る図式](../../sections/octad_abelian_quotient.tex) が中心の有限射になる。

[三つの根の条件の次数](../../sections/octad_nodalcount.tex) と[判別因子の重複度](../../sections/octad_nodalcount_discriminant.tex) より、[一般の鉛筆の全空間には `18m−8` 個の節点](../../sections/octad_nodalcount_threefold.tex) がある。八点の衝突での特異ファイバー十六個では全空間は滑らかである。

[二重平面の整格子](../../sections/octad_hthree.tex) と [節点の解消での不変部分](../../sections/octad_hthree_cycles.tex) により、[三次の二捩れと自由部分の交代形式](../../sections/octad_hthree_integral.tex) を八枚被覆から計算する。

[五十六本の例外曲線は種数 21 の曲線の二組](../../sections/octad_jac.tex) になり、[その対応は二点の和](../../sections/octad_jac_cylinder.tex) である。[解消の主偏極付き中間 Jacobi 多様体はもとの楕円曲線](../../sections/octad_jac_hodge.tex) で、[例外因子への制限が巡回同種写像](../../sections/octad_jac_boundary.tex) になる。

[任意の八枚被覆の二点の曲線](../../sections/octad_paircurve.tex) から [和の射の縮約成分を除いて相対標準写像を取る](../../sections/octad_paircurve_horizontal.tex)。[正値性が失われる四成分の場合は位数八の商で復元](../../sections/octad_paircurve_recover.tex) でき、分岐の仮定は要らない。

[算術種数 21 の曲線からの二つの次数 12 の射](../../sections/octad_twomaps.tex) に[曲面上の許容条件](../../sections/octad_twomaps_range.tex) を課す。[楕円四次の反転の全域で圏を分類](../../sections/octad_twomaps_class.tex) し、二対合の積から位数が戻る。

[二面体群による共通商](../../sections/octad_join.tex) は有限位数と単純分岐で [二十八本の双接線の交点写像](../../sections/octad_join_bitangent.tex) となる。[底への射も添えて中心の抽象同型類を分類](../../sections/octad_join_recover.tex) し、一般には一射で足りる。

[五次元のサイクルのノルム](../../sections/octad_prym.tex) は二束の差の負の三倍である。[一般の鉛筆で中間 Jacobi 多様体上の一点を巡回部分群に替えると中心が残る](../../sections/octad_prym_cyclic.tex)。[二倍と Brauer 剰余の二つの完全列](../../sections/octad_prym_residue.tex) で偶数位数の曖昧さを比較する。

[反転と Walsh の交叉での中心の変形](../../sections/octad_smoothing.tex) を二つの単純対象の間の隅で測る。[順序を替えると交代部分が符号を変え](../../sections/octad_smoothing_skew.tex)、[特異曲線上の二捩れ束で捻った切断の平方](../../sections/octad_smoothing_square.tex) が中心の二次変分となる。

[二移動の局所持上げ](../../sections/octad_normaltwist.tex) と [局所コホモロジーでの大域化](../../sections/octad_normaltwist_lift.tex) により [Walsh 内の法空間の射影化が特異楕円曲線のもう一つの鉛筆](../../sections/octad_normaltwist_normal.tex) になる。

[交代部分の平方を含む相対局所式](../../sections/octad_twonew.tex) から [交叉の吹上げ上の有限平坦二重被覆](../../sections/octad_twonew_blowup.tex) を構成した。一般の [二十八節点から三十節点への移行](../../sections/octad_twonew_thirty.tex) で追加の二点の極限を重複度込みで与える。

[単純の曲線への二つの逆転](../../sections/octad_axispair.tex) を使って、[一軸の二方向を二つの次数四の束で標識](../../sections/octad_axispair_zero.tex) する。[二次関係の因子の二枝と二節点が合流する四枝](../../sections/octad_axispair_quadric.tex) は接線が全て異なる。

[二節点上の単純を区別する被覆](../../sections/octad_nodegerm.tex) は [Klein の四元群のモノドロミー](../../sections/octad_nodegerm_pair.tex) を持つ。横断切片に [次数二と四の単純楕円特異点](../../sections/octad_nodegerm_stein.tex) が現れる。

[二対に分けた四つの合流方向から一軸方向を復元](../../sections/octad_germrecover.tex) できる。[四枚の被覆の芽と二束](../../sections/octad_germrecover_elliptic.tex) は互いに決まり、[射影化接錐上の捻った鉛筆を加えると圏を分類](../../sections/octad_germrecover_pencil.tex) できる。

[反転二捩れへの半安定退化](../../sections/octad_semistable.tex) は特異曲線と節点を順に吹き上げて作れる。[交換される二罫線](../../sections/octad_semistable_quadric.tex) が単純を分ける二重被覆を与える。[二つの成分の正規束](../../sections/octad_semistable_components.tex) は互いに逆となる。

[剰余と単純の指標](../../sections/octad_sides.tex) が一致するため [三次自由格子の二つの交代形式](../../sections/octad_sides_lattices.tex) は同じ楕円曲線上で逆符号になる。[補集合の三次群](../../sections/octad_sides_complements.tex) は位数四と二の巡回群で、四捩れの非分裂性には反転側の不分岐 Brauer 類を使う。

[境界の円周束](../../sections/octad_plumbing.tex) での比較から [近傍ファイバーの三次群](../../sections/octad_plumbing_fiber.tex) は反転側の補集合への制限で戻る。[生成元の極限](../../sections/octad_plumbing_class.tex) は反転側でも位数四で、偶数倍だけが解消全体に延びる。

[二節点から A3 への同時小解消](../../sections/octad_collision.tex) を作り、[合流四枝でも位数四の不分岐群](../../sections/octad_collision_order.tex) を得た。[抽象中心を固定した圏の分類](../../sections/octad_collision_classes.tex) では交叉の外で生成元を選び、交叉上では印を要しない。

### 可約な四次曲線の反標準切断と制限

[二本の二次式の余法線](../../sections/octad_conormal.tex) が対角上で偏極の差を二つ与える。
特異点の余分な核から構造層への射はない。[反標準切断は全許容八点で一意](../../sections/octad_conormal_unique.tex) になる。

[両側加群での切断](../../sections/octad_bimodule.tex) を比較すれば、任意の傾斜複体の
[制限の自己射複体と単位](../../sections/octad_bimodule_cone.tex) が、Serre 関手から定まる。

[相対的な乗法の比較](../../sections/octad_multiply.tex) では、単位を固定するため、単位の錐の導来テンソル冪を使う。
[反標準の場合](../../sections/octad_multiply_apply.tex) は負次数の消滅だけで高次の障害が全て消える。

[曲面の導来圏から曲線への制限を復元](../../sections/octad_perfect.tex) する。
[多重次数零の周期](../../sections/octad_perfect_period.tex) と代数群が残り、五つの根格子の型が導来同値で分離する。

[完全複体から有界連接複体への延長](../../sections/octad_singularity.tex) により
[節点の二つの枝](../../sections/octad_singularity_branches.tex) を特異圏の冪等完備化で比較できる。

[一方の枝だけを定数倍する自己同型の境界](../../sections/octad_orient.tex) は、出る側なら逆数、入る側ならその定数になる。
この差から [節点の置換とヤコビ多様体の符号](../../sections/octad_orient_degree.tex) が多重次数への作用を決める。

[組の平均で得る商の計量](../../sections/octad_signs.tex) と節点の向きを合わせる。
[三角形の第六の符号](../../sections/octad_signs_triangle.tex) と [四角形の対辺](../../sections/octad_signs_square.tex) が保たれ、導来圏の周期に余分な同一視は生じない。

[反転の許容八点の全導来分類](../../sections/octad_entire.tex) では五行とも無標識アーベル圏同値と導来同値が同じ周期を与える。
[被約商の集合](../../sections/octad_entire_set.tex) を導来同値類だけで取っても、復元の上限と例外は同じになる。

### 可約な曲線と一つの一般ファイバー

[組ごとの推移性](../../sections/octad_galheight.tex) により高さのずれが多重次数零の格子で消える。
[共通の符号とガロア同変な八点の対応](../../sections/octad_galheight_match.tex) は、曲線の成分と向きにも両立する。

[一般ファイバーの導来同値は関数体上の二束付き曲線と八点の同型](../../sections/octad_galcurve.tex) に等しい。
[定数でない平行移動](../../sections/octad_galcurve_degree.tex) は二枚の直線成分だけに現れ、二根の積または和で表せる。

[節点の像の交換](../../sections/octad_galcycle.tex) は二値が交互に並ぶ四角形に限られる。
[全辺の二根の積の逆数](../../sections/octad_galcycle_inverse.tex) が第二の候補を与え、[分岐値八つの例](../../sections/octad_galcycle_sharp.tex) で二類を実現する。

[加法型の一般ファイバーの全逆像](../../sections/octad_galadd.tex) では、一次係数の和が零になる直線だけを反転できる。
[二成分で一類、三重点で高々二類、四重点で高々三類](../../sections/octad_galadd_counts.tex) となり [上限は実現する](../../sections/octad_galadd_sharp.tex)。

### 相対圏による貼合せの復元

[全体で完全な複体の階数](../../sections/octad_totalrank.tex) は曲線の全成分で同じである。
[相対同値の一般点の作用](../../sections/octad_totalrank_frame.tex) は相対変異と全体のシフトで八点の置換にでき、正規化上の被覆の同型を得る。

[閉点の類を一つずつ追う](../../sections/octad_totalpoint.tex) ことで、例外列を保つという仮定なしで
[全成分に共通の符号または倍率](../../sections/octad_totalpoint_group.tex) が一般化ヤコビ多様体の作用から決まる。

[相対圏の特異圏](../../sections/octad_totalglue.tex) では、各成分の構造層の階数差が節点の枝の向きを決める。
[正規化から元の曲線への降下](../../sections/octad_totalglue_curve.tex) には、後の二項の部分圏の保存を仮定しない。

[一般点と全体での点差](../../sections/octad_relclass.tex) を比較する。二つの符号が一致しないときは各直線の二枚被覆の自己同型で束を合わせられる。
[底上の相対圏は全ての被約型で三次元の圏を分類](../../sections/octad_relclass_theorem.tex) する。一般点だけで残った二類や三類の例も分離できる。

### 底の作用を忘れた相対圏

[四移動の矢への作用](../../sections/octad_serre.tex) を Koszul 解消で確かめる。
[完全複体の貼合せと逆 Serre 関手](../../sections/octad_serre_glue.tex) を使えば、底上の作用を入れずに反標準切断を調べられる。

[曲線部分での反標準切断](../../sections/octad_abszero.tex) は二本の係数を持つ。
[特異点を含む Cartier 因子](../../sections/octad_abszero_reduced.tex) によって被約な場合の消滅を完全複体で証明し、
[冪零に作用する厚い部分](../../sections/octad_abszero_thick.tex) に曲線上の有界連接複体を含める。

[射の圏の表示](../../sections/octad_abslift.tex) では二本の中心元の積を [反標準切断に持ち上げる](../../sections/octad_abslift_product.tex) ことができる。
[内部から得た商は曲線外の商](../../sections/octad_abslift_open.tex) に一致し、四移動も残る。

[余次元二以上を除いた心](../../sections/octad_hartogs.tex) から二重双対を戻せる。
さらに [一般点に残る射の次元](../../sections/octad_hartogs_growth.tex) は二つのコホモロジーの階数の積に応じて三次に増える。十七成分で使える。

四移動の正冪に両立する三角同値は、[標準対象の一般階数](../../sections/octad_hartogs_inverse.tex) を保つ。
その像の一つのコホモロジーに二重双対を取ると [三次元の無標識圏が戻る](../../sections/octad_hartogs_inverse_class.tex)。
十七成分のどれでも次元一以下を全て除くことができる。

[共通商で消える四次中心](../../sections/octad_abscenter.tex) の計算は四重直線も含む。
[反標準切断の制限](../../sections/octad_abscenter_value.tex) に使うと [曲線外の商が全域で戻る](../../sections/octad_abscenter_open.tex)。
反対階数八では、[底のない完全複体の圏だけで三次元の圏を分類できる](../../sections/octad_abscenter_class.tex)。非被約な曲線も同様である。

[反標準切断が生成する環](../../sections/octad_absbase.tex) の対象ごとに冪零な部分を除くと、底とその二次埋込みが戻る。
各点で二重に消える切断は [点ごとの部分圏](../../sections/octad_absbase_support.tex) を指定する。二点の共通部分は曲線に対応する。

[一点を除く商](../../sections/octad_abschart.tex) は二頂点の中心局所化で計算できる。
[同値で運んだ正則加群上の比](../../sections/octad_abschart_ratio.tex) は底の座標を保ち、[各二次式商の曲線外](../../sections/octad_abschart_fiber.tex) で特異な場合も有界導来同値が得られる。

商の標準対象間の高次の射は [移送後の余次元一で消える](../../sections/octad_absfun.tex)。
これで [商から復元する同値の合成則](../../sections/octad_absfun_law.tex) を十七成分に共通して得る。四移動の正冪を保てばよい。

[反標準切断と曲線の同型の決める底の作用](../../sections/octad_absaction.tex) は一致する。
したがって各二次式商は非被約な場合も一斉に移る。[完全複体の自己同値群の分裂商](../../sections/octad_absaction_group.tex) から底への像も分かる。

## 反転の八点の圏から三次元の圏を復元する

[分解できない八枚の被覆](../../sections/reflection_seven_inverse.tex) では、曲面の圏の非可算部分から三次元の圏が高々二類に絞られる。二束の差が有限位数なら無限部分でよい。比較相手には原始性を仮定しない。

1. [七巡回](../../sections/reflection_seven_period.tex) で三十六個の部分系から一つを固定し、Sylow部分群の共役で二本の標識を揃える。
2. [節点と尖点](../../sections/reflection_seven_poles.tex) では周期の境界を使う。[三十六点の巡回軌道](../../sections/reflection_seven_cyclic.tex) により個々の母数の対応まで射影同型のグラフと高々可算個の例外に限られる。
3. [直線の復元](../../sections/reflection_seven_lift.tex) では曲面の圏の周期を持ち上げ、原始群で不変な曲線を選び、八点の和を固定して引き戻す。順序を外すと元の線型系の直線が戻る。
4. [位数56の最小の原始群](../../sections/reflection_seven_minimal.tex) では鉛筆は一意で、七つの二重被覆から同型な楕円曲線が得られる。三次元の圏は四点を除く射影直線で分類される。

```sh
python3 computations/reflection_seven.py
python3 -m unittest discover -s tests -p test_reflection_seven.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_seven import four_sets, j_invariant
print(four_sets()[-1], j_invariant((0, 1, 2, 4)))
PY
```

符号を除く1,451,520通りで、指定した七巡回に保たれる巡回軌道は長さ1だけである。節点で分岐指数7のベクトルを鏡映すると非零の値が三種になる。最後の出力は一つの文字の台 `(0, 1, 2, 5)` と、七乗根の四点から得る `1792` である。

### 滑らかな鉛筆での母数の対と商

滑らかな場合も [分解できない鉛筆の母数の照合](../../sections/reflection_pencil_signs.tex) は、同型のあるとき全ての該当するグラフと高々可算個の対を除いて一致する。差が有限位数なら対の例外も有限となる。[母数直線の有限商](../../sections/reflection_pencil_line.tex) は周期曲線の商から構成できる。

[七次元の微分](../../sections/reflection_pencil_period.tex) を保つ群のうち、二点差の部分系を動かす元があれば [七巡回で生成した群](../../sections/reflection_pencil_groups.tex) の三系列を調べる。[二つの小さい型](../../sections/reflection_pencil_small.tex) では八枚と六十四枚の被覆、残りは [Fano平面で添字付けた七本の軸](../../sections/reflection_pencil_axes.tex) からの四表現を使う。

```sh
python3 computations/reflection_pencil_groups.py
python3 computations/reflection_pencil_signs.py
python3 -m unittest discover -s tests -p test_reflection_pencil_groups.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pencil_signs import answers, defects
table = defects()
print(sum(table.values()), len(table), len(answers(sorted(table))))
PY
```

正規化群での検査は三系列の480、360、60通りからそれぞれ2、3、1通りを残す。四表現では恒等以外の10,751元から21種の分岐寄与と三組の候補が出る。どれも種数の条件に反する。

### 四点ずつを取るときの二次写像の取替え

[変動の階数六](../../sections/reflection_quartet.tex) は滑らかな楕円曲線の四枚の原始被覆を、持上げのない対合で割る場合である。
[六軸の符号付き置換](../../sections/reflection_quartet_roots.tex) に移し、[三軸の二つの表現](../../sections/reflection_quartet_indices.tex) の分岐を比較すると [組分けが戻る](../../sections/reflection_quartet_rigidity.tex)。
[全ての相手](../../sections/reflection_quartet_twist.tex) は二束の同時変更と片方の四点だけの平行移動で [高々四類](../../sections/reflection_quartet_bound.tex)。
[四類の実現](../../sections/reflection_quartet_example.tex) では二組の間に両側次数二の対応が必要となる。
二束の差の位数が8以上の偶数なら、[全被約ファイバーの圏の集合が同じ四類](../../sections/reflection_quartet_equal.tex) がある。
同じ四枚被覆で二次写像を動かすと [一類ずつ欠ける二集合](../../sections/reflection_quartet_missing.tex) も現れる。

```sh
python3 computations/reflection_quartet.py
python3 -m unittest discover -s tests -p test_reflection_quartet.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_quartet import compatible_actions
print([len(x)-1 for _, x in compatible_actions()])
PY
```

全三元集合の計算は恒等を含め34種類の符号付き巡回型、三対から一つずつ選ぶ計算は1536元である。
表では恒等と超過8より大きな行を除く。検算は各置換の実際の巡回数を独立に求める。
八点を保つ作用は、標数101で虚数単位を10に送って三点の像から複比を比較した。相異なる八点のままであり、標数零の自己同型数の上界を与える。

### 八点の変動が三次元となる反転の鉛筆

[階数三の二型](../../sections/reflection_three.tex) は二次同種写像を先に取るか、
分解不能な四枚被覆の後で対合の商を取る。
[一定の根](../../sections/reflection_three_roots.tex) が二十四本か八本かで
[母数を忘れた曲面の圏からも区別](../../sections/reflection_three_match.tex) できる。

```sh
python3 computations/reflection_three.py
python3 -m unittest discover -s tests -p test_reflection_three.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_three import parts
for sign in (1, -1):
    constant, moving = parts(sign)
    print(len(constant), len(moving))
PY
```

根を二倍した整数ベクトルで走査し、内積の分布、両空間の次元、三軸への八座標の射影を検査する。

### 二次同種写像と四枚の原始被覆

[動く三軸を固定する鏡映](../../sections/reflection_isogeny.tex) は
[各点の定数移動](../../sections/reflection_isogeny_shifts.tex) を与える。
[異なる核の排除](../../sections/reflection_isogeny_cover.tex) から
[同種写像を経由する鉛筆を復元](../../sections/reflection_isogeny_inverse.tex) できる。

```sh
python3 computations/reflection_isogeny.py
python3 -m unittest discover -s tests -p test_reflection_isogeny.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_isogeny import labels
print(labels())
PY
```

二つの核を根への置換で生成し、四軸のうち格子条件で選ばれる二軸を検査する。
被覆変換の比較と全ファイバーの圏の同値には本文の証明を使う。

### 反転が二組を交換する場合の八点の圏

[四枚被覆の比較](../../sections/reflection_lifted.tex) に続き、
[全ての相手と母数の対応](../../sections/reflection_lifted_inverse.tex) を二束と対合の変更で記述する。
[候補は高々四類](../../sections/reflection_lifted_bound.tex) で、二束の差が無限位数なら一意である。

```sh
python3 computations/reflection_lifted.py
python3 -m unittest discover -s tests -p test_reflection_lifted.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_lifted import twists
print(sorted(twists(8)[0]))
PY
```

四つの直交軸の全ての鏡映の積を、八点差と四点和への作用で比較する。
出力は対合と二束のずれである。四枚被覆の鉛筆を実際に保つ条件はさらに課す。

### 階数三で二つの上限を達成する例

[二つの対合を保つ四枚被覆](../../sections/reflection_lifted_examples.tex) で
[四類が相異なる](../../sections/reflection_lifted_examples_four.tex)。
[同種写像の引戻しの二類](../../sections/reflection_lifted_examples_two.tex) でも同じ位数を使える。

```sh
python3 computations/reflection_lifted_examples.py
python3 -m unittest discover -s tests -p test_reflection_lifted_examples.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_lifted_examples import pencil, translated
print(pencil, translated())
PY
```

Legendre 方程式で平行移動を零の上の二捩れ点、もう一つの印を一の上に取り、
動点の第一座標を p とする。二つの因子の比と対合の作用を確認する。

### 二つの対合の固定点に現れる残余対

[鉛筆の母数直線の対合](../../sections/reflection_residual.tex) から
[二つの特別な八点](../../sections/reflection_residual_fibers.tex) を求める。
[二点の差の条件](../../sections/reflection_residual_compare.tex) なら全被約二次式商の圏の集合が一致する。

```sh
python3 computations/reflection_residual.py
python3 -m unittest discover -s tests -p test_reflection_residual.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_residual import J, value, d
print(value(J, d**2))
PY
```

母数直線への射影作用、基点のある四つの鉛筆の交換を検査し、
四捩れ点の平行移動による残余二点の座標を加法公式と照合する。

### 種数五の残余対と主偏極付き Prym

[二点の差](../../sections/reflection_residual_curve.tex) は四元群による商である。
[五つの楕円因子](../../sections/reflection_residual_curve_jacobian.tex) のうち
最初の二つは [Prym の主偏極込みでの積](../../sections/reflection_residual_curve_prym.tex) になる。

```sh
python3 computations/reflection_residual_curve.py
python3 -m unittest discover -s tests -p test_reflection_residual_curve.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_residual_curve import branch, d
print([u.subs(d, 3) for u in branch])
PY
```

二重被覆の分岐集合の交わりを終結式で調べ、固定点の式を法として
二倍の座標と二捩れ移動の座標を検算する。偏極の比較は本文の証明による。

### 全ての被約商を共有する階数三の例

[差の四つの除外値](../../sections/reflection_residual_all.tex) が分かれば、
[二捩れ点と四捩れ点の選択](../../sections/reflection_residual_all_choice.tex) で
[任意の楕円曲線と位数三以上の点を持つ例](../../sections/reflection_residual_all_classes.tex) を作れる。

```sh
python3 computations/reflection_residual_all.py
python3 -m unittest discover -s tests -p test_reflection_residual_all.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_residual_all import bad, d
print(bad(d), bad(-d))
PY
```

二捩れ点を含むときの差、二つの除外リストの全ての差の積、
例外因子と相反多項式の互いに素なことを検査する。

### 位数二を含めた階数三の最大数

[残余二対の根の鏡映](../../sections/reflection_residual_wall.tex) で
[二束の差が二捩れの場合](../../sections/reflection_residual_wall_two.tex) にも
二類を実現する。[全位数の最大値](../../sections/reflection_residual_wall_table.tex)
は曲面の圏の集合を全て与える場合にも、無限部分や非可算部分を使う場合にも適用できる。
無限位数での後者には非可算性が必要である。

```sh
python3 computations/reflection_residual_wall.py
python3 -m unittest discover -s tests -p test_reflection_residual_wall.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_residual_wall import bounds
print([bounds(m) for m in (None, 2, 3, 4)])
PY
```

位数二のときのずれを四捩れ上で調べ、全ての座標差と四点の根の周期を比較する。
有限群上のテストは移動の公式だけを検査し、被約性は本文の選択による。

### 階数一と二の反転の鉛筆

[同じ変動を持つ点](../../sections/reflection_low.tex) から
[平行移動と二重被覆の列](../../sections/reflection_low_pencil.tex) が決まる。
[三次元の圏の分類](../../sections/reflection_low_moduli.tex) では、
原点を変えると階数一なら二束、階数二なら最後の対合の印が変わる。

```sh
python3 computations/reflection_low.py
python3 -m unittest discover -s tests -p test_reflection_low.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_low import subgroups
print([sorted(g) for g in subgroups()[1]])
PY
```

位数四以下の部分群、八捩れ上の原点の取り替え、二つの型での定数根を照合する。

### 階数一の六つの印

[定数格子の六座標](../../sections/reflection_six_marks.tex) により
[共通部分](../../sections/reflection_six_marks_match.tex) を比べる。
[被約な商の圏の集合の一致](../../sections/reflection_six_marks_complete.tex) は
二点の符号を替えて例外の母数を避けることで示す。

```sh
python3 computations/reflection_six_marks.py
python3 -m unittest discover -s tests -p test_reflection_six_marks.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_six_marks import SixMarks
print(SixMarks(2).groups())
PY
```

出力は位数四の部分群と二束の指定点の組を六つの印でまとめたもの。
原点の変更など三次元の圏での同一視を施す前の個数である。

### 同じ六つの印を与える三次元の圏の個数

[三次元の圏での同一視](../../sections/reflection_six_fibers.tex) の後で
[無限位数と奇数](../../sections/reflection_six_fibers_odd.tex)、
[偶数位数](../../sections/reflection_six_fibers_even.tex)、
[追加の自己同型](../../sections/reflection_six_fibers_extra.tex) を分ける。

```sh
python3 computations/reflection_six_fibers.py
python3 -m unittest discover -s tests -p test_reflection_six_fibers.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_six_fibers import fibers
print(fibers(4), fibers(3, True))
PY
```

追加の自己同型には差の点を保ち、行列式一で跡が零または負一の行列を使う。
二倍写像と巡回四次同種写像が一緒に現れるリストの個数も検算する。

### 階数二の四枚被覆で共有する中間曲線

[慣性群と種数](../../sections/reflection_pair_cover.tex)、
[共通の楕円曲線と四回転](../../sections/reflection_pair_cover_elliptic.tex)、
[平行移動からの核の復元](../../sections/reflection_pair_cover_match.tex) を参照。

```sh
python3 computations/reflection_pair_cover.py
python3 -m unittest discover -s tests -p test_reflection_pair_cover.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pair_cover import profiles
print(sorted(profiles()))
PY
```

二つの分岐集合の和を八文字に埋め、二乗が恒等となる全置換で慣性群の生成する部分群を計算する。
重なり方の検算には射影変換では実現されない置換も含めている。
中心化群は五つの奇標数で正規化した行列を列挙して確かめる。

### 二つの四点と定数の根

[動く二軸と定数の根](../../sections/reflection_pair_period.tex)、
[二変数の曲線の平行移動](../../sections/reflection_pair_period_shift.tex)、
[対合と束の候補](../../sections/reflection_pair_period_compare.tex) を参照。

```sh
python3 computations/reflection_pair_period.py
python3 -m unittest discover -s tests -p test_reflection_pair_period.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pair_period import constants, dot
print([s for s in constants() if all(abs(dot(s, r)) != 4 for r in constants())])
PY
```

定数の根二十六本の各鏡映を全百二十六根に施し、二点の交換または四点の移動と一致することを検算する。
束と核の二捩れの値は形式的に独立な二変数で比較する。

### 二つのKummer座標、根と重み

[根と重みの分布](../../sections/reflection_pair_kummer.tex)、
[直線上の対合](../../sections/reflection_pair_kummer_necessary.tex)、
[逆構成と反例](../../sections/reflection_pair_kummer_plane.tex) を参照。
楕円曲線、束の差、核と束の二捩れの像を同定した後の判定である。

```sh
python3 computations/reflection_pair_kummer.py
python3 -m unittest discover -s tests -p test_reflection_pair_kummer.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pair_kummer import Pair
model = Pair(8, 0, 1)
print(model.plane(1, 34), model.plane(33, 34))
PY
```

八捩れの格子で点 `(i,j)` は `8*i+j` とする。`Pair(8,0,1)` は核の像が零で束の印が `(0,4)` の場合。
根と重みの多重集合による分類と平面上の同一視を、全非順序対で両方向に比較する。
重みを省いたときに失う二つの区別も数える。

### Kummer平面での有理曲線の次数

[和と差の二次写像](../../sections/reflection_pair_image.tex)、
[平行移動の共役](../../sections/reflection_pair_image_generic.tex)、
[四回転と二つの巡回部分群](../../sections/reflection_pair_image_gaussian.tex) を参照。

```sh
python3 computations/reflection_pair_image.py
python3 -m unittest discover -s tests -p test_reflection_pair_image.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pair_image import quarters
print(sorted(set(quarters(10))))
PY
```

加法公式からの二次式の導出と二回合成が各点の二倍写像となることを多項式恒等式で確認する。
四回転が作用する場合は二つの自己準同型による逆像の共通部分を数え、巡回部分群と四回転による像の交わりと比較する。

### 階数二の最大数の実現

[二つの固定点対](../../sections/reflection_pair_sharp.tex)、
[平行移動による二次曲線の対応](../../sections/reflection_pair_sharp_graph.tex)、
[位数ごとの最大数](../../sections/reflection_pair_sharp_count.tex) を参照。

```sh
python3 computations/reflection_pair_sharp.py
python3 -m unittest discover -s tests -p test_reflection_pair_sharp.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pair_sharp import order_four
print(order_four())
PY
```

二重次数 `(2,2)` の曲線の判別式を求め、四分の一回転のグラフを代入して例外条件を検算する。
補助楕円曲線で位数四の点を一つ確認し、束の差の位数が二の場合も含めて束の選択を比べる。

### 四対の枠を保つ二次写像の取替え

反転で八点の変動の階数が 4 のとき、モノドロミーの大きさを仮定しない。
[同じ枠を使う照合](../../sections/reflection_frame_translation.tex) なら、各対の移動量は二捩れに限る。
[二対を同時に移動する場合](../../sections/reflection_frame_translation_exchange.tex) には、二本の四次写像は共通の二次写像を先に使い、その先の射影直線上で可換な対合を取り替える。

### 同じ枠での上界と四類の例

[先に使う二次写像の一意性](../../sections/reflection_frame_involutions.tex) は、四次写像の被覆変換群に対する二捩れ点の共役作用を調べて得る。
[全ての被約商が一致する四類](../../sections/reflection_frame_involutions_example.tex) は、楕円曲線を四点で分岐する二重被覆で作り、同じ二次写像の後に使う二つの対合の固定点を全て分岐値に入れる。

### 三対性の枠を替えるための条件

変動の階数 4 なら [同時反転](../../sections/reflection_frame_central.tex) がモノドロミーに必ず入る。
[同じ鉛筆に戻る平行移動](../../sections/reflection_frame_central_translations.tex) は、成分の差が一つの巡回群の中なら同時二捩れ移動だけである。
これらを使い、[異なる枠の照合](../../sections/reflection_frame_central_triality.tex) では束を表す点 ℓ 自身が奇数位数であることを示す。差の η が奇数位数という条件だけでは足りない。

### 階数 4 の復元と集合全体の一致

[三つの枠の判定](../../sections/reflection_frame_all.tex) では四点の像が射影直線の第四対称積の中で直線かを調べる。束の座標 ℓ の位数が無限なら一類、奇数なら高々三類、4 または 4 で割って 2 余る場合は高々二類、8 以上の 4 の倍数なら高々四類になる。
[例外も含む判定](../../sections/reflection_frame_all_sets.tex) では、有限位数なら周期像で非被約なファイバーの上にしか現れない点を比べる。どの上界も被約商の圏の集合が完全に一致する例で達成される。

### 整な反転の鉛筆を被約商の圏だけから復元する

[有限位数での逆構成](../../sections/reflection_octad_all.tex) では、周期像の閉包を順序付き八点の空間へ引き戻し、順序を忘れた像が基点のない直線になるものを取る。有限個の候補のうち、像から除く点も同じものが全ての被約商を共有する。
[二つの推移群の固定点](../../sections/reflection_octad_all_infinite.tex) を使うと、無限位数での移動は曲線を保つ根方向に限られる。
[非可算部分からの一意性](../../sections/reflection_octad_all_unique.tex) は、四点の鏡映でこの方向のずれを消して得られる。鉛筆の分解、節点と尖点も許す。

### 滑らかな反転で全ての被約商を共有する圏の個数

[四点二組の小さい位数の例](../../sections/reflection_octad_maximum.tex) では、二つの対合の全固定点が分岐値になる四枚被覆を使う。
[変動の階数と束の差の位数ごとの最大数](../../sections/reflection_octad_maximum_table.tex) は全て達成できる。位数が無限なら一類、二なら最大四類、奇数なら三類、四以上の偶数なら八類である。最後の八類は変動が一次元の場合に限られる。

### 二つの二次曲線上の八点

反転で二次曲線の和になる場合、[二枝を貼る長さ二のスキーム](../../sections/reflection_conic_pair.tex) によって点差は乗法群または加法群に入る。四点ずつの [二つの必須の壁](../../sections/reflection_conic_pair_walls.tex) は圏同値の数値作用を制限し、[各組から二点ずつの変換](../../sections/reflection_conic_pair_move.tex) は同じ可約曲線上で実現する。成分ごとの多重次数を使うと [D 型の階数六の周期格子](../../sections/reflection_conic_pair_roots.tex) が現れる。

### D6の壁の降下

[六つの符号付き座標](../../sections/reflection_conic_descent.tex) で四点の壁を読む。
[負の値から出る道](../../sections/reflection_conic_descent_path.tex) を追うと、閉路が生じるのは二束の差が位数二か三のときに限る。片側の値が全て零なら [二捩れの個数](../../sections/reflection_conic_descent_zero.tex) で位数四の可能性だけが残る。[この三つの位数以外の軌道](../../sections/reflection_conic_descent_orbit.tex) は各段で定義される四点変換とGale双対で決まる。

### D6の周期による無標識の分類

各組二点ずつの鏡映と二組の置換、Gale双対で [双対格子の平行移動](../../sections/reflection_conic_period.tex) を生成する。[最小の持上げ](../../sections/reflection_conic_period_minimal.tex) は長さ一の対象と同じ不等式を与える。これを用いて、位数二、三、四を除き [D6の周期と無標識のアーベル圏との一対一対応](../../sections/reflection_conic_period_classes.tex) が得られる。曲線の二成分が接する場合の値域は加法群である。

### 二つの二次曲線で短縮が止まる配置

通常の四点変換による降下が止まると、[四座標または六座標の閉路](../../sections/reflection_conic_obstructions.tex) か [位数四で一座標だけが動く場合](../../sections/reflection_conic_obstructions_four.tex) となる。[必要な三つの等長写像](../../sections/reflection_conic_obstructions_moves.tex) は直交する二鏡映または三鏡映の積と置換で書ける。
[同時変換の終点](../../sections/reflection_conic_obstructions_target.tex) では八点は再び相異なり、必要な点差は二束の差で割った後でも消えない。

### 二つの二次曲線で同時移動を実現する

[二点を除いた鉛筆](../../sections/reflection_conic_exchange.tex) と [八方向の特殊化](../../sections/reflection_conic_exchange_special.tex) を用いる。[位数二と四](../../sections/reflection_conic_exchange_double.tex) では二組の変異を行い、一般の積との一致と両方向の心を確認する。[位数三で二点が動く場合](../../sections/reflection_conic_exchange_two.tex) は二平面を同じ鉛筆に沿って貼る。位数三で残る型には三角形の操作が必要になる。

### 二次曲線と直線の和で三角形の積を計算する

位数三で二つの成分の最大の移動が異符号なら [四つの平面射影](../../sections/reflection_conic_triangle.tex) を使う。[第四の矢](../../sections/reflection_conic_triangle_kernel.tex) には積の核が描く二次曲線が必要である。[八点の組の特殊化](../../sections/reflection_conic_triangle_frame.tex) と [逆評価](../../sections/reflection_conic_triangle_inverse.tex) でアーベル圏同値を得る。

### 有限位数の八点の圏を算術種数二の被覆で比較する

二つの二次曲線では [全ての非零の差](../../sections/reflection_conic_classes.tex) で周期による往復が成立する。差が有限位数なら、位数と原始根の逆数対を固定し、[六点の因子の重複度](../../sections/reflection_conic_classes_six.tex) と [三つの標点を持つ二重被覆](../../sections/reflection_conic_classes_curve.tex) で判定できる。二つの標点の上の点を同時に反転しても同じ類になる。分岐に重複があれば特異または可約な被覆も使う。

### 二成分の鉛筆で無限位数の周期をそろえる

二つの二次曲線なら、[推移群の平均](../../sections/reflection_conic_images.tex) は各組四点ずつで行う。平行移動が消えない場合には [二つの二次方程式の根の比](../../sections/reflection_conic_images_ratio.tex) を比較する。非可算個の共通類があれば、[二つの四点の組の平行移動](../../sections/reflection_conic_images_compare.tex) に帰着できる。ここまででは平行移動がファイバーごとに変わってよい。

### 接する二つの二次曲線の鉛筆の一意性

各成分で [四点の平均](../../sections/reflection_conic_tangent.tex) を引くと、四次式の二係数の次数が二と三になるか、一次の係数が現れる。極を含めて母数が決まり、最高次の三重因子から平行移動が一定となる。[三次元の圏の復元](../../sections/reflection_conic_tangent_unique.tex) には任意の非可算部分を使える。

### 二節点なら商の圏を全て集めても区別できない

[節点の二つの像](../../sections/reflection_conic_nodes.tex) に応じた四次式から [定数項をそろえた六係数](../../sections/reflection_conic_nodes_normal.tex) を作る。[一母数の例](../../sections/reflection_conic_nodes_family.tex) はどの位数でも被約商の圏の集合が全く同じで、三次元の圏は有界導来圏でも異なる。節点の像が同じになる別の鉛筆もこの集合を与える。

### 二節点で六係数の像を固定したときの曖昧さ

[無限遠点の数](../../sections/reflection_conic_shapes.tex) を調べると、六係数の像の閉包からの復元に二種類の例外がある。[双曲線](../../sections/reflection_conic_shapes_hyperbola.tex) では同じ曲線を一回と三回たどる二つの鉛筆を区別する。[一つの次数だけの直線](../../sections/reflection_conic_shapes_line.tex) では一母数が残り、原点の圏だけを別に比較する。

### 二つの節点での三次元の圏の復元の限界

[有限位数の引戻し](../../sections/reflection_conic_inverse.tex) と [無限位数の比較](../../sections/reflection_conic_inverse_infinite.tex) を分ける。[商の圏の集合の逆像](../../sections/reflection_conic_inverse_bound.tex) は有限個の類と有限本の一母数族の有限同一視で尽きる。全ての非零の差でこの上限を達成する。無限位数では双曲線で二類、一つの次数の直線以外の残りで一意である。

### 二節点の単純分岐と周期曲線の種数

[二つの四重被覆](../../sections/reflection_conic_hurwitz.tex) の分岐値が合計十二個なら、順序付き被覆は種数1153になる。[四点の比を保つ倍率](../../sections/reflection_conic_hurwitz_ratio.tex) で [周期曲線の種数](../../sections/reflection_conic_hurwitz_general.tex) を決める。種数が下がっても [トーラスの平行移動による対称性](../../sections/reflection_conic_hurwitz_translation.tex) は自明である。

### 十二の単純分岐と二組の混合の排除

[一つの鏡映の固定点数](../../sections/reflection_conic_mirror.tex) は 288、144、96 のいずれかで、128 の倍数にならない。[相手の順序付き被覆](../../sections/reflection_conic_mirror_compare.tex) は群の指数が高々二になる。[全ての候補](../../sections/reflection_conic_mirror_twist.tex) は二束の同時二捩れと双曲線の鉛筆の交換から得る。相手側に単純分岐の仮定は要らない。

### 二節点の一般値と最大値

[二捩れを吸収する自己同型](../../sections/reflection_conic_counts.tex) は六係数の曲線で検出できる。[双曲線の二成分](../../sections/reflection_conic_counts_matrix.tex) で二類と四類の例がある。[十二の単純分岐の表](../../sections/reflection_conic_counts_maximum.tex) では無限位数、奇数位数、位数二なら一般値一で最大二。四以上の偶数位数なら一般値二で最大四。相手に単純分岐の条件は課さない。

### ねじれ三次と割線の上の六点と二点

[平面切断](../../sections/reflection_secant_curve.tex) は三点と一点の組を与える。[四点の逆数変換](../../sections/reflection_secant_curve_shift.tex) で二つの成分の次数が入れ替わる場合がある。[多重次数の方向とその直交補](../../sections/reflection_secant_curve_mark.tex) は組の変更にもかかわらず周期の計算を可能にする。接線も許す。

### 六点と二点で E6 の周期を持ち上げる

[平面六点の格子](../../sections/reflection_secant_lattice.tex) の判別式は三で、八点の根格子からの射影で双対格子全体を得る。[周期の持上げ](../../sections/reflection_secant_lattice_period.tex) は全等長群で比較する。[共面な四点の不等式](../../sections/reflection_secant_lattice_walls.tex) は同値からでも最小の持上げからでも得られる。

### 割線上の二点の同時移動

[割線が固定部分となる場合の積](../../sections/reflection_secant_exchange.tex) は、ねじれ三次上での二次式が貼合せの長さ二の因子に沿って消えることから決まる。[逆向きの評価](../../sections/reflection_secant_exchange_heart.tex) を含めて心を保つ。[移動量](../../sections/reflection_secant_exchange_direction.tex) は多重次数の直交補では見えなくても全格子では非零になり得る。

### ねじれ三次と割線の被約八点を全て分類する

[十一の例外の列対](../../sections/reflection_secant_classes.tex) は、各壁が必ず割線の一点を含むことで五族に絞られる。[二点移動の降下](../../sections/reflection_secant_classes_descent.tex) はこの全てで有効であり、[全位数の E6 周期](../../sections/reflection_secant_classes_inverse.tex) が無標識のアーベル圏を復元する。相手の許容八点には型を仮定しない。

### 割線の圏から三次曲面の接平面へ

有限位数なら [反標準曲線への制限](../../sections/reflection_secant_cubic.tex) を用いて、[正規な三次曲面と滑らかな一点](../../sections/reflection_secant_cubic_model.tex) を得る。接平面切断は整な節点三次で特異点を避ける。[六点の持上げ](../../sections/reflection_secant_cubic_lift.tex) では位数二かつ三組の二重点のときに割線の二点の分離も調べる。

### 割線の八点を与える三次曲面の判定

[消える根と三十六通りの選択](../../sections/reflection_secant_types.tex) を比べ、[正規三次曲面と一点の分類](../../sections/reflection_secant_types_cubic.tex) の特異点の表を得る。平面への収縮の選択はデータに含めない。原始根は逆数を同一視する。

```sh
python3 computations/reflection_secant_types.py
python3 -m unittest discover -s tests -p test_reflection_secant_types.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_secant_types import summary
rows = list(summary())
print(len(rows), sum(n for name, n, counts in rows))
for m in (2, 3, 4, 6):
    print(m, sorted(name for name, _, counts in rows if min(counts) > m))
PY
```

根の部分系は 5079 個、軌道は 21 個である。位数二では六点だけが分離できる場合のうち D4 の十二通りで割線の二点が重なる。

### 無限位数の離散な周期の印

[一般ヤコビ群からの解析的な巡回被覆](../../sections/reflection_discrete_periods.tex) は、加法群なら指数写像、乗法群なら楕円曲線上の符号を忘れた原始ホモロジー類で決まる。[滑らかな反標準切断](../../sections/reflection_discrete_periods_models.tex) も使える。整な特異四次とねじれ三次に付く割線で [平面の分岐四次または三次曲面との対応](../../sections/reflection_discrete_periods_inverse.tex) がある。離散でない周期の商を楕円曲線として扱わない。

### 二次曲線の離散な周期と三次元の Prym

[楕円二重被覆の上の六点](../../sections/reflection_discrete_prym.tex) を取ると、一般には [種数四の超楕円曲線とエタール二重被覆](../../sections/reflection_discrete_prym_cover.tex) を得る。[Prym の主偏極付き分解](../../sections/reflection_discrete_prym_split.tex) の二つの因子は楕円曲線と種数二のヤコビ多様体である。被覆を固定しても六点の持上げの偶奇は一般に二通り残る。

### 同じ主偏極付き Prym を持つ商の圏

原始類も固定した一般のファイバーは [二十四平面に沿う二重被覆と四元群](../../sections/reflection_prym_grid.tex) で記述できる。[二つの線織の順次吹上げ](../../sections/reflection_prym_grid_lines.tex) のあと、三重点の直線を分離すれば [標準特異点だけを持つモデル](../../sections/reflection_prym_grid_cover.tex) を得る。ここで固定しているのは主偏極付きの積で、六点の持上げの偶奇は圏の側に残る。

### 主偏極付き Prym の一般の逆像の双有理不変量

[吹上げ上の線型系](../../sections/reflection_prym_volume.tex) の自己交点数と [四元群の跡](../../sections/reflection_prym_volume_trace.tex) から [一般型の三次元多様体](../../sections/reflection_prym_volume_forms.tex) を得る。楕円因子の原始類を固定し、十点は相異なるとする。滑らかな射影モデルの標準体積は 90、幾何種数は 14 で一次と二次の正則形式はない。

### 圏を区別する二重標準形式

[標準写像](../../sections/reflection_prym_canonical.tex) は相対位置を復元し、六点の持上げの偶奇だけを忘れる。[像を直交三直線で有理化](../../sections/reflection_prym_canonical_rational.tex) できる。[二重標準形式](../../sections/reflection_prym_canonical_double.tex) なら十点が全て異なる範囲で圏を完全に区別する。

### 自己交点零の反標準曲線と有理曲面の復元

法束が無限位数なら [消える根と境界外の曲線](../../sections/reflection_rational_boundary.tex) が対応し、[境界を縮めない収縮](../../sections/reflection_rational_boundary_contraction.tex) を両側で行える。[成分ごとの点差](../../sections/reflection_rational_boundary_abel.tex) で中心を合わせると、[曲面の組の同型](../../sections/reflection_rational_boundary_rigidity.tex) が得られる。ここでは一方が平面の九点の吹上げであるとして比較する。

### 反標準因子の成分数と E8

[零ベクトルを保つ平行移動](../../sections/reflection_rational_boundary_lattice.tex) により [一から三成分の類を標準化](../../sections/reflection_rational_boundary_lattice_basis.tex) でき、残る格子は E8、E7、E6 となる。[制限の実現と同型判定](../../sections/reflection_rational_boundary_lattice_plane.tex) は全ての非捩れ法束に適用できる。平面への収縮の存在を仮定する必要はない。

### E7 と E6 の双対格子の平行移動

[成分を巡回する格子の作用](../../sections/reflection_rational_boundary_period.tex) は双対格子の全剰余類を与える。[境界の自己同型](../../sections/reflection_rational_boundary_period_boundary.tex) を併せると [無標識の有理曲面の周期](../../sections/reflection_rational_boundary_period_surface.tex) が得られる。三角形の奇置換では E6 とヤコビ群の負号が打ち消し合う。

### 非捩れの八点の商と無標識の曲面

[整な節点または尖点四次](../../sections/reflection_rational_boundary_octads_two.tex) では反標準因子が二成分の滑らかな有理曲面一つが圏を決める。[ねじれ三次と割線](../../sections/reflection_rational_boundary_octads_three.tex) では三成分の曲面を使う。三角形の場合だけ [各辺の三点を逆数に替える対合](../../sections/reflection_rational_boundary_octads.tex) で得る二曲面の順序を忘れる。単位円上に稠密な周期も含む。

### 滑らかな四次と二次曲線の対に付随する曲面

反標準曲線と交わらない曲線の [連結成分](../../sections/reflection_surface_root.tex) を一つ選ぶ。[一根の直交補](../../sections/reflection_surface_root_lattice.tex) が E8 では E7、E7 では D6 になる。[連結成分付きの有理曲面から圏への写像](../../sections/reflection_surface_root_extension.tex) は全射であり、指数二の拡大のため同じ圏に複数の曲面が対応し得る。

### 九点のうち三点を動かす操作

[重なる二点で連結成分を表し](../../sections/reflection_surface_lifts.tex)、その二点に同じ量を加えて第三点から二倍を引けば、[一つの圏を与える曲面を尽くす](../../sections/reflection_surface_lifts_fiber.tex)。[順序のない有限集合と圏の往復](../../sections/reflection_surface_lifts_inverse.tex) が成立する。最大の大きさは滑らかな四次で八、二節点の二次曲線の対で四、接する対で二となる。

### 有理曲面の集合から非可換射影三空間へ

整な四次で二束の差が無限位数なら、[推移群による平均](../../sections/reflection_surface_sets.tex) で周期の核が制限される。可算個の例外を除くと [境界外の曲線](../../sections/reflection_surface_sets_curve.tex) は滑らかな場合で一本、特異な場合で零本である。[印も母数もない有理曲面の集合](../../sections/reflection_surface_sets_inverse.tex) の任意の非可算部分から三次元のアーベル圏とその有界導来圏が復元できる。

### 反転の鉛筆が持つ対称性と曲面の数

滑らかな四次で差が非捩れのとき、[ファイバー上の置換と反転](../../sections/reflection_surface_deck.tex) が周期の安定化群を与える。可算個の例外を除いて [一つの商から得る曲面の数](../../sections/reflection_surface_deck_action.tex) は八、四、二であり、[三つとも同じ二束で実現](../../sections/reflection_surface_deck_examples.tex) できる。

### 反転で不変と仮定しない中心の復元

[二次双対での検出](../../sections/reflection_bicenter.tex) と [Clifford代数への極限](../../sections/reflection_bicenter_clifford.tex) を合わせると、商で反不変中心が現れ得るのは特別な四重直線だけである。[四重直線での積と持上げ](../../sections/reflection_bicenter_lift.tex) から、反対階数八で二次中心全体は鉛筆の双対に等しい。

### 射影中心が支配する曲線

標準四頂点折り畳みが多項式恒等式を満たせば、成分を問わず [因子類群の一定倍が有限生成](../../sections/reflection_center_curves.tex) である。直線束の引戻しと曲線への制限から [射影中心が支配する曲線は有理](../../sections/reflection_center_curves_rational.tex) と分かる。射影中心自体の有理性は仮定しない。

### 鉛筆が途中で分解しないこと

反対階数八で一般点が中心上有限なら [四頂点の射影中心の関数体](../../sections/reflection_center_base.tex) は一般点の中心である。[二次中心の次元による判定](../../sections/reflection_center_base_pencil.tex) は、この体の中で鉛筆の底の非自明な有限被覆を排除する。

### 偏極の差の位数と一般点の次数

[各成分で二つのノルムが等分する](../../sections/reflection_norm.tex) ことから、被約商での行列の階数を決める。[局所環で可逆な小行列](../../sections/reflection_norm_nilpotent.tex) を使うと、等分がCartier因子そのものに持ち上がる。一般点が中心上有限なら [二偏極の差の位数の二倍が次数を割る](../../sections/reflection_norm_degree.tex)。四枝加法型と非被約型でも必要条件が適用でき、いずれも中心上有限ではない。

### 楕円対合の四対と三対性

滑らかな曲線で対合の商を経由し、四対を保つ置換の全体がモノドロミーになるときも、[曲面の圏の集合から鉛筆が戻る](../../sections/reflection_triality_inverse.tex)。相手の鉛筆は任意でよい。

* [変動の階数四](../../sections/reflection_triality_pairs.tex) から相手の対合を検出する。周期で定数の三軸を保つ群は動く四次元空間で [W(F4)](../../sections/reflection_triality_roots.tex) を誘導する。
* [次数と平行移動の比較](../../sections/reflection_triality_degree.tex) で残る異なる群の可能性は、[五つの中間曲線](../../sections/reflection_triality_spin.tex) の種数と三分割への作用で除ける。
* 束を `4[0]±ℓ` と書く。ℓ が奇数位数で、[順序付き被覆の対称性が四次元表現とともに延長](../../sections/reflection_triality_extension.tex) されれば、母数を同一視する三次写像が現れる。

```sh
python3 computations/reflection_triality.py
python3 -m unittest discover -s tests -p test_reflection_triality.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_triality import even_partner
counts, moves, profiles = even_partner()
print(sum(counts.values()), len(counts), len(profiles), max(n for _, n in profiles))
PY
```

四対を保つ置換で恒等以外の383個から18種の組が出る。五曲線の種数が許す八候補はどれも三分割を動かす分岐が高々二つである。

### 三対性の鉛筆を分岐から作る

[短根と長根の二つの三次写像](../../sections/reflection_triality_cubics.tex) は、座標を選べばどちらも `u³−3u` である。全分岐値を共有し、ほかにそれぞれ単純分岐値を二つ持つ。短根側の二値は役割で区別する。

* [分岐の三型](../../sections/reflection_triality_profiles.tex) では、四値が相異なるときに三つ、一値を共有する二つの型で一つずつの [楕円曲線の鉛筆](../../sections/reflection_triality_descend.tex) が得られる。それぞれ同時二捩れ移動は自明である。
* [重複度と二次同種写像](../../sections/reflection_triality_lifts.tex) から第二の型でちょうど一つの追加がある。束の点が奇数位数なら、有限個の例外を除いて各圏を与える母数は元の三つ、追加の六つとなる。
* 二つの三次写像の値を等しくして [共役二点を持つ平面三次曲線](../../sections/reflection_triality_plane.tex) を作る。滑らかなときは非零二捩れ点を一つ指定し、節点なら二枝で分岐する二重被覆を使う。[三か所で対を選ぶ逆構成](../../sections/reflection_triality_trigonal.tex) で四枚と残る分岐四点を復元できる。楕円曲線の次数零の点を符号を除いて加えれば無標識の圏の分類になる。二倍が零の点は除く。この点が奇数位数なら、母数を忘れた八点の圏の任意の無限部分で三次元の圏が決まる。

```sh
python3 computations/reflection_triality_profiles.py
python3 -m unittest discover -s tests -p test_reflection_triality_profiles.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_triality_profiles import candidates, counts, rows
parts = rows()
good = [v for v, ok in candidates(parts) if ok]
print(len(parts), len(list(candidates(parts))), [counts(parts, v)[1152]//576 for v in good])
PY
```

計算は非自明な1151元、数値の22行、種数と微分の条件を満たす10候補を経て、二つの符号が独立な三型に至る。生成する組の同時共役類の個数は `[3, 1, 1]`。慣性の持上げと固定部分の余次元も検算する。

### Hesse鉛筆の二曲線と三捩れ

上の三対性の分類には [複比一つでの逆構成](../../sections/reflection_triality_crossratio.tex) がある。Hesse鉛筆の滑らかな二曲線を `p,q` とし、九変曲点で三捩れを同定する。これは [Weil対を保つ三捩れの同型](../../sections/reflection_triality_hesse.tex) を持つ二楕円曲線の幾何である。

* `φ(v)=(4−v³)/(3v²)` はHessianを取り、[固定した j=0 の楕円曲線上の √−3 倍](../../sections/reflection_triality_lattes.tex) からも得られる。`p,q` は相異なり、像も相異なり、互いを交換しないものを取る。
* [第一の曲線](../../sections/reflection_triality_parameters.tex) を変曲点から射影した座標を `x` とし、`(x−p)(φ(x)−q)/((x−q)(φ(x)−p))` を使う。同時に三捩れの基底を替えても同じ鉛筆になる。全ての j で実例がある。`p=φ(q)` のときだけ追加の二次同種写像を選べる。
* [三つの二次曲線網](../../sections/reflection_triality_net.tex) を入れ替える群は [S3 である](../../sections/reflection_triality_quartic.tex)。一節点への退化では二つが同じ基点自由な網で合流する。単独で残る一つは四次式に共通一次因子が生じ、曲線は滑らかなままか、有理曲線二本が二点で交わる。

```sh
python3 computations/reflection_triality_hesse.py
python3 -m unittest discover -s tests -p test_reflection_triality_hesse.py
PYTHONPATH=computations python3 - <<'PY'
import sympy as sp
from reflection_triality_hesse import ratio, x
a = sp.Integer(3)
b = (4-a**3)/(3*a**2)
for l, m in ((a, 5), (a, b), (b, a)):
    A, B = [sp.Poly(f, x) for f in sp.fraction(ratio(x, l, m))]
    print([f.gcd(f.diff()).degree() for f in (A, B, A+3*B, 3*A+B)])
PY
```

この三例の重複分の次数は順に `[0,0,0,0]`, `[1,0,2,0]`, `[0,1,0,2]`。行列式と余核の証明、二次同種写像と圏の復元は本文を参照する。

### 一節点の三対性と種数2の三重被覆

Hesse鉛筆で片方の曲線が他方のHessianとなる場合には、[一点で全分岐する三重被覆](../../sections/reflection_cayley_cover.tex) が二つの向きと二次同種写像による追加をまとめる。

* [種数2の抽象曲線](../../sections/reflection_cayley_stable.tex) は `r²=(t²−4)(t³−3t+a)`。被覆を忘れても不変量から `A=a²` が決まる。`A=4` の二節点と無限遠の一節点で安定化し、粗空間内の射影直線となる。
* `A≠0,4` で [三本の曲線のうち一つと束の点を指定](../../sections/reflection_cayley_categories.tex) する。順に [Jacobi多様体の直交補](../../sections/reflection_cayley_complement.tex)、[符号の二次被覆](../../sections/reflection_cayley_hessian.tex)、三重被覆の標的であり、平面三次曲線、そのHessian、その [Cayleyan](../../sections/reflection_cayley_dual.tex) でもある。三捩れの貼合せも九変曲点と二次商で戻る。
* [三本の具体式](../../sections/reflection_cayley_maps.tex) は `A=0` でも基点自由で、最初の二本が同型となる。この点は四対の全モノドロミーの範囲を出る。点の同一視は四次単位根まで増える。
* 安定曲線の直線は [例外平面の直線](../../sections/exceptional_moduli.tex) と一節点の一点で異なる接線を持って交わり、[二捩れ点付き楕円四次型の二つの楕円商の曲面](../../sections/reflection_cayley_negative.tex) と滑らかな四点と二節点の一点を共有する。ここで比較するのは補助曲線の同型類である。

```sh
python3 computations/reflection_cayley.py
python3 computations/reflection_cayley_sextic.py
python3 -m unittest discover -s tests -p test_reflection_cayley.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_cayley_sextic import b, c, parameter, sextic
for f in (sextic(3), sextic(0), sextic(2), c*b*b*(b**3+c**3)):
    print(parameter(f))
PY
```

逆計算は `9, 0, 4, oo` を返す。この関数は像の上で用いる。任意の六次式の所属を判定する機能は含まない。

### 交代群を含むときの指数による判定

反対階数8の鉛筆の被約ファイバーに付属する二次式商の圏を [八点稿](../../papers/octads.tex) の `t:period`, `c:small` で比較する。[母数も重複も忘れた集合からの復元](../../sections/reflection_octad_inverse.tex) は、整な種数一曲線上でモノドロミーが $S_8$ または $A_8$ のときに使える。比較相手の曲線や群にはこの制限はない。[二捩れによる二類](../../sections/reflection_octad_torsion.tex) は、一般の鉛筆で差の位数が4以上の偶数なら、母数を揃えても全ての被約ファイバーで同じ曲面の圏を与える。

```sh
python3 computations/reflection_octads.py
python3 -m unittest discover -s tests -p test_reflection_octads.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_octads import node_degree
print(node_degree(4,4)*20160/4)
PY
```

[三十六の部分系](../../sections/reflection_octad_weyl.tex) の根の交わりの大きさと直交する符号なし二根の組数を調べ、[Hurwitzの計算](../../sections/reflection_octad_hurwitz.tex) を検算する。分岐の巡回型の候補は正規化の種数が1なら7,029通り、0なら2,962通りである。各候補の被覆の存在は仮定しない。最後は [節点での四点の和](../../sections/reflection_octad_singular.tex) の次数の下限648を与える。尖点の場合は加法群上の差から下限1,260を得る。

## 心の差が残る有限集合と反復拡大

[第一拡大の持上げと切断の左作用](../../sections/derived_two_actions.tex) が、[有限個の周期的な単純対象を除いた全コホモロジーの一致](../../sections/derived_finite_support.tex) を与える。標準対象の像で余分なコホモロジーが曲線に沿って残るなら、左作用の有限生成性から反標準方向の自己準同型の次元が非有界になる。一方、第一拡大の持上げとEuler数から有界となる。

```sh
PYTHONPATH=computations python3 - <<'PY'
from sympy import Matrix, Symbol
from verify_derived_bidual import hilbert
n = Symbol("n")
L = Matrix([[1,-2,1,0],[0,1,-2,1]])
H = Matrix(4,4,lambda i,j: hilbert(4*n+j-i))
print((L*H*L.T).applyfunc(lambda x: x.expand()))
print((H*L.T)[0,:].applyfunc(lambda x: x.expand()))
PY
```

二階差分どうしで零行列となり、階数一の標準対象からは $4n+3,4n+4$ が残る。これは [数値格子](../../sections/derived_lattice.tex) で基底を $1,x,x^2,x^3$ とした計算である。

[最小の例外集合](../../sections/derived_periodic_test.tex) は移した標準列の四項から、非零次数のコホモロジーと零次の評価射の核、余核の組成因子を取り、反標準移動で閉じて作る。単純のHilbert多項式を定数1に限定しない。一軌道については [反復拡大のLoewy長の有界性](../../sections/derived_orbit_algebra.tex) が [非自明な捻りの存在](../../sections/derived_orbit_twist.tex) に必要十分である。基本代数 $B$ の次元と単純の定数Hilbert多項式 $d$ から、生成元による点の係数 $d^2\dim B$ が決まる。二つ以上の軌道での生成元や関係式がこれだけで決まるとは限らない。

### 四対の偶数符号と二次同種写像

[三つの枠](../../sections/reflection_spin.tex)で順序付きの四対を同時二捩れ移動で割る。
[ずれを測る三つの準同型](../../sections/reflection_spin_character.tex)により一座標から
全ての八点が決まるかどうかを調べる。[巡回表](../../sections/reflection_spin_branch.tex)の
`v` は元の枠、`j,k` は残りの二つである。
[四つの不動点の像](../../sections/reflection_spin_single.tex)が一点なら三枠とも鉛筆。
二点なら[二次同種写像で割って](../../sections/reflection_spin_base.tex)
[分岐の違う二重被覆](../../sections/reflection_spin_second.tex)が二本目を与える場合だけが残る。

```sh
python3 computations/reflection_spin.py
python3 -m unittest discover -s tests -p test_reflection_spin.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_spin import CASES, example
print([[x[0] for x in example(c)[1]] for c in CASES])
PY
```

最後は `[[192, 96], [192, 192]]`。
[二例](../../sections/reflection_spin_example.tex)とも元の八点と四文字で指数の和は16と6。
二つ目では両側で全ての分岐値が共通の直線の同じ三点の上にあり、
[圏の復元](../../sections/reflection_spin_categories.tex)の奇数位数5以上の条件で、
全被約ファイバーの八点の圏の集合は等しく三次元の圏は異なる。
計算は局所モノドロミーと群を検算する。圏の同値の判定には反転稿と八点稿を使う。

### 四つの不動点が同じ値になる反転と井草四次

[四つの極](../../sections/reflection_poles.tex)の主部の係数を平方に書き、
平方根のどの符号付き和も零にならないことを検査する。
この条件は変動の階数が4であることと同値である。
[二元正四面体群も含む](../../sections/reflection_poles_groups.tex)
[八点の圏の比較](../../sections/reflection_poles_compare.tex)が使える。
[井草四次の六座標](../../sections/reflection_poles_igusa.tex)のうち
初めの三つは相異なる。最初の一つが三次元の圏の印で、
残りの組は楕円曲線の非零二捩れで添字を付ける。

```sh
python3 computations/reflection_poles.py
python3 -m unittest discover -s tests -p test_reflection_poles.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_poles import igusa, reflection
a = (1, 2, 4, 8)
print(igusa(a), igusa(reflection(a)))
PY
```

最後の二組では一番目と三番目だけが交換される。
[印を忘れる操作](../../sections/reflection_poles_mark.tex)は、束のパラメータが奇数位数なら
有限個を除く全ての八点の圏を残し、奇数位数5以上では全被約ファイバーを使える。
[一類か三類か](../../sections/reflection_poles_one.tex)の例を併記した。
テストは恒等式、三枠の群作用、局所置換の生成群を対象とする。

井草四次の[三次の式と逆の二乗](../../sections/reflection_poles_dual.tex)で、
[六点のペンタッド](../../sections/reflection_humbert_brackets.tex)を得る。
[境界](../../sections/reflection_poles_boundary.tex)で共通の三つの値に退化しても
三対を添字とする楕円曲線が残る。
[逆構成と十本の直線との関係](../../sections/reflection_poles_curve.tex)で使う次数20の式は
`check_boundary` が係数ごとに検算する。次の三例では
`genus 2`、`two elliptic curves`、`one elliptic curve` の順に出力する。

```sh
PYTHONPATH=computations python3 - <<'PY'
import sympy as sp
from reflection_poles import stratum
print([stratum(a) for a in [(1, 2, 4, 9), (1, 2, 4, 8), (1, sp.I, 2, 2*sp.I)]])
PY
```

### 四極の三分割と二捩れ点付き楕円四次型の五点配置

[平方を含まない四次の鉛筆と三枚被覆の往復](../../sections/reflection_resolvent.tex)で
[平面三次と直線](../../sections/reflection_resolvent_net.tex)を作る。
[三次元の圏](../../sections/reflection_resolvent_flag.tex)には
直線上の射影中心ともう一点、三次曲線上の非零二捩れを指定する。
[三つの枠](../../sections/reflection_resolvent_marks.tex)は
[対称性で一致する場合](../../sections/reflection_resolvent_symmetry.tex)も含め、
三分割の被覆を同定すれば非零二捩れを一度ずつ使う。
[直線上の二点の交換](../../sections/reflection_resolvent_exchange.tex)は圏の同値類に作用する。

```sh
python3 computations/reflection_resolvent.py
python3 -m unittest discover -s tests -p test_reflection_resolvent.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_resolvent import counts
print([(6-2*k)*counts(k)[1] for k in range(3)])
PY
```

[分岐値を固定した数](../../sections/reflection_resolvent_counts.tex)は
置換の積と同時共役からも得られる。最後は `[720, 108, 12]`。
[楕円曲線の指定](../../sections/reflection_resolvent_degree.tex)は一般の曲線を使い、
この三つの数では標的を同定して数える。
[二捩れ点付き楕円四次型への対応](../../sections/reflection_resolvent_negative.tex)には
直線と三次曲線の交点を一つ追加で指定する。二次因子の規格化は非零二捩れを使う。
[対応のファイバー](../../sections/reflection_resolvent_kummer.tex)は
通常は楕円曲線の自己積のKummer曲面と双有理、例外値では有理である。
五点からの種数二曲線は常に二つの楕円商を持つ。井草四次からの曲線と区別する。

### 四極の七百二十類の群

[六つの互換の列への作用](../../sections/reflection_hurwitz.tex)が三枚被覆の40組を動かす。
[偶奇の制約](../../sections/reflection_hurwitz_sign.tex)を二元体上の消去で求め、
[四枚被覆の全群](../../sections/reflection_hurwitz_blocks.tex)を決める。

```sh
python3 computations/reflection_hurwitz.py
python3 -m unittest discover -s tests -p test_reflection_hurwitz.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_hurwitz import actions, signs, multiply
g = actions()[1][0]
print(signs(multiply(g, multiply(g, g))).bit_count())
PY
```

40文字の群の位数は25920、120文字は推移的で、最後は12。
各極超平面から極自身を除いた40組のベクトルの階数は16であり、
全ての向きを同時に変える検査の階数は係数104、拡大105となる。
[臨界値の計算](../../sections/reflection_hurwitz_critical.tex)では同一の
二元六次式の二表示を使う。三乗根を標数13で3と置く。
[極超平面の入射](../../sections/reflection_hurwitz_incidence.tex)で臨界値を分離し、
[直線の選択の独立性](../../sections/reflection_hurwitz_independence.tex)から
[七百二十類と二百四十通りの全群](../../sections/reflection_hurwitz_result.tex)を得る。
各直線の上の二捩れを選ぶ操作と、直線の選択を区別する。

### 四極での次数一の曲面と縮約

[反標準鉛筆の基点を避ける曲線](../../sections/reflection_sextic.tex)から
[圏を復元](../../sections/reflection_sextic_categories.tex)する。
六つの単根のときは[種数二の曲線への制限](../../sections/reflection_sextic_roots.tex)で
根の六本組を三捩れの直線に移す。
[四組ずつの直交](../../sections/reflection_sextic_pairing.tex)は極大等方群に対応する。

```sh
python3 computations/reflection_sextic.py
python3 -m unittest discover -s tests -p test_reflection_sextic.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_sextic import incidence, table
planes = incidence()[1]
print(len(planes), [r[-1] for r in table()])
PY
```

四つの A₂ を三元体の自己直交符号で貼った E₈ で、三つ組の座標を同時に巡回させる。
根240本、六角形40組、互いに直交する四組の選び方40通りとなる。
[根への作用](../../sections/reflection_sextic_group.tex)と
四枚被覆の群は異なる。[合流](../../sections/reflection_sextic_limits.tex)では
三枚被覆の組紐による独立の数え上げを
[三乗の座標と曲線の表](../../sections/reflection_sextic_count.tex)に照合する。
最後の出力は 40 と [240, 54, 12, 2] で、後者は全ての合流点で三重分岐する場合の本数である。

[二本を縮約](../../sections/reflection_sextic_cubic.tex)すると
[巡回三次曲面の直線](../../sections/reflection_sextic_lines.tex)が順に27、15、7本あり、
全特異点を通るものが27、6、1本である。
一対だけの合流では[楕円曲線上の三等分点](../../sections/reflection_sextic_division.tex)が
三枚被覆を与える。圏を得るにはさらにその源の二捩れと直線上の印を使う。

## 反転の二重被覆と捻りの自由基底

[反対階数6の核](../../sections/clifford_kernel_group.tex) は、行列式四次の孤立した階数2の点ごとに一つの自由群を持つ。三重点と特異曲線は [完備局所代数](../../sections/clifford_kernel_local.tex) で除く。$A_{2m-1}$ の点では [傾斜複体を厚さ1に戻す](../../sections/clifford_kernel_descent.tex) ことにより、通常二重点だけで [Walsh独立稿](../../papers/walsh-equivalences.tex) の `l:conifold`, `l:stab` とその証明にある安定性条件の計算を使う。Todaの定理を厚さ2以上の点で仮定する必要はない。

[二平面の順序と非負整数による基底](../../sections/clifford_kernel_action.tex) では、標準列の一位置の移動は順序を交換し、射影安定群は二平面を移す。小解消の曲線上の直線束から [評価の捻り](../../sections/clifford_kernel_twists.tex) を作り、順序を選んだときの生成元の一方を得る。局所では $B_m=\mathbb C[z]/(z^m)$ 上で頂点に階数 $j+1,j$ の自由加群を取り、二本の矢を次数 $j-1$ の二変数斉次式に対する二つの座標の乗法、逆向きの矢を零にする。これは直線束の切断上の表示である。

```sh
python3 computations/clifford_kernel.py
python3 -m unittest discover -s tests -p test_clifford_kernel.py
PYTHONPATH=computations python3 - <<'PY'
from clifford_kernel import check
for j in range(3):
    print(check(3,j))
PY
```

二頂点で $Z$ を $z$ の乗法、順方向の二本を $x,y$、逆を $a,b$ とする。$Z$ の中心性と、偶代数の二つの対角成分における $xb+ya=2Z^m,\ bx+ay=2Z^m$ を線型化する。これらは必要な関係なので、微分の核を基底変換の接空間で割った次元が零なら第一自己拡大も零である。$1\le m\le4,\ 0\le j\le3$ の両順序で自己準同型の次元 $m$ と剛性を検算する。最後の例での点の係数は $3,27,75$ となる。群の自由性と尽性は証明による。

## 四次曲面の鎖と被覆

反転の反対階数6で行列式四次が正規かつ三重点を持たない場合、特異点 $A_{2m_i-1}$ の組は10の分割に対応する。[滑らかな部分の線束の捩れ](../../sections/reflection_chain_codes.tex) を加えると46型となる。[三つの原始埋込みと鎖の切断](../../sections/reflection_chain_lattices.tex) で全てを実現する。捩れがある4型には、[種数7または11の偏極K3曲面を与える巡回被覆](../../sections/reflection_chain_covers.tex) があり、不変切断からもとの圏に戻る。鎖が $r$ 本なら型を保つ局所次元は $r-1$ である。

```sh
python3 computations/reflection_chains.py
python3 -m unittest discover -s tests -p test_reflection_chains.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_chains import nearby
print(sorted(a for a,k in nearby((9,1),3,(6,0)) if k>1))
PY
```

巡回性を仮定せず、各分割で極小ノルムを使って等方的部分群を列挙する。三つの貼合せでは反等長性を判別群の全元で確かめる。[局所変形](../../sections/reflection_chain_families.tex) の計算では、切れ目の係数が整数になる捩れ元を数える。異なる型の間で特殊化できる組は推移的なものを含めて661組となる。最後の例で3重被覆が残るのは $9+1$ と $6+3+1$ と $3+3+3+1$ である。表の数値作用の生成元は $m_i$ の最大公約数である。

## 同じK3曲面上の二つの反転の型

$A_{17}+A_1$ と $2A_9$ のうち、滑らかな部分の捩れがそれぞれ位数3と5の二曲線を取る。
[除く周期と偏極を交換する際の壁](../../sections/reflection_fricke_periods.tex) は一致する。
どちらの圏も [次数2の同種写像を双対で割ったデータ](../../sections/reflection_fricke_isogenies.tex) で復元できる。
双対で固定される二点は除く。[同種写像の両端が同型になる一点](../../sections/reflection_fricke_lines.tex) だけで前者の四次に一本の直線が生じる。後者に直線はない。

```sh
python3 computations/reflection_fricke.py
python3 -m unittest discover -s tests -p test_reflection_fricke.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_fricke import rectangular
print(rectangular(105))
PY
```

[偏極を忘れたときの重複](../../sections/reflection_fricke_kummer.tex) を、判別群の貼合せとは独立に、周期に直交する原始法線の列挙と二次形式の簡約で調べる。最後の例は超越格子のGram行列が対角成分 $4,210$ の場合で、法線の第一・第三成分が $(105,1),(35,3),(21,5),(15,7)$ の四つとなる。同じK3曲面上で二型を合わせて八つの導来同値類を得る。次数2のKummer曲面への有理写像の存在にはMorrisonの定理を用いる。この有理写像は圏の復元には不要である。

## 楕円曲面上での偏極交換

[共通の楕円曲面](../../sections/reflection_fibers_weierstrass.tex) を $y^2+(1+\beta t)xy+t^4y=x^3$ とする。
[二次同種写像の座標](../../sections/reflection_fibers_parameter.tex) と $\beta^4=-64(s+2)$ で結ばれ、$\beta^4=0,-256$ を除く。$\beta^4=-81$ では三重被覆の側だけに直線が生じる。[二つの縮約の図と因子](../../sections/reflection_fibers_exchange.tex) で四次を同時に作り、偏極の平均を取ると種数5の完全交叉になる。

```sh
python3 computations/reflection_fibers.py
python3 -m unittest discover -s tests -p test_reflection_fibers.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_fibers import cover_orders, degrees, polarizations
for p,e in [(3,1),(5,3)]:
    print(p, [(k,cover_orders(e)[k]) for k in degrees(polarizations()[p])])
PY
```

交点格子で $F$ に二本の鎖の基本ウェイトを加える計算と、$I_{12},IV^*$ の基本ウェイトで表示する計算を照合する。図の $-P$ はコードで `Q` と書く。二つの偏極の交点数は12、平均の平方は8である。[三重と五重の被覆](../../sections/reflection_fibers_covers.tex) は順に $ty$ の三乗根、$t^3y$ の五乗根で与えられる。上の例では縮約しない曲線上の位数が順に $(3,-9,3,0)$ と $(10,5,-15,0)$ になる。三次同種写像の式と商の判別式も記号計算で照合する。

## 巡回被覆と種数二の曲線族

四型の巡回被覆について、[固定点を除いた被覆](../../sections/reflection_cover_integral.tex) と例外曲線の法 $p$ の像から [超越格子の引戻しの指数](../../sections/reflection_cover_change.tex) を得る。$3+3+3+1$ 型だけに変化があり、判別式48の格子の法3の根基の直線が超越格子の法3の像に入るとき指数3、他では指数1となる。

五重被覆では [トリゴナルな種数5の曲線](../../sections/reflection_pentagon_curves.tex) の位数5の部分群が一意に決まり、対合による [種数2の商と実乗法](../../sections/reflection_pentagon_quotient.tex) が得られる。商の式は $z^2=5r^6-4\alpha r^5+10r^3+1$ で、印のない曲線が $c=\alpha^3$ を決める。この曲線は $\overline{\mathcal M}_2$ 内の射影直線を動く。圏を復元するには、[この直線への次数4の射](../../sections/reflection_pentagon_moduli.tex) を源の同型を除いて取る。有限非零の分岐値が $d$ なら、楕円曲面の係数を $\beta^4=-256d/27$ で復元できる。

```sh
python3 computations/reflection_pentagon.py
python3 -m unittest discover -s tests -p test_reflection_pentagon.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pentagon import X, Y, a, sextic, parameter
g = sextic.subs(a,2).subs({X:X+2*Y, Y:3*X+Y}, simultaneous=True)
print(parameter(g.expand()))
PY
```

最後の例では座標変換後の二元六次式から $c=8$ を得る。三次と五次の写像の式、二面体群の対合、判別式、六次式の交代縮約、二節点の極限と四枚の写像の導関数を直接照合する。Jacobi多様体の自己準同型環を非常に一般の点で決定する証明には、消滅サイクルと実乗法の二つの固有空間のモノドロミーを用いる。

## 五つの三次曲面が動く種数3曲線

二つの型の [種数2曲線の族](../../sections/reflection_pentagon_moduli.tex) に対して、上のペンタッドによる [五次の射](../../sections/reflection_icosahedron_marks.tex) を取る。一般に一つの印が判別式5の実乗法で除かれ、他の五つから得られる三次曲面を正二十面体群が置換する。元の楕円曲面の底に戻すと [種数3の超楕円曲線](../../sections/reflection_icosahedron_curve.tex) になる。

[八次式の条件](../../sections/reflection_icosahedron_octics.tex) は特別な二点を一意に定め、射を忘れた曲線から二つの型に各一つの圏を復元する。三つの [安定極限](../../sections/reflection_icosahedron_stable.tex) を含め [粗モジュライに閉埋込み](../../sections/reflection_icosahedron_boundary.tex) となる。[八点には交代群](../../sections/reflection_icosahedron_branch.tex) が作用し、[一次ホモロジー上ではZariski閉包が全シンプレクティック群](../../sections/reflection_icosahedron_monodromy.tex) になる。

[検算](../../computations/reflection_icosahedron.py) は五点の残りの係数と除外値、八次式への変換、分岐と不変量、無限遠の二成分、二百十組の消滅サイクルの法2での線型包を確認する。最後の例は八次式の不変量から元の曲面の母数を取る。

```sh
python3 computations/reflection_icosahedron.py
python3 -m unittest discover -s tests -p 'test_reflection_icosahedron.py'
PYTHONPATH=computations python3 - <<'PY'
from reflection_icosahedron import b, invariants
from sympy import expand
i2, i3, ratio = invariants()
parameter = expand((110224-18095*ratio/2)/7)
print(parameter, parameter.subs(b, 2))
PY
```

## 反転の二曲線の三つの極限

双対により固定される二次同種写像に向かうと、[四次曲面の二つの退化](../../sections/reflection_limits_quartic.tex) になる。$\kappa=-256$ では対称表示の基点が一つでき、$\kappa=0$ では二次曲面の二重被覆になる。後者の分岐曲線は [二つの三次写像のグラフ](../../sections/reflection_limits_graphs.tex) で、その合成の固定点は重複度 $(9,1)$ または $(5,5)$ となる。同じ重複度ごとに二組あり、四次偏極から来るのは位数4の対称性を持つ組である。[安定写像への延長](../../sections/reflection_limits_maps.tex) では、尖点 $\kappa=\infty$ だけが三乗写像と一次写像の貼合せになる。

```sh
python3 computations/reflection_limits.py
python3 -m unittest discover -s tests -p test_reflection_limits.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_limits import cubic, fourth_order
for b in (3,-1):
    print(cubic(b), fourth_order(b))
PY
```

格子の出力は正定値Gram行列の三成分、判別群の位数、図式と射影の置換群の位数、判別群への像の位数、向きを保つ等長群の位数、グラフの対の自己同型群の位数である。最後の例では合成の固定点を切る式が $8X^9Z$ と $-8X^5Z^5$ になり、二直線の交換と $i$ 倍を組み合わせた変換でグラフが移る。

## Walshの孤立特異点に集まる節点とBrauer群

[正則部分の二次整数格子](../../sections/walsh_milnor.tex) により、どの孤立特異点の組でも [Milnor 格子の直和は階数六十の交代格子に入る](../../sections/walsh_milnor_vanishing.tex)。[各点に集まる節点の個数](../../sections/walsh_milnor_balance.tex) は Milnor 数とリンクの第二 Betti 数の和の半分で、変形に依存しない。

[リンク上での大域の像](../../sections/walsh_link.tex) と [三十節点の消滅球面](../../sections/walsh_link_nodal.tex) から [二つの Lagrange 部分群の交わり](../../sections/walsh_link_intersection.tex) が決まる。[Brauer 群の位数公式](../../sections/walsh_link_order.tex) はリンクの捩れと生成元の局所位数で書ける。

[局所式 xy=f の枝の値](../../sections/walsh_suspension.tex) の差が節点の印になる。[二枝から四枝までで全て滑らか](../../sections/walsh_suspension_colors.tex) であり、[局所交点数を奇偶で分ける](../../sections/walsh_suspension_count.tex) と二十点と十点を別々に回収する。

[例外集合上の三次ホモロジー](../../sections/walsh_unramified.tex) を使い [正則部分からの不分岐判定](../../sections/walsh_unramified_test.tex) と [指数の公式](../../sections/walsh_unramified_local.tex) を得た。[全リンクに捩れがなければ抽象中心と不分岐生成元で圏を分類](../../sections/walsh_unramified_abstract.tex) し、二重被覆では向きを忘れられる。

[枝の同時分解](../../sections/walsh_chain.tex) は被約Walsh近傍全体で底変更なしに可能である。[各順序の小解消の例外鎖](../../sections/walsh_chain_resolution.tex) で [連続する積のイデアルの次数](../../sections/walsh_chain_degrees.tex) が各成分を区別する。

[巡回商曲面での分裂](../../sections/walsh_flag.tex) と [二行二列表示](../../sections/walsh_flag_matrix.tex) から、[完備代数は枝の完全旗](../../sections/walsh_flag_order.tex) で書ける。[法四の巡回順序と間隔](../../sections/walsh_flag_weights.tex) が旗と単純の各頂点次元を復元する。

[階数一イデアルの持上げ](../../sections/walsh_flaglift.tex) から [局所代数が延びるArtin変形](../../sections/walsh_flaglift_order.tex) は全枝の分解を保つものと一致し、[無限小自己同型は内的](../../sections/walsh_flaglift_rigid.tex) である。

[枝を延ばす障害の長さ](../../sections/walsh_deltalocus.tex) は節点数に等しい。[半普遍底の滑らかな部分空間](../../sections/walsh_deltalocus_base.tex) は [最大節点数の軌跡の被約閉包](../../sections/walsh_deltalocus_nodes.tex) であり、その Artin 点がちょうど局所代数の延びる変形である。

[滑らかな反標準切断と窓の接写像](../../sections/walsh_sliceperiod.tex) から [全中心を保つ変形と偏極 K3 の形式変形](../../sections/walsh_sliceperiod_smooth.tex) を同定する。[不分岐類の非消滅](../../sections/walsh_sliceperiod_finite.tex) で安定群が有限となり、中心を保つ条件を外せる。

[分解を保つ中心の変形上で代数層を貼る](../../sections/walsh_patch.tex) と、[経路と四周期の復元](../../sections/walsh_patch_paths.tex) により [特殊ファイバーを同定した変形の自然な全単射](../../sections/walsh_patch_inverse.tex) を得る。

[導手の定める長さ三十の部分スキーム](../../sections/walsh_conductor.tex) により [中心の変形の法空間](../../sections/walsh_conductor_normal.tex) と [二重被覆を保つ十四次元の変形](../../sections/walsh_conductor_branch.tex) が分かる。

[切断を固定した剛性](../../sections/walsh_polars.tex) から [三次式でも評価は全射](../../sections/walsh_polars_cubic.tex) となり、[偏微分の空間から四次中心を復元](../../sections/walsh_polars_inverse.tex) できる。

[三十節点の既約成分](../../sections/walsh_severi.tex) の中で [合流する節点の平坦極限](../../sections/walsh_severi_flat.tex) を求める。[境界での欠損公式](../../sections/walsh_severi_defect.tex) は窓を持たない点にも適用できる。

[正則部分の第二 Betti 数が一の極限の切断](../../sections/walsh_limitcut.tex) に [近くの中心の印を運ぶ](../../sections/walsh_limitcut_mark.tex)。[捻った K3 から構成した別の模型](../../sections/walsh_limitcut_model.tex) と元の族は一般の切断上の恒等を保って比較できる。

切断を固定する表示を [四次型](../../sections/walsh_fixcut.tex) と [二重被覆型の近く](../../sections/walsh_fixcut_double.tex) で正規化する。[切断の上で指定した同型が極限に延びる](../../sections/walsh_fixcut_limit.tex)。

[孤立中心の実現条件](../../sections/walsh_severiclass.tex) は指定した既約成分への所属と、Milnor 数とリンクの第二 Betti 数の総和が六十となること。[近くの三十節点から来る生成元](../../sections/walsh_severiclass_image.tex) を選ぶと [無標識の圏と有界導来圏の同値類](../../sections/walsh_severiclass_pair.tex) を分類できる。

[切断上への自己同型の制限](../../sections/walsh_constcut.tex) は単射で、[表示の十五次元の自由度](../../sections/walsh_constcut_frame.tex) が [近傍での軌道の分離](../../sections/walsh_constcut_proper.tex) と両立する。

[切断の変形から構成した滑らかな枝](../../sections/walsh_severibranch.tex) は [三次の位数四の巡回部分群と一対一対応](../../sections/walsh_severibranch_all.tex) する。[欠損零で正規化は滑らか](../../sections/walsh_severibranch_normal.tex) で、その上で二つの向きと八つの窓の印を比較できる。

[窓と表示の空間の既約性](../../sections/walsh_eightcover.tex) から、[二面体群の八枚の有限エタール被覆](../../sections/walsh_eightcover_global.tex) が正規化の上で連結だと分かる。

[任意の滑らかな切断上の印付き同型の一意な延長](../../sections/walsh_opencut.tex) は四束の安定性を仮定しない。[実現する印の空間は開](../../sections/walsh_opencut_torsor.tex) で [候補全体の有限被覆は連結](../../sections/walsh_opencut_period.tex) となる。

[切断上の非零の矢の一般階数は三以上](../../sections/walsh_smallrank.tex) であり、[この下限は変形で保たれる](../../sections/walsh_smallrank_open.tex)。[小階数のEuler数の符号](../../sections/walsh_smallrank_euler.tex) を安定性なしで制御できる。

[行 I](../../sections/walsh_smallwalls.tex) と [行 II、III、IV](../../sections/walsh_smallwalls_two.tex) の障害はいずれも Euler 数から排除される。[滑らかな全切断で四束は安定](../../sections/walsh_smallwalls_all.tex) であり、開部分の像を格子だけで判定できる。

[正規 K3 切断環の負次数の導分の消滅](../../sections/walsh_singularsep.tex) を使い、[二次錐も含む表示の正規化](../../sections/walsh_singularsep_shape.tex) と [特異な切断の同定を固定した極限の分離](../../sections/walsh_singularsep_limit.tex) を得る。

[各矢の行列式が定める有限射](../../sections/walsh_normsep.tex) が [窓の射影枠の退化を排除](../../sections/walsh_normsep_limit.tex) し、[切断を固定した窓同型の極限](../../sections/walsh_normsep_faithful.tex) を与える。

有理二重点の [反射的引戻し](../../sections/walsh_adepull.tex) と [全ての局所表現の頂点間の一致](../../sections/walsh_adepull_local.tex) により、[任意の有理二重点を許す切断の四束](../../sections/walsh_adepull_global.tex) を解消上に移せる。

[解消上の Koszul 列](../../sections/walsh_adecut.tex) を動かして [格子の必要条件](../../sections/walsh_adecut_necessary.tex) を得る。[同じ印を持つ二つの実現](../../sections/walsh_adecut_specialize.tex) は切断の同型を窓に延ばせる。

三条件から [安定な四束と全例外サイクルでの剛性](../../sections/walsh_exceptional.tex) が従う。[多重次数による一意性](../../sections/walsh_exceptional_local.tex) と [基本変換による単純反射](../../sections/walsh_exceptional_reflect.tex) は局所表現の重複度を仮定しない。

[最高根で切り取る基本領域](../../sections/walsh_alcove.tex) が階数四の反射的加群の引戻しを記述する。[正規化](../../sections/walsh_alcove_normal.tex) と [穴あき近傍の分裂の比較](../../sections/walsh_alcove_orbit.tex) により、例外 Weyl 群の軌道を得る。

[標準スタックへの降下](../../sections/walsh_adeeval.tex) では局所表現に欠けがあり得る。[補助束での分解と有限長商の検出](../../sections/walsh_adeeval_euler.tex) によって [二つの評価の全射性](../../sections/walsh_adeeval_two.tex) が戻る。

[再構成の全次数の確認](../../sections/walsh_adeinverse.tex) と [有理二重点切断の分類定理](../../sections/walsh_adeinverse_class.tex) により、切断を指定すると平方四の偏極 K3 と印の例外 Weyl 軌道を得る。添字の移動と切断の取替えで無標識の圏に戻る。[接切断の判定](../../sections/walsh_adeinverse_point.tex) は収縮される曲線との交点だけを使う。

横断切断で [行列単位を持ち上げ](../../sections/walsh_skewlift.tex)、[交換子の定数項](../../sections/walsh_skewlift_normal.tex) を [順序付き根](../../sections/walsh_skewlift_root.tex) に変換する。中心の持上げで恒等成分が消える。

[局所自明な偏極変形の上界](../../sections/walsh_sliceglobal.tex) と [四隅の導分の貼合せ](../../sections/walsh_sliceglobal_kernel.tex) によって、[全ての Walsh の AS 点での滑らかさ](../../sections/walsh_sliceglobal_smooth.tex) が分かる。全中心を持ち上げる部分を取る。

[偏極切断の変形の底](../../sections/walsh_adebase.tex) へ [解消の周期から収縮](../../sections/walsh_adebase_period.tex) する。[消滅球の留数積分と例外 Weyl 群](../../sections/walsh_adebase_mirror.tex) により、分岐と格子上の作用を同定する。

[切断を取る有限射](../../sections/walsh_adeperiod.tex) と [周期から窓への有限全射](../../sections/walsh_adeperiod_lift.tex) を比較する。[特殊化を同定した切断付き窓の変形](../../sections/walsh_adeperiod_group.tex) では、印との交点が四の倍数である根の反射だけで先に割る。

[切断上の恒等の上の直線束](../../sections/walsh_adeinertia.tex) は [印の安定群を反射で割った群](../../sections/walsh_adeinertia_action.tex) に対応する。[例外格子の飽和](../../sections/walsh_adeinertia_lattice.tex) により計算できる。

滑らかな切断の [有限被覆の正規化](../../sections/walsh_adecover.tex) を取り、[表示付き窓の写像](../../sections/walsh_adecover_frame.tex) の像を求める。[全有理二重点域での幾何学的商](../../sections/walsh_adecover_quotient.tex) は三条件の開部分である。

一般の切断上での中心の自己同型の忠実性を [通常の四次型の極式](../../sections/walsh_generalfix.tex) と [二重被覆の反射](../../sections/walsh_generalfix_double.tex) で調べる。[特別な切断での核](../../sections/walsh_generalfix_special.tex) は位数四以下の巡回群である。

一般横断切断で [偏極の四乗根と射影移動](../../sections/walsh_classcut.tex) を照合すると [中心の因子類群](../../sections/walsh_classcut_group.tex) が偏極と例外格子の飽和から戻る。[反対窓の固定条件](../../sections/walsh_classcut_sign.tex) で零番の Brauer 類の位数が決まる。

[特異曲線との交点での積構造](../../sections/walsh_tube.tex) により [相対ホモロジーの完全列](../../sections/walsh_tube_exact.tex) を使える。[三次元の正則部分の整数二次](../../sections/walsh_tube_second.tex) は因子類群に等しい。

[切断の補集合の管状サイクル](../../sections/walsh_torsiontube.tex) の飽和商が正則部分の Brauer 群になる。[有限係数の延長](../../sections/walsh_torsiontube_residue.tex) と [実現する印の比較](../../sections/walsh_torsiontube_marks.tex) では中心からの制限の像で割る。

[正則部分の最大有限可換被覆](../../sections/walsh_tcover.tex) の [一般切断の解消](../../sections/walsh_tcover_kthree.tex) はシンプレクティックな作用を持つ K3 曲面である。[被覆上の経路と自己射](../../sections/walsh_tcover_paths.tex) を指標で分ける。

捩れの位数が上限の十六に達すれば [四次行列環で束を分解](../../sections/walsh_maximal.tex) でき、[被覆は射影三空間](../../sections/walsh_maximal_space.tex) になる。[四次元の射影表現と交代形式](../../sections/walsh_maximal_form.tex) から経路と積が戻る。

[位数十六の二作用](../../sections/walsh_twocovers.tex) の商は [トーリック四次と井草四次](../../sections/walsh_twocovers_image.tex)。[交代形式](../../sections/walsh_twocovers_orbit.tex) は各型で一軌道であり、井草型では四元体上の二次元空間を使う。

[不変四次曲面の四束](../../sections/walsh_igusa.tex) から [Koszul 列で逆構成](../../sections/walsh_igusa_eval.tex) すると、[最大捩れの二圏](../../sections/walsh_igusa_class.tex) が得られる。井草型は量子窓と異なる。

商の [正則部分の Brauer 群](../../sections/walsh_igmark.tex) と [全自己同型](../../sections/walsh_igmark_group.tex) を求めると、[中心上の圏](../../sections/walsh_igmark_fixed.tex) は対角型で二つ、井草型で六つとなる。

[捻った商スタックの心](../../sections/walsh_igstar.tex) で [三重点](../../sections/walsh_igstar_pairs.tex) の単純対象を数えると、四つある五点が [一つの井草座標](../../sections/walsh_igstar_mark.tex) を選ぶ。これが中心を同定した六圏の内在的な印となる。

井草四次の [十六節点の接切断](../../sections/walsh_igtangent.tex) を [六点配置の余接平面](../../sections/walsh_igtangent_plane.tex) に射影し、[六接線の分岐と Kummer 四次](../../sections/walsh_igtangent_branch.tex) を復元する。

被覆は接切断上で [二倍写像](../../sections/walsh_igdouble.tex) になる。[Weil 対とペンタッド](../../sections/walsh_igdouble_pairing.tex) が一致し、[単純対象一つを指定した井草型](../../sections/walsh_igdouble_class.tex) と十直線の反転が同じ Kummer 曲面で結ばれる。

[解消への制限](../../sections/walsh_igbrauer.tex) は [交代形式を代数的な類で割る写像](../../sections/walsh_igbrauer_restrict.tex)。[三十一のうち六元](../../sections/walsh_igbrauer_six.tex) が井草型の圏から来る。

[標準被覆の Brauer 類](../../sections/walsh_igenriques.tex) を [反不変格子で計算](../../sections/walsh_igenriques_kernel.tex) すると、K3 の Picard 数 17 で [三十一の Enriques 商](../../sections/walsh_igenriques_bijection.tex) の非零類の引戻しが全て異なり、井草型の六類が十直線の反転と一致する。

[法二の印の最小判別式](../../sections/walsh_igsplit.tex) で制限の消滅を測る。[六類の消滅](../../sections/walsh_igsplit_real.tex) は判別式が法八で五の実乗法、[三対分割の判別式四](../../sections/walsh_igsplit_even.tex) は楕円曲線への二重被覆で特徴付く。

[三十一の埋込みの周期](../../sections/walsh_igwalls.tex) は判別式四と五だけが障害となる。高い Picard 数でも [標準被覆上の引戻し](../../sections/walsh_igwalls_cover.tex) が得られ、[十直線と二つの三角形](../../sections/walsh_igwalls_types.tex) で指定の印と一致する。

[最小判別式](../../sections/walsh_igrealize.tex) と [全ての消滅部分空間](../../sections/walsh_igrealize_period.tex) を実現し、[六類の一致の五通り](../../sections/walsh_igrealize_table.tex) を分類する。[有限部分の全列挙](../../computations/verify_walsh_igusa.py) も参照。

[特異直線の留数](../../sections/walsh_iglines.tex) が [十五本全てで非零](../../sections/walsh_iglines_total.tex) であることが六圏の実現条件である。各直線上の [単純対象の二重被覆](../../sections/walsh_iglines_simple.tex) は、選んだ文字を含まない二対の三重点で分岐する。

[超平面を変える四方向](../../sections/walsh_igslice.tex) を除くと [井草型の十五変数](../../sections/walsh_igslice_period.tex) を得る。[変形後の捩れ](../../sections/walsh_igslice_torsion.tex) は非零座標の添字を全て消す指標群となる。

[二次細分と印の法二表示](../../sections/walsh_igquadratic.tex) は例外曲線での平方根を使う。[最小移動量と Brauer 類の位数](../../sections/walsh_igquadratic_test.tex) が二となる部分を [座標部分空間](../../sections/walsh_igquadratic_loci.tex) で記述する。

印のない十点と十五直線は [Petersen グラフ](../../sections/walsh_igpetersen.tex) を作る。[切断と独立な閉路](../../sections/walsh_igpetersen_persist.tex) が [変形後の特異曲線の次数](../../sections/walsh_igpetersen_degree.tex) を与える。

[十五の相異なる符号](../../sections/walsh_igjet.tex) により [二次の変化](../../sections/walsh_igjet_line.tex) が各直線上に一つの四次式を与える。単純対象が四つの [三重点だけで二重に消える](../../sections/walsh_igjet_order.tex)。

[五角形](../../sections/walsh_igpentagon.tex) の [頂点をならす](../../sections/walsh_igpentagon_smooth.tex) と、十二の十次元成分で [楕円正規五次曲線](../../sections/walsh_igpentagon_curve.tex) が得られる。一般横断型は A1 である。

[三重点での対称行列](../../sections/walsh_igmatrix.tex) と [階数一条件](../../sections/walsh_igmatrix_rank.tex) を用いると、[残る五頂点に五節点](../../sections/walsh_igmatrix_nodes.tex) が生じる。

印付き三重点で [二軸の二次項](../../sections/walsh_igpinch.tex) を追うと、各点から [二つの退化点](../../sections/walsh_igpinch_type.tex) を得る。
[曲線の吹上げ](../../sections/walsh_igpinch_total.tex) は十個の可約ファイバーを持つ円錐曲線束を例外因子とし、五節点を残す。

[五つの二次式](../../sections/walsh_chord.tex) は楕円正規五次曲線の割線を [二次対称積のスクロール](../../sections/walsh_chord_scroll.tex) に縮める。
[四次式を二次式に移す同型](../../sections/walsh_chord_quadric.tex) は井草型から来るという仮定を要しない。

[二次超曲面の滑らかさ](../../sections/walsh_bisecant.tex) には因子類群を使う。
交線は [算術種数六の五節点曲線](../../sections/walsh_bisecant_nodes.tex) であり、正規化が与える連結エタール二重被覆は Abel 写像の制限である。
[逆構成](../../sections/walsh_bisecant_inverse.tex) は中心の二つの幾何的条件をスクロール上で判定する。

[割線の端点からの Gysin 写像](../../sections/walsh_chordbrauer.tex) を経由すると、[Brauer 群の唯一の非零類](../../sections/walsh_chordbrauer_group.tex) の留数がこの被覆に一致する。
[30節点四次三様体型に現れる二重切断の同型](../../sections/walsh_chordbrauer_class.tex) は無標識のアーベル圏の同値と有界導来同値の両方を判定する。実現範囲は別問題である。

[ノルムの二解](../../sections/walsh_bisection.tex) に対し、[階数二の束の二切断](../../sections/walsh_bisection_sections.tex) の外積で五節点が決まる。二解のそれぞれが [十次元の候補](../../sections/walsh_bisection_family.tex) を与える。

[自己積での因子の跡](../../sections/walsh_nl.tex) から [固定した三次元多様体の切断の代数類](../../sections/walsh_nl_general.tex) を制限できる。この四次では [非常に一般の切断の Picard 群](../../sections/walsh_nl_quintic.tex) は超平面と五本の例外曲線で整数上生成される。

[射影によるサイクルの移動](../../sections/walsh_residue.tex) から [楕円曲線への積分が消える鎖](../../sections/walsh_residue_chain.tex) を作ると、[留数と曲線の対](../../sections/walsh_residue_eval.tex) を二等分後の二捩れ点で計算できる。

超平面の二乗を [Chow 群で二等分](../../sections/walsh_parity.tex) し、[例外曲面上でノルムを取る](../../sections/walsh_parity_norm.tex)。
[Walsh に必要な解](../../sections/walsh_parity_choice.tex) では正規化上の超平面束が底の行列式束の引戻しと異なる。

[井草型からの稠密性](../../sections/walsh_bispread.tex) の後、[五本の例外曲線を保つ印の極限](../../sections/walsh_bispread_cut.tex) と切断を固定した同型の極限から [第二の解の全点](../../sections/walsh_bispread_all.tex) が Walsh に実現する。

### 楕円正規五次の五節点型での幾何的な逆写像

[圏同値と二重切断の一対一対応](../../sections/walsh_bimark_class.tex) では、曲線上に十退化点、曲線外に五節点を持つ Walsh 中心を扱う。
[類群の仮定は自動的](../../sections/walsh_bimark.tex) である。
二重切断から四次を作り、非零の Brauer 類を持ち上げて [K3 切断の印](../../sections/walsh_bimark_formula.tex) を得る。そこから四束の Hom を取る。
三つの非零二捩れの二つは切断の捻り、残る一つは留数になる。

[割線の錐](../../sections/walsh_bireg.tex) を類群で排除し、[二つの原始な因子類](../../sections/walsh_bireg_primitive.tex) を使うと、[一般横断型だけを指定した四次の逆構成](../../sections/walsh_bireg_inverse.tex) では特異点の個数を仮定する必要がない。

[退化ファイバーでの境界](../../sections/walsh_bitrace.tex) と [二端点のトレース](../../sections/walsh_bitrace_kernel.tex) により Brauer 群を計算する。
[分岐のない指標](../../sections/walsh_bitrace_unramified.tex) の外に出るには二重直線が少なくとも二か所必要である。

[二つの二重直線](../../sections/walsh_bitangent.tex) に由来する端点は同時に現れない。
[被覆変換による次数三のずれ](../../sections/walsh_bitangent_type.tex) と [二捩れの全ての実現](../../sections/walsh_bitangent_rank.tex) から、正規化がエタールなら Brauer 群の階数を読める。

[単純退化への変形](../../sections/walsh_binorm.tex) で [留数の持上げを移送](../../sections/walsh_binorm_transport.tex) できる。
従って [分岐のない留数に対する一対一対応](../../sections/walsh_binorm_class.tex) は孤立点と円錐曲線の退化点の合流を全て許す。

### 全 Walsh 中心の三次コホモロジー

[任意の小近傍での三十消滅球面](../../sections/walsh_isotropic.tex) は [全中心の三次の交叉積](../../sections/walsh_isotropic_product.tex) を零にする。
正則部分で同型な [射影的解消の三次の群](../../sections/walsh_isotropic_exceptional.tex) は例外集合への制限で検出できる。

[二重切断の一次の群](../../sections/walsh_biprym.tex) と [Prym 部分の交叉形式](../../sections/walsh_biprym_form.tex) は四次の三次交叉形式の階数を正規化の分岐数として与える。
[全中心の像](../../sections/walsh_biprym_image.tex) には分岐がなく、吹上げ後に残る二分枝の接触次数の和は五である。

[反対窓の五反射](../../sections/walsh_bifix.tex) の [十次元の固定部分](../../sections/walsh_bifix_ten.tex) では、[楕円正規五次曲線そのもの](../../sections/walsh_bifix_curve.tex) が残る。

[各実現から五節点型へ動かし](../../sections/walsh_bifull.tex)、[小ループ上の留数](../../sections/walsh_bifull_residue.tex) をトーラスで測る。
[一般横断 A₁ 型の全圏の一対一対応](../../sections/walsh_bifull_class.tex) では、孤立点と特別な横断型に条件はない。全中心で正規化の二重被覆の類だけが実現する。

### 横断 A₃ 型の楕円正規五次

[正種数で各枝が滑らかな場合の開閉成分](../../sections/walsh_gaussian.tex) に
[曲線の外の階数三](../../sections/walsh_gaussian_rank.tex) と
[余分な直線の排除](../../sections/walsh_gaussian_line.tex) を合わせる。

[五捩れ全体では四次式を保てない](../../sections/walsh_gaussian_center.tex) ので、
[全自己同型群](../../sections/walsh_gaussian_center_group.tex) が選ぶ次数五の商から
[中心と圏を同時に復元](../../sections/walsh_gaussian_center_inverse.tex) できる。

[法方向の核の次数](../../sections/walsh_gaussian_chord.tex) により
[割線の二端を結ぶ二次同種写像](../../sections/walsh_gaussian_chord_end.tex) と
[スクロール上の二重切断](../../sections/walsh_gaussian_chord_double.tex) が決まる。

[接錐の二直線のエタール被覆](../../sections/walsh_gaussian_quadric.tex) を求め、
[全特異点と滑らかな二次超曲面](../../sections/walsh_gaussian_quadric_smooth.tex) を決定する。
[割線から直接四次を作る](../../sections/walsh_gaussian_quadric_unique.tex) こともできる。

[二回の吹上げ](../../sections/walsh_gaussian_resolution.tex) で解消し、
[例外因子と割線の端](../../sections/walsh_gaussian_resolution_ends.tex) から
[整数Gysin写像](../../sections/walsh_gaussian_resolution_matrix.tex) を決定する。

[例外因子での留数の対](../../sections/walsh_gaussian_brauer.tex) は
[同じ二捩れ](../../sections/walsh_gaussian_brauer_pair.tex) である。
[中間Jacobianの三つの印](../../sections/walsh_gaussian_brauer_mark.tex) が二圏を分ける。

[三つのノルムのうち二つ](../../sections/walsh_gaussian_limit.tex) が
[接触する五点の線型系](../../sections/walsh_gaussian_limit_divisor.tex) に沿い、
[横断 A₁ から A₃ へ特殊化](../../sections/walsh_gaussian_limit_arc.tex) する。

[二枝の正規化](../../sections/walsh_gaussian_norm.tex) を比べる。
[平方写像で与える法方向](../../sections/walsh_gaussian_norm_direction.tex) は交わらず、
[四次単数による交換](../../sections/walsh_gaussian_norm_quotient.tex) で二枝が同一視される。

五鎖の [貼合せ](../../sections/walsh_gaussian_mirror.tex) から
[二移動](../../sections/walsh_gaussian_mirror_shift.tex) と
[二種類の反対窓](../../sections/walsh_gaussian_mirror_even.tex) に対応する互換が分かる。

[四元群の作用](../../sections/walsh_gaussian_fixed.tex) で
[二つの十次元の固定部分](../../sections/walsh_gaussian_fixed_split.tex) が交わり、
[一般切断の節点数](../../sections/walsh_gaussian_fixed_degree.tex) が五から十になる。

埋め込んだ曲線も動かすと [二枝の正規化](../../sections/walsh_gaussian_lift.tex) は
[中心への有限射](../../sections/walsh_gaussian_lift_frame.tex) により
[反対窓の固定部分の商](../../sections/walsh_gaussian_lift_pair.tex) から得られる。

[符号を残した二重被覆](../../sections/walsh_gaussian_cover.tex) の上で
[窓の族](../../sections/walsh_gaussian_cover_family.tex) を作り、
[共通部分での留数](../../sections/walsh_gaussian_cover_residue.tex) で二つの Brauer 類を区別する。

[二本目の楕円五次の偏極](../../sections/walsh_twins.tex) を法束から求める。
[二曲線の一致条件](../../sections/walsh_twins_curve.tex) が
[曲線の指定を替える対合](../../sections/walsh_twins_swap.tex) の固定条件となる。

[二つの二重根](../../sections/walsh_twins_contact.tex) を
[指定の交換の負固有空間](../../sections/walsh_twins_contact_normal.tex) で開くと、
[五点の完全線型系](../../sections/walsh_twins_contact_linear.tex) が現れる。

[二つの例外因子の底](../../sections/walsh_twins_brauer.tex) の一次の群から
[Gysin 行列](../../sections/walsh_twins_brauer_matrix.tex) を求め、
[Brauer 群を対角の二捩れと同定](../../sections/walsh_twins_brauer_group.tex) する。

[偏極の半分の局所類](../../sections/walsh_twins_parity.tex) により
[奇数条件](../../sections/walsh_twins_parity_test.tex) が成り立ち、
[実現する二つの類](../../sections/walsh_twins_parity_pair.tex) が決まる。

[平方型の大域的なデータ](../../sections/walsh_twins_global.tex) を定め、
[評価と Weil 対の一致](../../sections/walsh_twins_global_evaluation.tex) および
[二つの実現の同時稠密性](../../sections/walsh_twins_global_dense.tex) を証明する。

[十節点切断の代数格子](../../sections/walsh_twins_all.tex) を固定し、
[二つの窓の極限](../../sections/walsh_twins_all_limit.tex) を取って
[各点での二類の実現](../../sections/walsh_twins_all_pair.tex) を得る。

楕円正規五次に加えて [正種数の曲線がもう一本ある](../../sections/walsh_twins_inverse.tex) と
[法平面の包含を排除](../../sections/walsh_twins_inverse_plane.tex) でき、
[特異集合は二本の楕円正規五次だけ](../../sections/walsh_twins_inverse_square.tex) になる。

[二つの Abel 同型の積](../../sections/walsh_twins_class.tex) を求め、
[楕円曲線の切断と二捩れの基底で圏を分類](../../sections/walsh_twins_class_pair.tex) する。
[抽象中心を共有する二圏](../../sections/walsh_twins_class_degree.tex) は一般には導来同値でも異なる。

[零点を持つ切断の五次式](../../sections/walsh_twinsext.tex) の補集合は
[安定拡大の空間](../../sections/walsh_twinsext_open.tex) で、
[三次と二次の逆変換](../../sections/walsh_twinsext_cubic.tex) が両者を結ぶ。

[特異二次超曲面の頂点](../../sections/walsh_twinscones.tex) は切断上にあり、
[楕円四次を通る二つの錐](../../sections/walsh_twinscones_vertex.tex) の
[頂点を結ぶ直線](../../sections/walsh_twinscones_line.tex) で退化を判定できる。

[安定拡大が残る平面](../../sections/walsh_twinsdisc.tex) は
[二次同種写像の上の平面束](../../sections/walsh_twinsdisc_bundle.tex) となり、
[第二の五次式の平方](../../sections/walsh_twinsdisc_square.tex) が二次式の行列式である。

[第二曲線が一致する場合](../../sections/walsh_twinsopen.tex) は
[二つの五元軌道](../../sections/walsh_twinsopen_diagonal.tex) だけで、
[二つの五次式の補集合](../../sections/walsh_twinsopen_total.tex) で合流を含めて分類できる。

[特異切断を埋め込む四次行列](../../sections/walsh_twinsmatrix.tex) の
[行列式の二つの重複度](../../sections/walsh_twinsmatrix_det.tex) と
[随伴行列の二次式の消滅](../../sections/walsh_twinsmatrix_adjugate.tex) を求める。

[取替えの二乗](../../sections/walsh_twinscremona.tex) は反転である。
[位数四の Cremona 変換](../../sections/walsh_twinscremona_degree.tex) の
[二つの五次式の引戻し](../../sections/walsh_twinscremona_boundary.tex) を決める。

[合流点の四固有値](../../sections/walsh_twinspencil.tex) から
[五次の鉛筆の各元を保つこと](../../sections/walsh_twinspencil_action.tex) と
[三形式の符号](../../sections/walsh_twinspencil_form.tex) が分かる。

平方格子での [三つの固定条件](../../sections/walsh_twinsexception.tex) と
[次元の制約](../../sections/walsh_twinsexception_dimension.tex) を使うと
[二本を交換して圏が同定される曲面](../../sections/walsh_twinsexception_surface.tex) が得られる。

[零点二つのスクロール](../../sections/walsh_twinsisogeny.tex) に
[二次同種な楕円五次](../../sections/walsh_twinsisogeny_curve.tex) があり、
[境界の二枝](../../sections/walsh_twinsisogeny_double.tex) が同種写像を復元する。

[二捩れが固定する二直線](../../sections/walsh_twinssecant.tex) と
[二組の弦に会う直線](../../sections/walsh_twinssecant_chord.tex) を用いて
[第二の境界を割線多様体と同定](../../sections/walsh_twinssecant_variety.tex) する。

鉛筆の [基底での滑らかさ](../../sections/walsh_twinscy.tex) と
[法錐の平面三次曲線](../../sections/walsh_twinscy_cone.tex) を調べると、
[横断型が変わる二十五点](../../sections/walsh_twinscy_twentyfive.tex) が一軌道となる。

[二回の楕円曲線の吹上げ](../../sections/walsh_twinsresolution.tex) と
[反標準因子の Euler 数](../../sections/walsh_twinsresolution_euler.tex) により、
[Calabi–Yau 三次元多様体と三形式への作用](../../sections/walsh_twinsresolution_cy.tex) を得る。

[四因子の交叉行列](../../sections/walsh_twinshodge.tex) を計算し、
[法束の商の安定性](../../sections/walsh_twinshodge_normal.tex) から
[反標準系が鉛筆に等しい](../../sections/walsh_twinshodge_pencil.tex) ことを示す。

[三次錐に接する変位](../../sections/walsh_twinsdeform.tex) を調べ、
[第二の中心だけを動かす方向を排除](../../sections/walsh_twinsdeform_vertical.tex) すると、
[二つの Hodge 数はともに 4](../../sections/walsh_twinsdeform_hodge.tex) になる。

[平行移動で固定される六軌道](../../sections/walsh_twinsfree.tex) を除く一般値で、
[解消の単連結性](../../sections/walsh_twinsfree_pi.tex) から
[位数 25 の普遍被覆](../../sections/walsh_twinsfree_cover.tex) が得られる。

反転の [四固定点の符号](../../sections/walsh_twinsfixed.tex) を決めると、
[種数 2 の平面四次の正規化](../../sections/walsh_twinsfixed_plane.tex) と
[五本の有理曲線](../../sections/walsh_twinsfixed_locus.tex) が解消の固定部分になる。

[反転商のクレパント解消](../../sections/walsh_twinsordered.tex) は
[単連結](../../sections/walsh_twinsordered_group.tex) で、
[特異曲線の順序だけを残した分類空間](../../sections/walsh_twinsordered_moduli.tex) の射影双有理モデルとなる。

[二つの境界の収縮先](../../sections/walsh_twinsfactor.tex) から
[第一段の割線変換](../../sections/walsh_twinsfactor_quadric.tex) を復元する。
[二組の二次式の合成](../../sections/walsh_twinsfactor_canonical.tex) が圏の取替えを与える。

二次同種の [双対側の切断空間](../../sections/walsh_twinsdual.tex) では
[鉛筆の値が逆数に移る](../../sections/walsh_twinsdual_pencil.tex)。
[分類集合の間の対応](../../sections/walsh_twinsdual_categories.tex) には両側の第二の二捩れを指定する。

[平面上での二次変換](../../sections/walsh_twinsplane.tex) で
[四次曲線の方程式](../../sections/walsh_twinsplane_ratio.tex) を得る。
[曲線の取替えは超楕円対合](../../sections/walsh_twinsplane_exchange.tex) である。

[固定三次は常に j = 1728](../../sections/walsh_twinsgauss.tex) で、
[六つの内点で分岐](../../sections/walsh_twinsgauss_map.tex) する。
[特異曲線を交換できる圏](../../sections/walsh_twinsgauss_classes.tex) はこの楕円曲線の開部分に対応する。

[鉛筆の正規化](../../sections/walsh_twinslevel.tex) と
[内部の分岐因子](../../sections/walsh_twinslevel_sextic.tex) は
[モジュラー曲線の座標](../../sections/walsh_twinslevel_modular.tex) を与える。
[二次式・判別式の検算](../../computations/verify_twins_exchange.py) では特殊化前に結果式を計算する。

[割線の端点での消滅因子](../../sections/walsh_twinsresidual.tex) は加法で決まる。
[残りの曲面](../../sections/walsh_twinsresidual_chord.tex) から
[開集合の Euler 数 30](../../sections/walsh_twinsresidual_euler.tex) を得る。

[Milnor 数の総和](../../sections/walsh_twinsnodes.tex) で
[三十節点が全て](../../sections/walsh_twinsnodes_list.tex) と分かり、
[中心と Brauer 類の自己同型群](../../sections/walsh_twinsnodes_group.tex) が決まる。

## Walshの一節点から五十三節点六次曲面へ

[三次補間と直線の入射](../../sections/walsh_branch_nodes.tex) により一般の中心ではどの節点を通る直線も二十四本で、他の節点を通らない。
[射影の分岐面](../../sections/walsh_branch_nodes_surface.tex) ではこれらの方向が標準種数四曲線上の四倍標準因子となる。
[抽象曲面からの復元](../../sections/walsh_branch_nodes_inverse.tex) には標準束の唯一の平方根と、分岐被覆を分裂させる唯一の整な二次曲面を使う。節点を一つ選ぶごとに非同型の曲面が得られる。

### 例外曲線の和が二で割れる条件

[分岐二重被覆の跡](../../sections/walsh_branch_code.tex) で、超平面も許した節点の偶集合の符号は二次元となる。
[中心上の薄い単純](../../sections/walsh_branch_code_trace.tex) は分岐面の二十九点のうち二つの語の共通部分に現れる。
[二十四点を十二点ずつに分ける定理](../../sections/walsh_branch_code_size.tex) は、第一の型で三十一点ずつを通る二つの接触三次曲面を与える。第二の型では三十二点ずつの偶集合を得る。

### 二十四点上の法四の値と無標識の圏

[各点上の二直線の次数差](../../sections/walsh_branch_marks.tex) を全体の定数を除いて記録すると、位数四の巡回群が得られる。二つの生成元が互いに反対の圏に対応する。
[曲面側の条件と逆構成](../../sections/walsh_branch_marks_inverse.tex) では、例外面とする側を指定すればこの印からBrauer類が定まり、二重被覆の平方根の符号には依存しない。許される節点での射影の取替えを含めると、無標識のアーベル圏同値類及び有界導来圏同値類と一対一となる。

### 二十点で特異な四次式の鉛筆

[二つの接触三次式の積](../../sections/walsh_thin_pencil.tex) から、薄い二十点を通る唯一の二次式が得られる。この二次式の平方と中心の式は二十点で特異な四次式を全て張る。
[二次主要部が退化する一員](../../sections/walsh_thin_pencil_degenerate.tex) が平方のほかにただ一つあり、その特異集合は二十点それぞれで滑らかな曲線になる。

### 薄い二十点が定める種数六の曲線

薄い二十点の射影配置から [次数十の既約曲線](../../sections/walsh_thin_curve.tex) を取り出す。二十点はこの曲線の二次切断である。
[対称な四次行列式](../../sections/walsh_thin_curve_symmetric.tex) は [合同を除き一意](../../sections/walsh_thin_curve_unique.tex) であり、階数二の二次式の因子を順序付けると [算術種数十一の曲線と種数六の商](../../sections/walsh_thin_curve_genus.tex) を得る。

### 種数六曲線と二次切断から圏へ

[曲線上で特異な四次式](../../sections/walsh_thin_torelli.tex) はただ一つである。
[曲線側の条件と両構成](../../sections/walsh_thin_torelli_inverse.tex) を満たす範囲では、偏極曲線、二次切断、鉛筆の相対倍率とBrauer群の生成元が圏を分類する。
一般のWalsh中心では [二次式を固定する一次変形](../../sections/walsh_thin_torelli_tangent.tex) を使うと、平方と特異曲線を持つ四次式を除いて [追加の特異点を二つ持つ一員](../../sections/walsh_thin_torelli_pair.tex) がただ一つとなる。
従って [相対倍率を除ける](../../sections/walsh_thin_torelli_curve.tex)。薄い二十点から中心は一意に戻り、一般に二つの向きの圏がある。

```sh
python3 computations/walsh_thin_torelli.py
python3 -m unittest discover -s tests -p test_walsh_thin_torelli.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_thin_torelli import kernel_residue
print(kernel_residue([[5, 10, 15], [1, 3, 9]], 5, 3))
PY
```

標数2657の既存の二十点の持上げを用いる。評価行列に十四のピボットがあることと二次式の核の直線が非退化なことを確かめる。核が存在することは接触三次式の積を使う証明による。

### 二十節点の標準曲面

[二次式と四次式の完全交叉](../../sections/walsh_thin_morse.tex) は薄い二十点だけを節点に持つ次数八の標準曲面である。
平方、対称行列式、元の中心の三つを除くと、[各四次式の追加特異点](../../sections/walsh_thin_morse_member.tex) はあればただ一つの通常二重点である。

### 種数六のエタール二重被覆のモジュライ

[薄くない十点の二次補間と支配性](../../sections/walsh_thin_general.tex) により、一般の対称表示が現れる。曲線は滑らかで二因子を順序付ける被覆はエタールとなる。
[十次元の被覆の族と五次元の二倍標準因子族](../../sections/walsh_thin_general_moduli.tex) でWalshの十五次元を説明できる。
鉛筆の [ちょうど一つ節点の増える一員は四十一個](../../sections/walsh_thin_general_count.tex) である。

```sh
python3 computations/walsh_thin_general.py
python3 -m unittest discover -s tests -p test_walsh_thin_general.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_thin_general import curve_euler, jumps
print(curve_euler(), jumps())
PY
```

最初のコマンドは `verify_thin_center_interpolation.py` の三次の乗数を、共通の一次式と十個の平方の積に替える。従来の入力と呼出し方法も保っている。有限精度の中心式の再計算に時間がかかる。ピボット総数は990であり、Euler数の確認だけなら最後の例を使える。

### 同じ四次K3に制限する二つの成分

[二重被覆上の偶Clifford代数](../../sections/walsh_clifford_square.tex) は薄い点で二つの直和因子の局所次数が一だけ違う。
このため一般のWalsh中心の滑らかな部分でその類は [位数四のBrauer類の二倍](../../sections/walsh_clifford_square_brauer.tex) になる。
一般超平面で切ると反転の反対階数六の中心を得る。二つの反標準切断は同じ四次K3で、二倍の等式が保たれる。

### 四次K3の法二の印と対称表示

四次K3を四行の対称行列式と二次式の平方の差で表す。四つの係数二次式は基点自由とする。
[階数二束の対](../../sections/walsh_clifford_k3.tex) は二つの枚のClifford代数を分裂させる。
[安定性と一意性](../../sections/walsh_clifford_k3_unique.tex) はBrauer類が消える点でも成り立つ。
[一般の四次曲面上の523776表示](../../sections/walsh_clifford_k3_dominant.tex) はWalshの有限被覆の小さい方の中間被覆を幾何的に実現する。

### Picard数が増すときにも残る対称表示

滑らかな四次K3で、選んだ法二の印を表す因子類の次数と平方を調べる。
[次数零で平方が負六](../../sections/walsh_clifford_walls.tex) の類がないとき [特殊化の傾きを調整して](../../sections/walsh_clifford_walls_stable.tex) 二つの安定束を作れる。
[次数二で平方が負六または負二](../../sections/walsh_clifford_walls_maps.tex) の類がなければ階数一の射もなく、[行列式から元の表示に戻る](../../sections/walsh_clifford_walls_inverse.tex)。

### 同じ四次K3を持つ反転の圏と30節点四次三様体型の圏を数える

[切断を動かす接空間](../../sections/walsh_clifford_tangent.tex) から二次式の方向を復元し、
[十節点を持つ唯一の一員](../../sections/walsh_clifford_tangent_nodes.tex) から倍率を固定する。
[非常に一般の偏極四次K3](../../sections/walsh_clifford_tangent_count.tex) を持つ反転の反対階数六の無標識の圏は523776個であり、
各々に30節点四次三様体型の圏が524288個、中心が262144個対応する。
[法二の印の有理商](../../sections/walsh_clifford_tangent_quotient.tex) は偏極Enriques曲面の九次元の族と十次元射影空間の積に双有理である。

```sh
python3 computations/walsh_clifford_tangent.py
python3 -m unittest discover -s tests -p test_walsh_clifford_tangent.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_clifford_tangent import recovery
print(recovery())
PY
```

標数101の階数は順に16、26、9である。初めの二つの差が切断の変形の次元であり、最後の核の直線が二次式を与える。

### 一般の非空性定理を使わずに必要な階数の束を作る

[偏極を保つ持上げ](../../sections/walsh_genus_four.tex) で種数二と四の曲面を選ぶ。
[行列代数の変形](../../sections/walsh_genus_four_family.tex) と
[特殊ファイバーの傾きの調整](../../sections/walsh_genus_four_semistable.tex) により
[評価束から階数二と四の半安定層](../../sections/walsh_genus_four_bundle.tex) を得る。
この二つの階数で [Walshの切断に必要な非空性](../../sections/walsh_low_period.tex) が従う。
任意階数の別証には従来の外部定理を残している。

### 対称表示の基点が有限ならば

[次数二で平方が負六の対](../../sections/walsh_clifford_octad.tex) が [階数一の射による被約基点](../../sections/walsh_clifford_octad_points.tex) と一致する。
[安定束が存在し、対応する平面二次曲線がない印](../../sections/walsh_clifford_octad_inverse.tex) が有限基点の表示を分類する。
[基点数ごとの既約な族](../../sections/walsh_clifford_octad_strata.tex) は零から六までと八点であり、八点のときはCayley八点配置である。反対階数六のAS点に対応するのは基点が空のときである。

### 八基点の印から七点の圏へ

[平面を固定する対合と偶シータ標数](../../sections/walsh_clifford_involution.tex) が八基点の印を分類する。
[二十八の辺](../../sections/walsh_clifford_involution_edges.tex) はdel Pezzo曲面の二十八対の例外曲線を戻す。
[一つの基点における核と像](../../sections/walsh_clifford_involution_seven.tex) で二つの階数二束を捻ると、
Geiser対合で移り合う例外束の引戻しが得られる。分岐曲線との同定を保てば、三十六印と各八点が平面七点型の二百八十八通りの七本組を与える。

### 滑らかな四次K3の二つの有限被覆の例外

[法二からの持上げ](../../sections/walsh_clifford_lifts.tex) は、基点に対応する因子類の差の半分が張る空間を使って判定できる。
[判別式12、24、28、44、76、108の六因子](../../sections/walsh_clifford_lifts_divisors.tex) の和集合でWalshの印が一部失われる。
初めの三因子は基点自由な対称表示にも影響する。個数は曲面との同定を保った印について数える。

### 八基点と二組の三十六標数

[印を保つ平面対合](../../sections/walsh_clifford_even.tex) は二移動を実現する。法二で決まる商の分岐四次の偶シータ標数に加え、[固定曲線の偶シータ標数](../../sections/walsh_clifford_even_pair.tex) を取る。
[二つの標数の上の128候補](../../sections/walsh_clifford_even_marks.tex) は符号を忘れると64候補で、商の分岐曲線の二捩れが作用する。Picard数8なら全て適合し、固定曲線の標数がBrauer像を決める。特殊化で除くのは次数2で平方−26の因子類が表す印である。

### 固定曲線に制限して見える偶シータ標数

[二移動の捻り](../../sections/walsh_clifford_fixed.tex) は二つの四乗根のgerbeの差から取り出せる。固定曲線に降ろすと、交換対応で決めた偶シータ標数そのものになる。二段の射の十次元空間は全て曲線上で見える。

### 対称表示を切断から延長するための補間

[随伴行列の十成分](../../sections/walsh_clifford_normal.tex) は独立である。[階数二以下の長さ十の部分スキーム](../../sections/walsh_clifford_normal_pairs.tex) では二次補間が常に可能で、八基点の場合は十点が頂点に集中する。
[法方向の係数比較](../../sections/walsh_clifford_normal_unique.tex) により全体の表示は切断上の表示で決まり、滑らかな切断への特殊化で係数に極はできない。

### 孤立特異点のある四次中心で二倍の類を取る

通常の四次超曲面型で特異点が高々孤立する場合、[任意の滑らかな切断への単射](../../sections/walsh_clifford_global.tex) と [階数四と二の同時変形](../../sections/walsh_clifford_global_limit.tex) を使える。
[基点自由な五変数の対称表示](../../sections/walsh_clifford_global_center.tex) で偶Clifford代数がBrauer類の二倍を表すものは、合同と符号を除いて一意である。どの滑らかな切断を使っても、その制限は法二の印に対応する。

### 二つの対称行列式の和が平方となる中心

八基点の適合する滑らかな切断から [三次元への対合の延長](../../sections/walsh_double_web.tex) を得る。
[正規四次曲面上の平方根の対称分解](../../sections/walsh_double_web_theta.tex) を固定曲面に使うと、[二つの行列式と二次式](../../sections/walsh_double_web_pair.tex) が決まる。
どちらの平面切断でも曲線の偶シータ標数が復元される。中心の表示は最初の切断の選択を忘れる。

### 二つの行列式から残る二つの向き

[商の二重被覆](../../sections/walsh_double_descent.tex) の正則部分のBrauer群は位数二である。
[固定曲面に沿う基本変換](../../sections/walsh_double_descent_difference.tex) により同じ二表示に対する類の差は商から来る。
従って [中心の同定を保つときの残りは符号](../../sections/walsh_double_descent_sign.tex) である。符号を忘れることは反対窓への取替えを許すことに対応する。

### 四つの球面束で中心の法方向を選ぶ

[切断の無限小近傍](../../sections/walsh_atiyah.tex) への個々の束の延長を調べれば、隣接射の延長と二段の関係の保持は自動である。[中心座標の作用](../../sections/walsh_atiyah_coordinates.tex) によって方程式が同じ次数まで決まる。
[四つのAtiyah類の共通核](../../sections/walsh_atiyah_direction.tex) は16次元の空間の中の一本の直線である。これは全ての滑らかな適合切断に使える。

### 切断を延ばすことによる中心の判定

[孤立特異点の四次超曲面型の全域](../../sections/walsh_atlas.tex) で、二倍の対称表示を指定すると一枚の滑らかな切断上の四束の第二近傍への延長で中心を判定できる。
[二つの網を持つ場合](../../sections/walsh_atlas_pair.tex) は適切な切断の第一近傍で足りる。二つの網と切断の同定を保てば [Picard数八でちょうど六十四の延長](../../sections/walsh_atlas_count.tex) を得る。切断を忘れてからの分類では向きを加え、組の同型で割る。

### 巡回四重被覆の四乗根

[二つの偶シータ標数の一致](../../sections/walsh_fourth.tex) は位数四の作用が印を保つことに等しく、三次元でも巡回四重被覆となる。
[標準束の四乗根](../../sections/walsh_fourth_roots.tex) が等しい二つの標数の上の六十四候補を区別する。[固定曲面のWeil類](../../sections/walsh_fourth_surface.tex) への延長も得られる。

### 三重点から四重接触を回収する

巡回中心の分岐四次曲面には [唯一の三重点](../../sections/walsh_fourth_cubic.tex) がある。[三重点からの二つの射影](../../sections/walsh_fourth_cubic_relations.tex) を使うと各接錐成分上の四重被覆は整である。
[三次曲線の四重接触](../../sections/walsh_fourth_cubic_contact.tex) は曲線の四乗根から一意に決まる。接錐の平面三次が分かれる場合も含む。

### 平面で巡回型の適合性を判定する

[四重接触と各成分の四重被覆の既約性](../../sections/walsh_fourth_inverse.tex) が非有効な偶シータ標数を与える。
[標準束の四乗根からの逆判定](../../sections/walsh_fourth_inverse_test.tex) で平方−26の除外は射影平面上の分裂条件に置き換わる。
[全成分で既約または全成分で四分裂](../../sections/walsh_fourth_inverse_formula.tex) の二択となり、一成分に制限すれば判定できる。

### 平面三次の因子による巡回型の分類

[巡回型](../../sections/walsh_fourth_inverse.tex) では、[偏極平面三次とその上の長さ十二の因子](../../sections/walsh_cubic_moduli.tex) に原始四乗根の一方を指定する。各点の長さは四の倍数であり、各成分上の根の被覆は既約である。
[中心の全自己同型](../../sections/walsh_cubic_moduli_automorphisms.tex) は四重被覆の生成元と可換である。[無標識の圏との一対一対応](../../sections/walsh_cubic_moduli_classification.tex) には切断の選択が残らず、反対窓から得る二つの向きが常に異なる。

### 二つの楕円曲線の三捩れ

巡回型で三次曲線が滑らかなら、各向きで [位数四の点を持つ楕円曲線上の曲面族](../../sections/walsh_cubic_elliptic.tex) が得られる。[次数一の del Pezzo 曲面](../../sections/walsh_cubic_elliptic_surface.tex) の四つの特異点は、楕円曲線からの次数三の巡回同種写像に対応する。
[反標準鉛筆](../../sections/walsh_cubic_elliptic_hesse.tex) の基点と四つの特異曲線を除くと、もう一つの楕円曲線、[Weil対を反転する三捩れの同型と非零点](../../sections/walsh_cubic_elliptic_torsion.tex) で復元できる。双対平面での交換子から反転が決まる。
[八点の吹上げ](../../sections/walsh_cubic_elliptic_rational.tex) を使うと、各向きでこの三次元のモジュライは有理的である。

### 種数二の曲線から楕円曲線への三重被覆

第二の楕円曲線のある部分では [三捩れのグラフで貼った主偏極アーベル曲面](../../sections/walsh_cubic_jacobian.tex) が得られる。指定した次数三の部分楕円曲線と直交補の加法の核から貼合せが戻る。
[積となる三つの例外](../../sections/walsh_cubic_jacobian_split.tex) は非零二捩れ点で決まる。
[種数二の曲線からの次数三の射](../../sections/walsh_cubic_jacobian_cover.tex) と、行先のヤコビ多様体上の位数四の点、Prym の非零点、向きで圏を分類できる。[コンパクト型の安定曲線](../../sections/walsh_cubic_jacobian_stable.tex) を許すと三つの例外も含む。

### 巡回型の特異な接錐と自己同値

[節点の二枝の位数](../../sections/walsh_cubic_boundary.tex) は一と四の倍数より一小さい数になる。[既約な節点三次](../../sections/walsh_cubic_boundary_nodal.tex) では残る零点は高々二点で同時三乗根倍を許す。
[直線と二次曲線](../../sections/walsh_cubic_boundary_conic.tex) では二成分の切断の倍率の比も必要であり、滑らかな零点がなくなると位数五の群が残る。[三角形](../../sections/walsh_cubic_boundary_triangle.tex) ではKlein四次が現れ、群は位数二十一となる。
[全ての自己同値](../../sections/walsh_cubic_boundary_group.tex) は自然同型を除き整数移動とこの曲線の組の自己同型の直積になる。

### 三重点での留数と向き

[三重点から射影](../../sections/walsh_cubic_residue.tex) すると、中心の滑らかな部分のBrauer群は、各成分の四重被覆のモノドロミーに同じ係数を掛けた群に単射する。節点では二枝の和が零である。
[法線円板を一周運ぶ計算](../../sections/walsh_cubic_residue_sign.tex) で単射は同型と分かる。群は位数四で、圏の向きを留数から回収できる。

### 接触三次の判別式と圏の特殊化

滑らかな平面四次と偶シータ標数の上の四乗根を動かす。[不適合な根](../../sections/walsh_cubic_smoothing.tex) は、接触三次が特異で [全節点を避ける場合](../../sections/walsh_cubic_smoothing_free.tex) に限る。
[判別式の引戻し](../../sections/walsh_cubic_smoothing_contact.tex) の台は正規交叉で、適合する場合は枝ごとの重複度が四、不適合なら一である。[局所形](../../sections/walsh_cubic_smoothing_spin.tex) から根の空間の既約性と一般の平面四次での全2304根の適合性が従う。[圏の特殊化](../../sections/walsh_cubic_smoothing_categories.tex) は四束と隣接の射の積を同時に動かし、射影枠を取った窓の閉包で確認する。

### 二つの三重被覆の分岐

[一か所で全分岐する三重被覆](../../sections/walsh_cubic_ramification.tex) は、位数四の点付きの楕円曲線ごとに三例ある。対称群のGalois閉包から得るエタール二重被覆で添字付けられる。[相補被覆とPrymの方程式](../../sections/walsh_cubic_ramification_formula.tex) を使うと [両方が全分岐する場合](../../sections/walsh_cubic_ramification_moduli.tex) は位数四の自己同型を持つ楕円曲線での一例に限る。

### 接触三次とモジュラー曲線のカスプ

位数四の点付き楕円曲線のTate標準形で [三つのカスプ](../../sections/walsh_cubic_cusps.tex) を消滅サイクル上の指標で区別する。母数は四乗根の空間で [正則に延びる](../../sections/walsh_cubic_cusps_function.tex)。適合する節点では零、不適合なら負の十六分の一になり、無限遠は現れない。[全てのファイバー](../../sections/walsh_cubic_cusps_fibres.tex) は被約既約である。

## Walshの正規K3切断を束を作る前に判定する

[独立稿](../../papers/walsh-geometry.tex) の `th:stack` の三条件について、[局所の正則表現](../../sections/walsh_lattice_spheres.tex)、[解消での数値](../../sections/walsh_lattice_pairing.tex)、[二つの評価](../../sections/walsh_lattice_evaluation.tex)、[格子条件と二つの例](../../sections/walsh_lattice_cuts.tex) を順に使う。三次元の関数体と切断上のBrauer類の位数は区別する。

標準スタックの類のBrauer像が位数4なら、滑らかな部分に制限した持上げのうち法4で例外曲線の和だけ異なるものを試す。交点条件と平方条件のほか、解消で偏極との交点数1の平方零の類がなく、交点数2の平方零の類と持上げの交点数が全て奇数であることが必要十分である。Picard群を偏極で生成されるものに限らない。合格後に圏を比較する場合は独立稿 `c:compare-cuts` が使える。

```sh
python3 computations/walsh_lattice.py
python3 -m unittest discover -s tests -p test_walsh_lattice.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_lattice import examples, check_bounds
print([row[:2] for row in examples()])
print(check_bounds())
PY
```

プログラムは実現した格子と持上げの交点を入力とする。一つの `A1` と一つの `A3`、滑らかな二重被覆の奇偶の例を検算し、第二評価では像と核の階数と次数の絶対値の列が `(((3, 8),), ((3, 8),))` だけ残ることを調べる。独立稿 `th:double` の隣接核の第三成分の訂正は主稿の隣接評価の直後に記した。

### 切断上で位数が下がる場合

[四束の必要十分条件](../../sections/walsh_low_period.tex) では、各持上げに対して同じ傾きの階数1、2、3の根を調べる。位数に制限はない。[二つの評価の十分条件](../../sections/walsh_low_evaluation.tex) では、偏極に垂直な成分の符号を変えた平方の最小値を使う。値が2以上なら小階数の根の検査も省略できる。[二種類の位数、二種類の曲面と反例](../../sections/walsh_low_examples.tex) は解消の周期と格子を指定する。

```sh
python3 computations/walsh_low_period.py
python3 -m unittest discover -s tests -p test_walsh_low_period.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_low_period import example, one_node_obstruction
print(example(2, 1, 5))
print(one_node_obstruction())
PY
```

`example(2, 1, 5)` は一節点、解消の格子は対角成分 `4,-10,-2`、位数2で最小値は `5/2` となる。最後の計算は別の一節点で、偏極に直交する二つの根がどちらの持上げでも四束の存在を妨げることを確かめる。

### 全位数で三条件を検査する

[全判定と全圏の分類](../../sections/walsh_lattice_classification.tex) では、基礎の合同式と次数1、2の鉛筆の条件に、[短い類の四行の表](../../sections/walsh_short_classes.tex) を加える。標準スタックの類を指定するときは、各例外鎖で合同式を解き、残りの判定には任意の一つの解が使える。Brauer類だけを指定するときは、解消のPicard群の法4の元を加えたものも対象にする。独立稿の `th:bare` の仮定の下では合格する持上げは偏極の倍数と例外鎖の巡回で移る。

必要性には [移送した束の安定性](../../sections/walsh_short_deform.tex) と [小階数の束を経由する射](../../sections/walsh_short_necessity.tex) を使う。後者の平方が負の二十六の場合にWalshの合成整域性を使う。位数やPicard数を制限しない。圏を比べる際の切断の選び直しは残る。

```sh
python3 computations/walsh_short_classes.py
python3 -m unittest discover -s tests -p test_walsh_short_classes.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_short_classes import short_examples
for tag, failures in short_examples():
    print(tag, sorted({x[0] for x in failures}))
PY
```

`obstructions(g, basis, h, chains, b)` の入力は順に、周囲の整数格子の交点行列、原始的なPicard群の基底を列にした行列、同基底による偏極、同基底による例外鎖のリスト、滑らかな部分の類の任意の持上げの周囲の整数格子での座標である。幾何の仮定は別に確認する。返り値が空なら合格する。例の `IV` と `allowed` は同じPicard格子を使い、四束の存在と隣接評価までは同じで第二評価の条件で分かれる。

### 一つの非常に一般の四次K3を持つ30節点四次三様体型の圏

[局所同型の延長](../../sections/walsh_quartic_local.tex) で必要な条件は、一般の超平面での三次極式がJacobian環の二次から五次へ単射を与えることである。[圏の個数](../../sections/walsh_quartic_count.tex) では、Picard数1の計算と、同じ切断を持つ全ての中心が一般性の条件を満たす議論を分けた。非常に一般の一曲面に対し圏は274609471488個、中心はその半分である。[二つの中間被覆](../../sections/walsh_quartic_monodromy.tex) は順に中心を残す操作と切断のBrauer類の二倍を残す操作である。[反標準線型系](../../sections/walsh_quartic_incidence.tex) は圏や中心を固定すると現れる。特殊な周期で有限係数の被覆の全点を適合する切断と解釈することはできない。

```sh
python3 computations/walsh_quartic_jacobian.py
python3 -m unittest discover -s tests -p test_walsh_quartic_jacobian.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_quartic_jacobian import counts
print(counts(), counts()//2)
PY
```

一つ目は `verify_thirty_central_nodes.central_form` で中心を再生成するため時間がかかる。付値ごとのピボット数が `[48, 0, 2]` となる。単元を全て消去した後の行列を素数で割るので、行列式全体の付値に比例する桁数を必要としない。

### 四束と点の類を指定しない四次切断

[捻られたMukai格子](../../sections/walsh_mukai.tex)では、まずPicard数1とする。
ベクトルの座標順は球面束の根、偏極、点で、第一座標は通常の階数の四分の一である。
[向きを保つHodge等長写像](../../sections/walsh_mukai_torelli.tex)は
偏極とBrauer類を保つ曲面同型を与え、反転させるものはBrauer類の符号を変える。

```sh
python3 computations/walsh_mukai.py
python3 -m unittest discover -s tests -p test_walsh_mukai.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_mukai import reduce_vector, orbit, root
print(reduce_vector((4, 0, -1)))
print([orbit(root(i)) for i in range(-1, 5)])
PY
```

格子の行列式は −64、四つの反射の積は第一列が (1, −4, 10) の逆向き四移動になる。
根と等方ベクトルの有限標本は[絶対値の降下と群の証明](../../sections/walsh_mukai_group.tex)の補助である。
最後は一本の反射で点の負と、[四軌道の巡回順序](../../sections/walsh_mukai_cycle.tex)に従う 3, 0, 1, 2, 3, 0 が得られる。

[正規切断の導来同値](../../sections/walsh_mukai_resolution.tex)には
独立稿の四束の局所表現と各指標の直線束への移送を使う。
[球面捻りの積](../../sections/walsh_mukai_twists.tex)は正規切断にも成り立つ。
[比較の範囲](../../sections/walsh_mukai_comparison.tex)では、
[捻った核から得る整性](../../sections/walsh_mukai_integral.tex) と、任意の三角同値に対する表現可能性および向きの外部入力を区別している。

### 偏極の直交補と二つの巡回群

[指標の核の判別群](../../sections/walsh_period_character.tex) の等方元は一つの位数四の群になる。この群と拡大後の判別群を同定すれば [偏極と捻りを同時に構成](../../sections/walsh_period_character_lift.tex) できる。[正規な適合切断の全域](../../sections/walsh_period_character_cuts.tex) でこの同定の二つの選び方が反対窓に対応する。[Picard 数一の場合](../../sections/walsh_period_character_partners.tex) では核の整 Hodge 格子だけで四次曲面と符号を除いた捻りを復元できる。非常に一般の四次曲面を固定すれば、この格子の同型類は中心の同型類に対応する。

```sh
python3 computations/walsh_period_character.py
python3 -m unittest discover -s tests -p test_walsh_period_character.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_period_character import changes, possible, quotient
assert len(quotient()) == 4 and possible() == [(2, 6)]
print(sum(n for (p, q), n in changes().items() if p == q))
PY
```

四つの等方元、拡大の三つの Smith 標準形、二つの巡回群への符号の作用、許される内積と平方の剰余を検算する。最後の 8 は二つの符号が一致する判別形式の自己同型の数である。

### 平面を固定する対合で反対窓と一致する切断

[次数二の del Pezzo 曲面とその上の曲線](../../sections/walsh_plane_involution.tex) から滑らかな四次を構成する。二次曲面を被覆する因子から離れた場所で、符号を交換する自己同型がある。[六次元の空間での奇二次形式](../../sections/walsh_plane_involution_signs.tex) ごとに [印の個数](../../sections/walsh_plane_involution_size.tex) を求め、[この族の次元が最大](../../sections/walsh_plane_involution_dimension.tex) であることを示す。

```sh
python3 computations/walsh_plane_involution.py
python3 -m unittest discover -s tests -p test_walsh_plane_involution.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_involution import *
assert len(odd()) == 28
assert all(lift_count(t)[0] == 8192 for t in odd())
print(symplectic(2))
PY
```

最後の三値は二形式を保つ対合の固定点数、その補集合の Euler 数、非自明表現の次元である。有限計算では不変格子の像を先頭八座標、双対を次の八座標とし、直交補に三つの双曲平面を使う。同型類数は切断の取替えを行う前の値である。

### 二重平面の交換

[位数八の二面体群](../../sections/walsh_plane_duality.tex) が作用する曲面から二つの K3 への二重被覆を作る。平面を固定する対合の不動曲線と商の反標準写像の分岐曲線を交換する。[整格子での像](../../sections/walsh_plane_duality_integral.tex) から、反不変な有理 Hodge 構造が一致するが交叉形式が二倍になる。[非常に一般の対では Fourier–Mukai 同値がない](../../sections/walsh_plane_duality_period.tex)。[巡回四重被覆](../../sections/walsh_plane_duality_cyclic.tex) では分解したグラフから位数四の作用が戻る。

```sh
python3 computations/walsh_plane_duality.py
python3 -m unittest discover -s tests -p test_walsh_plane_duality.py
python3 - <<'PY'
from computations.walsh_plane_duality import *
G, J = model()
assert (sp.eye(14)-J)*(sp.eye(14)+J) == 2*sp.eye(14)
print(factors(G))
PY
```

二面体群と方程式の恒等式のほか、平方二の直交基底二つと負の D₄ 三つの例で判別群と二つの指数を検算する。本文の格子の計算は交叉形式の倍率と二つの原始直交補の貼合せから従う。

### 一つの双接線と七本組

[反不変格子の六次元の商](../../sections/walsh_plane_bitangents.tex) は、交換した側の二重平面では反標準類に法二で直交する部分の商に移る。[一つの例外曲線と双接線](../../sections/walsh_plane_bitangents_line.tex) を選ぶのが符号を交換する印である。その双接線を含む [七十二の七本組](../../sections/walsh_plane_bitangents_seven.tex) を使って平面七点型の圏に対応させる。[二組の例外曲線のモノドロミー](../../sections/walsh_plane_bitangents_monodromy.tex) は二つの W(E₇) の直積である。

```sh
python3 computations/walsh_plane_bitangents.py
python3 -m unittest discover -s tests -p test_walsh_plane_bitangents.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_bitangents import *
rows, degrees = incidences()
assert len(rows) == 288 and sum(degrees.values()) == 288*7
print(sorted(set(degrees.values())))
PY
```

七点の吹上げ基底で五十六曲線の剰余と二次精密化を全て調べる。交点数が零の七本組は 576 個で、二本ずつを対応する双接線に写すと 288 個の集合を得る。圏の対応は二成分の幾何データの間の入射を意味する。

### ノルムでの判定と直線の検出

[次数一の類からの逆構成](../../sections/walsh_plane_norm.tex) と [印の同値関係](../../sections/walsh_plane_norm_marks.tex) を使うと、[交換先の K3 の直線束のノルム](../../sections/walsh_plane_norm_order.tex) で元の Brauer 像の位数を判定できる。[交換する二次曲線の対](../../sections/walsh_plane_norm_lines.tex) は相手の直線の対と対応する。

```sh
python3 computations/walsh_plane_norm.py
python3 -m unittest discover -s tests -p test_walsh_plane_norm.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_norm import *
assert all(unit_charts(F)) and all(unit_charts(G))
print(sp.factor(G.subs(z, 0)))
PY
```

有理係数の例では F = x²y² + z(x³ + y³) + z⁴、Q = xy − (x + 2y)²/2 + 2z² とした。F と G = Q² − F の滑らかさを有理数上のイデアルで検査する。z = 0 では二本の二次曲線に分かれる切断と、二本の直線を含む切断が互いに対応する。格子での指数は一つの例で検算し、印の分類は本文で証明する。

### 双接線ごとの障害と二次曲線の出現

[四つの障害の表](../../sections/walsh_plane_walls.tex) は、交換先で例外曲線をノルムに持つ
次数一の類と、元の del Pezzo 曲面の根・例外曲線で読める。
[少なくとも一つの印が失われる](../../sections/walsh_plane_walls_image.tex) 平方は
−2, −4, −6, −8, −10, −14 の六つ。
[二次曲線の対の因子](../../sections/walsh_plane_walls_contact.tex) では非常に一般に
一本の双接線だけで位数が下がり、そこでの
[適合する印の数](../../sections/walsh_plane_walls_count.tex) は同定を保てば 552960 個。
ここでの接触は交換先の二重平面上の例外曲線と四次切断の分岐曲線の接触である。

```sh
python3 computations/walsh_plane_walls.py
python3 -m unittest discover -s tests -p test_walsh_plane_walls.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_walls import wall_table
print(sorted((row, d, sorted(t)) for (row, d), t in wall_table().items()))
PY
```

### 交換先の次数一の直線束が定める因子

平面を固定する対合を指定すると [周期の群](../../sections/walsh_plane_divisors.tex) は
反不変格子で正の二平面の向きを保つ群全体となる。
交換先の例外曲線をノルムに持つ直線束の平方 −2t ごとに
[一つの原始的な既約因子](../../sections/walsh_plane_divisors_period.tex) がある。
これらが [捻りが消える軌跡](../../sections/walsh_plane_divisors_image.tex) を尽くし、
印が不適合となる軌跡は t = 1, 2, 3, 4, 5, 7 の六因子である。
どちらもある印が存在する条件であり、圏の切断の選び直しを施す前の主張。

```sh
python3 computations/walsh_plane_divisors.py
python3 -m unittest discover -s tests -p test_walsh_plane_divisors.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_divisors import multiples
print([(t, multiples(t)) for t in (1, 6, 7)])
PY
```

### 二つの Brauer 群と同時に位数の下がる双接線

[対応の核](../../sections/walsh_plane_kernels.tex) は相手の del Pezzo 曲面の Picard 群を
ノルムと反標準類で割った群。二つの像の次元の和が Picard 数から八を引いた数になる。
同じ双接線では二倍の値が一定で、適合性の検査前に
[全ての半分](../../sections/walsh_plane_kernels_fibres.tex) が等しい回数現れる。
二つの七次元空間の部分空間は次元の和が十二以下なら
[同時に稠密に実現](../../sections/walsh_plane_kernels_dense.tex) できる。
[二十八本のうち何本か](../../sections/walsh_plane_kernels_counts.tex) は
七点表示の例外曲線の像との共通部分で決まる。

```sh
python3 computations/walsh_plane_kernels.py
python3 -m unittest discover -s tests -p test_walsh_plane_kernels.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_kernels import counts
print(sorted(counts()[5].items()))
PY
```

### 印を指定した二曲面の特殊化

[法四での相互の包含条件](../../sections/walsh_plane_specialization.tex) は、
既存の Picard 格子を代数的に保つときの Brauer 群の全関係を制御する。
元の切断にある適合性と不適合性は両方で保てる。
二つの印を指定すると [位数の九通りと最小 Picard 数](../../sections/walsh_plane_specialization_mark.tex)
が実現できる。Picard 数九では一本の双接線上で同じ像を与える印が百二十八個ずつに分かれる。

```sh
python3 computations/walsh_plane_specialization.py
python3 -m unittest discover -s tests -p test_walsh_plane_specialization.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_specialization import line_pairs, orders
print(sorted({orders(x, y) for x, y in line_pairs(4)}))
PY
```

### 六因子で印を忘れる

[Picard 数九の全分布](../../sections/walsh_plane_admitted.tex) では、
ある Brauer 類の上の適合印が全てなくなるのは t = 1, 2, 3 の場合だけである。
t = 4, 5, 7 では自明な類の上の一部が失われる。
ここで比較するのは固定した四次切断上での同定を保つ印である。

```sh
python3 computations/walsh_plane_admitted.py
python3 -m unittest discover -s tests -p test_walsh_plane_admitted.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_admitted import row
print([t for t in range(1, 8) if row(t)[0]])
PY
```

### 二つまたは十六の完全線型系

Picard 数九の交換先に奇数次数の曲線があると
[二つの系列](../../sections/walsh_plane_odd_period.tex) がある。
[最小の奇数次数とその次数での最大算術種数](../../sections/walsh_plane_odd_curves.tex) を
ともに実現する完全線型系が二つなら一本の双接線で位数が下がり、
十六なら全てで位数四である。後者では [八つの平面](../../sections/walsh_plane_odd.tex)
の任意の二つを一本の双接線がつなぎ、各頂点は平面七点型のデータを与える。
[種数零の場合の偶八本](../../sections/walsh_plane_odd_eight.tex) も線型系だけから復元する。

```sh
python3 computations/walsh_plane_odd.py
python3 -m unittest discover -s tests -p test_walsh_plane_odd.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_odd import gram, plane_groups
print([j for j, n in enumerate(gram(2, next(iter(plane_groups().values())))[0]) if n == 0])
PY
```

### 交換先の対合で保たれる階数二の球面束

[全 Picard 数の傾き安定束](../../sections/walsh_plane_spherical.tex) を対合で不変な直線束の捻りまで調べる。
七十二類が平面七点型の例外束の引戻しである。ほかは滑らかな逆像を持つ例外曲線で決まる。
二直線に割れると [二つの半安定な拡大](../../sections/walsh_plane_spherical_split.tex) が現れ、
[不動曲線上の自己拡大](../../sections/walsh_plane_spherical_fixed.tex) が接点を復元する。
検算では平面二次曲線 xy = s z² の上の次数一の束を二行二列の行列の余核で表示する。
行列は各ファイバーで階数一である。s = 0 の二成分への多重次数が転置で入れ替わる。

```sh
python3 computations/walsh_plane_spherical.py
python3 -m unittest discover -s tests -p test_walsh_plane_spherical.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_spherical import conic, types
m, (x, y, z, s) = conic()
assert m.det().subs({x:y, z:1}) == y*y-s
assert sum(c for c, _ in types().values()) == 56
PY
```

### 交換した四次の間の二次有理写像

Picard 数九でノルムの像の次元が零の側を S とする。
[偶八本からの押出し](../../sections/walsh_plane_nikulin.tex) の整数格子を使うと
[判別式により向きが一意](../../sections/walsh_plane_nikulin_lattice.tex) である。
[交換先の偶八本の存在](../../sections/walsh_plane_nikulin_criterion.tex) は
十六の線型系と −1 が法 4t−3 で平方になることの二条件と同値。
[この場合に限り](../../sections/walsh_plane_nikulin_map.tex) S から交換先への二次有理写像があり、
どの偶八本で被覆しても縮約で偏極を忘れた S が得られる。超越格子への作用は符号を除き二面体対応になる。

```sh
python3 computations/walsh_plane_nikulin.py
python3 -m unittest discover -s tests -p test_walsh_plane_nikulin.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_nikulin import square_roots
print([square_roots(4*t-3) for t in range(2, 5)])
PY
```

### 二次有理写像の同値類

[両側の自己同型までの一対一対応](../../sections/walsh_plane_quotients.tex) は
被覆対合の共役類、偶八本の軌道、法 4t−3 の −1 の平方根を符号まで取ったものを同定する。
[二つの非同値な写像](../../sections/walsh_plane_quotients_curves.tex) を与える t = 22 の例では、
二つの分岐の組が次数十三の有理曲線を五本共有する。

```sh
python3 computations/walsh_plane_quotients.py
python3 -m unittest discover -s tests -p test_walsh_plane_quotients.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_plane_quotients import A, CHANGE, DEG
print(CHANGE[0][0]*DEG % A)
PY
```

### 正規切断の十九次元の周期と二重被覆の因子

[原始な部分格子](../../sections/walsh_period.tex)を向き付きMukai格子に残し、
[点と基底を指定せずに復元](../../sections/walsh_period_recovery.tex)する。
[判別形式と二つの算術群](../../sections/walsh_period_group.tex)で使う元は、
部分格子の双対ベクトルを16倍し、三座標を法16で取ったもの。

```sh
python3 computations/walsh_period.py
python3 -m unittest discover -s tests -p test_walsh_period.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_period import mirrors
print([(d, -2*n) for d, n, count, rep, lift in mirrors() if lift[-1]])
PY
```

判別群の位数64、三つの列の候補数 (4, 8, 8)、等長群の位数16である。
[許容周期](../../sections/walsh_period_image.tex)を取る前の二重被覆で
[反射による分岐](../../sections/walsh_period_reflections.tex)の三つの型は、
原始法線の可除度と平方の順で (2, −4), (4, −8), (8, −16) となる。
後二者は短い類の表の行IIと次数1の平方零の類でそれぞれ除かれる。
前者が[二次曲面の二重被覆](../../sections/walsh_period_branch.tex)を与える。
[各因子の既約性と被覆対合の作用](../../sections/walsh_period_orbits.tex)では
二次錐を含む。余次元2以上の全ての固定部分を列挙したわけではない。

### Walshの二重被覆と二つの四次曲面

切断のPicard格子が二つの罫線の引戻しの張る U(2) に等しいとする。
[一方の罫線と二つの持上げの一方](../../sections/walsh_eight.tex)を選び、
[Mukai格子の中で双曲平面を取り替える](../../sections/walsh_eight_basis.tex)と、
捻りのない滑らかな四次曲面に次数8の楕円鉛筆が得られる。
[逆行列による復元](../../sections/walsh_eight_inverse.tex)では
二つの罫線に垂直で点と −1 で交わる等方元を零次に取る。

```sh
python3 computations/walsh_eight.py
python3 -m unittest discover -s tests -p test_walsh_eight.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_eight import BASIS, LIFT, SWAP, discriminant_action
print(BASIS.det(), discriminant_action(SWAP*LIFT))
print([2**37 // m for m in (2, 4, 8)])
PY
```

[超越格子からの貼合せ](../../sections/walsh_eight_isometries.tex)で四本の鉛筆と二曲面を数える。
二つの操作の積は行列式 −1 の基底変更後、判別群で列 (3, 0), (0, 1) を持つ。
[一方の変更は相手の四次曲面、両方の変更は同じ曲面の相手の鉛筆](../../sections/walsh_eight_four.tex)となる。
最後の出力は二重被覆の曲面を固定した[切断と圏の組の個数](../../sections/walsh_eight_number.tex)である。
[三つの位数の実現](../../sections/walsh_eight_examples.tex)には
二次曲面の四隅での一次項と有理固有空間の次元を使う。

[安定な制限の相対Quot](../../sections/walsh_eight_quot.tex)から
[普遍商による同値](../../sections/walsh_eight_transform.tex)を作ると、
[次数 −4 と −3 の相対Picard](../../sections/walsh_eight_picard.tex)が
順に二重被覆ともう一枚の四次曲面になる。前者の普遍層は逆のBrauer類で捻られる。

### 対称軸が一つの30節点四次三様体型の圏と四つの切断

[幾何側の条件](../../sections/axis_quartic.tex)は、射影三空間上の階数2の束で
行列式が O(4)、全切断の次元が4、大域生成の三つである。
[一次表示による復元](../../sections/axis_quartic_monad.tex)と
[関係空間の評価](../../sections/axis_quartic_graph.tex)があるので、
有限Frobenius条件や点スキームの次元を幾何側の条件に入れずに済む。
[圏同値に対応する同一視](../../sections/axis_quartic_categories.tex)は射影変換と評価核の双対への交換である。

```sh
python3 computations/axis_quartic.py
python3 -m unittest discover -s tests -p test_axis_quartic.py
PYTHONPATH=computations python3 - <<'PY'
from axis_quartic import dot, residual_classes
fixed, extra, moving = next(residual_classes(2))
print(dot(fixed, (1, 0), 2), dot(moving, (1, 0), 2))
PY
```

反対切断の核の非零な二次式があれば対応する二次曲面上に一次捩りの切断が四本ある。
[二平面では障害類の同時零化](../../sections/axis_quartic_planes.tex)、
[整な二次曲面では零スキームの長さ](../../sections/axis_quartic_quadric.tex)で排除する。
錐の解消で交点数だけから残る固定部と可動部は負切断と繊維のそれぞれ二倍で、
負切断との交点数は −4 と 2 である。負切断への制限が最後の候補を排除する。
既存の二十点の例の両辺から別々に加群を作ると、次元列 (4, 6, 4, 0) と反対階数10が得られる。

### 四次のGrassmann写像の空間

[零曲線の連結性](../../sections/axis_maps.tex)により、四次の射は
[次元44と48の滑らかな二成分](../../sections/axis_maps_components.tex)に分かれる。
後者のパラメータは[二次式の四空間と直交する二形式](../../sections/axis_maps_null.tex)である。

```sh
python3 computations/axis_maps.py
python3 -m unittest discover -s tests -p test_axis_maps.py
PYTHONPATH=computations python3 - <<'PY'
from axis_maps import missing_monomials, tangent_count
print(list(missing_monomials()))
print(tangent_count(0), tangent_count(4))
PY
```

[零相関束の二平面と双対](../../sections/axis_maps_lines.tex)を交代行列で検査する。
二つの二次曲線の結合は次数4で、射の次数は16である。
接次元の別の検算には、六つの四次式を変分してPlücker二次式の一次項を取る。
その像は六式で生成されるイデアルの次数8であり、共通倍率を引く。
座標の平方で引き戻した例では残る単項式は指数 3,1 と 3,1 の各組の位置を
独立に入れ替えた四つで、接次元は48となる。
[両成分の同じ三段の乗法](../../sections/axis_maps_categories.tex)により一軸の全圏と
[反転の階数6の全圏](../../sections/axis_maps_cohomology.tex)を得る。

### 四次K3の二平面とWalshの四対象

Picard群が超平面と楕円八次で生成される四次曲面は、
[四切断の束と二平面](../../sections/walsh_octic.tex)から得られる。
二つの鉛筆の和は四倍の超平面である。Serre拡大に使うのは相対Quotから見た
繊維の残余の鉛筆である。

```sh
python3 computations/walsh_octic.py
python3 -m unittest discover -s tests -p test_walsh_octic.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_octic import SMALL, VERTICES, G
for m in (SMALL, VERTICES):
    print(list((-m.T*G*m)[0, 1:]))
PY
```

[四対象の移送](../../sections/walsh_octic_vertices.tex)で四次曲面側の階数は 1, 3, 5, 7、
移送後は全て4である。上の積の二出力は [4, 6, 4] と [4, 10, 20] となる。
[二回乗法と頂点の積](../../sections/walsh_octic_arrows.tex)では起点が −3 で、
[次数 −3 の相対Picardと双対による交換](../../sections/walsh_octic_flags.tex)では
残余の鉛筆を新しい繊維と読むと束の射影同型類が保たれる。
[二平面を動かすときの二つの類](../../sections/walsh_octic_density.tex)は
切断付き圏ごとの数であり、固定した基底での二平面の個数とは区別する。

### 四切断の二平面と中心への射影

[普遍入射](../../sections/walsh_projection.tex)を使えば、
行列式の四次曲面が特異でも四対象の順方向の積を固定できる。
[随伴の単位の錐](../../sections/walsh_projection_boundary.tex)から
[中心切断への線型写像](../../sections/walsh_projection_center.tex)が得られる。
[二つの制限関手](../../sections/walsh_projection_match.tex)を比較し、
Picard数2の滑らかな四次曲面を一枚得られるとき
[中心への二重射影](../../sections/walsh_projection_degree.tex)を示す。

```sh
python3 computations/walsh_projection.py
python3 -m unittest discover -s tests -p test_walsh_projection.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_projection import PROJECTION, Q, V
print(list(PROJECTION*V), Q.rank())
PY
```

交代形式を標準化した後に核の方向、二平面の直交補、反射の射影像を検算する。
階数は外積形式が6、射影と像の二次形式が5である。
開チャートで分岐の逆像は sv − tu + 1 = 0 となる。
最後の出力は五個の零と5である。

### 中心の二次式でWalshの軸を数える

[四つの矢の線型結合の行列式](../../sections/walsh_norm.tex) は五つの四次式になる。一軸では束の評価核の六つの座標を一つ射影したものに等しい。[非常に一般の旗における接錐の比較](../../sections/walsh_norm_cones.tex) で値と分岐を同時に得て、[行列式を特殊化](../../sections/walsh_norm_limits.tex) する。特異曲線に沿って半単純表現を特殊化すると [各点で可逆な矢が存在](../../sections/walsh_norm_base.tex) するので、[射影の階数は常に五](../../sections/walsh_norm_rank.tex) になる。[逆向きに二重被覆から対称性を復元](../../sections/walsh_norm_axes.tex) すれば、底の階数五は一軸、三は反転との交叉を特徴付ける。

```sh
python3 computations/walsh_norm.py
python3 -m unittest discover -s tests -p test_walsh_norm.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_norm import specialization_table
print([(k.cols, a.rank(), q.rank()) for k,a,q in specialization_table()])
PY
```

最後は核の次元、射影の階数、双対側に引き戻した二次式の階数。階数だけでは射影が四、二次式が三という場合が残る。特異曲線での可逆性を使うのがこの場合である。

### 楕円八次の分岐点から中心を作る

束の滑らかな零曲線を取り、[次数四の直線束の乗法の核](../../sections/walsh_contact.tex) の行列式で曲線を含む四次曲面の網に直線を引く。[二つの楕円鉛筆](../../sections/walsh_contact_pencils.tex) と [矢の行列式](../../sections/walsh_contact_lines.tex) でその上の二重被覆を中心の直線切断と比較する。網の中で [射影して動かない四点](../../sections/walsh_contact_branch.tex) から、[交代形式と四次の分岐因子](../../sections/walsh_contact_global.tex) が復元される。

```sh
python3 computations/walsh_contact.py
python3 -m unittest discover -s tests -p test_walsh_contact.py
PYTHONPATH=computations python3 - <<'PY'
import sympy as sp
from walsh_contact import binary_discriminant
v=sp.Matrix([[1,0],[0,1],[1,1],[1,-3]])
print(binary_discriminant(v),binary_discriminant(v*sp.diag(2,1))//binary_discriminant(v))
PY
```

最後の比は4096で、変数変換の行列式の十二乗。直線を与える束の行列式の次数が負二なので [次数二十四の判別式](../../sections/walsh_contact_discriminant.tex) が得られる。特異な零曲線はちょうどこの上にある。[偶接触を持つ射からの逆構成](../../sections/walsh_contact_inverse.tex) では、直線の一致を課すことで余分な射影中心の選択を除いている。

### 四次曲面上の六次曲線からBrauer類を復元する

[等方二平面の一般の四次曲面](../../sections/walsh_sextic.tex) 上で、超平面と六、片方の楕円鉛筆と四で交わる [平方四の類](../../sections/walsh_sextic_pair.tex) は二つある。[二つの線型系の被覆](../../sections/walsh_sextic_branch.tex) で底の二次曲面を正規化すると [中心そのもの](../../sections/walsh_sextic_vertices.tex) になる。両方とも基点がなく、一般元は種数三である。[普遍直線束の障害](../../sections/walsh_sextic_brauer.tex) が求めるBrauer類で、もう一つの楕円鉛筆に替えると被覆変換で符号が変わる。

```sh
python3 computations/walsh_sextic.py
python3 -m unittest discover -s tests -p test_walsh_sextic.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_sextic import C, F, H, inner, pencils
print([[inner(H,a),inner(C,a),inner(F,a)] for a in pencils(C)+pencils(F)])
PY
```

[楕円八次の相対Picard曲線](../../sections/walsh_sextic_torsor.tex) によって普遍束の障害の位数が四であることを示す。一般繊維の因子の次数は全空間の二つの超平面から読み取れる。指数四の一般商だけから位数四とは言えない。

### 埋込みを忘れた種数一曲線

底は射影三空間。関数体上の種数一曲線に [二つの縮約を持つモデルの存在](../../sections/walsh_torsor.tex) を課す。曲線自体には原点も偏極も指定しない。[同型はモデルへ一意に延長](../../sections/walsh_torsor_model.tex) する。八次曲線上の [二つの普遍束の直像](../../sections/walsh_torsor_matrix.tex) には [次数差が一](../../sections/walsh_torsor_degree.tex) の関係があり、[評価核双対は次数三のPicard曲線](../../sections/walsh_torsor_dual.tex) を取る操作である。これが [一軸の無標識の圏の全分類](../../sections/walsh_torsor_inverse.tex) を与える。

```sh
python3 computations/walsh_torsor.py
python3 -m unittest discover -s tests -p test_walsh_torsor.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_torsor import incidence_intersection
import sympy as sp
t=sp.Symbol('t')
print(incidence_intersection(1,t).expand())
PY
```

最後の式で二つの端の混合項の係数を四で割ると、二つの射の繊維での次数一と八が出る。

### 二本の八次曲線と十六次曲面

[二本の楕円八次を結ぶ四次の鉛筆](../../sections/walsh_linkage.tex) での残余を、[次数三の直線束の一次関係](../../sections/walsh_linkage_syzygy.tex) から埋込みごと取り戻す。各曲線の一点ずつを通る [平面の射](../../sections/walsh_linkage_product.tex) は正規化で、像は [二族の平面三次を持つ十六次曲面](../../sections/walsh_linkage_image.tex)。型 (1,8) の偏極付き正規化から両曲線が分かる。[逆構成](../../sections/walsh_linkage_inverse.tex) の条件は片方の族だけで検査でき、同じ束の滑らかな切断への交換で圏を分類する。

```sh
python3 computations/walsh_linkage.py
python3 -m unittest discover -s tests -p test_walsh_linkage.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_linkage import intersection, N, F, G
print([intersection(N-F,z) for z in [F,G,N-F,N]])
PY
```

張る平面を引き戻し、楕円曲線を除くと残余の次数は十三。二成分なら六と七。有限射の次数は三の可能性が残るが、十六を割らないので排除できる。

### 曲線族で比較する二組の束

[二対象のExtの次元](../../sections/walsh_relative.tex) は非被約な繊維を含めて一定である。[滑らかな曲線の積分変換](../../sections/walsh_relative_smooth.tex) で得た八次元の同定を [整な曲線での一次関係](../../sections/walsh_relative_integral.tex) により [全域に延長](../../sections/walsh_relative_extend.tex) する。行列式の微分とSerre双対で [全相対Ext代数](../../sections/walsh_relative_algebra.tex) が決まる。

```sh
python3 computations/walsh_relative.py
python3 -m unittest discover -s tests -p test_walsh_relative.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_relative import Z, syzygy
for mode in ('node','cusp'):
    a,r,v=syzygy(mode)
    print(mode,(a*r.reshape(12,1)).expand().is_zero_matrix,(v.T*r).expand().is_zero_matrix)
PY
```

節点では定数項と最高次の係数を貼り、尖点では一次の係数を指定した正規化上の例を使う。元の八次と一次関係から得る八次には共通の四次式が二つある。この計算は関係と埋込みの式の検算であり、全ての曲線族の主張は本文の証明による。

### 二頂点と高次同型

[Kronecker箙の双対両側加群の逆の冪](../../sections/walsh_higher.tex) と [二乗零の拡大のHochschild複体](../../sections/walsh_higher_weight.tex) を計算する。次数零に八本の矢を持つ今回の二対象では、線型項を固定した [高次同型の延長と一意性](../../sections/walsh_higher_gauge.tex) が従う。[極小模型への移送](../../sections/walsh_higher_transfer.tex) を使って [アフィン開集合での比較](../../sections/walsh_higher_local.tex) を得る。

```sh
python3 computations/walsh_higher.py
python3 -m unittest discover -s tests -p test_walsh_higher.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_higher import relations
m=relations(8)
print(m.shape,m.to_DM().to_sparse().rank())
PY
```

最後は逆向きの矢を一つだけ含むループが全ての矢と可換になる条件。各頂点に一本ずつ関係があるため、この二本を除いて零となる。二本矢の場合には消滅が使えない。

### 一軸の有理四次元モデルの導来圏

[二束の生成](../../sections/walsh_fourfold.tex) と [グラフ両側加群](../../sections/walsh_fourfold_graph.tex) から [局所の積上の核](../../sections/walsh_fourfold_kernel.tex) を作る。二対象での値を指定すると同型の選択が一意になり、[二モデルの導来同値](../../sections/walsh_fourfold_glue.tex) が特異な零曲線を含めて成立する。逆向きには [反標準環の復元](../../sections/walsh_fourfold_base.tex) と [点の像の行列式](../../sections/walsh_fourfold_curve.tex) を使う。[一軸の無標識の圏との全単射](../../sections/walsh_fourfold_category.tex) は圏の同値類を比較している。

```sh
python3 computations/walsh_fourfold.py
python3 -m unittest discover -s tests -p test_walsh_fourfold.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_fourfold import reversal, picard
print([reversal(i) for i in range(5)],sorted({min(x,8-x) for x in picard()}))
PY
```

語に仕切りを挿入する複体の可縮性、Čechの積の反転符号、次数八の束と逆線束で移せる二種類のPicard曲線を検算する。核の貼合せには本文の証明を使う。

### 有理四次元モデルと導来同値な全ての滑らかな射影多様体

[反標準系の基点の回復と指数](../../sections/walsh_partners.tex) および [片側から第二の縮約を復元する補題](../../sections/walsh_partners_unique.tex) で相手を限定する。[最小周期による個数](../../sections/walsh_partners_number.tex) は1または2。[射の対称性](../../sections/walsh_partners_symmetry.tex) と [対合の不変接次元](../../sections/walsh_partners_bound.tex) から、四切断の44次元の空間で余次元6以上を除き [二つの非同型な有理四次元多様体](../../sections/walsh_partners_general.tex) を得る。

```sh
python3 computations/walsh_partners.py
python3 -m unittest discover -s tests -p test_walsh_partners.py
PYTHONPATH=computations python3 - <<'PY'
from walsh_partners import count_rows, tangent
print(min(44-r[-1] for r in count_rows()),44-tangent(3,1,6)-6)
PY
```

四次式と八次式の単項式を数えて各行を検算する。最後の二数は対合の入射の次元上界からの余次元と、固定平面の交代跡で排除した場合を残すと得られてしまう弱い値である。上界の等号成立は仮定しない。

### 反転の反対階数6と有理五次元多様体

[二次式の射と直線の入射](../../sections/reflection_fivefold.tex) を取り、[二つの縮約を指定せずに逆構成](../../sections/reflection_fivefold_inverse.tex) する。[滑らかな超平面切断](../../sections/reflection_fivefold_section.tex) からも包含まで戻る。[射影直線束の二分法](../../sections/reflection_fivefold_bundles.tex) は反標準束の半分の完全線型系が三次元の像を持つ場合を扱う。四切断なら一軸、五切断ならこの五次元多様体の滑らかな切断となる。五次元多様体および後者の切断は [導来圏から復元](../../sections/reflection_fivefold_rigidity.tex) できる。[無標識の圏との全単射](../../sections/reflection_fivefold_category.tex) には五次元多様体の同型類だけを使う。

```sh
python3 computations/reflection_fivefold.py
python3 -m unittest discover -s tests -p test_reflection_fivefold.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_fivefold import incidence
flags,cut=incidence(5)
print(sorted({(len(f),len(f & cut)) for f in flags.values()}))
PY
```

小さい有限体で点に対応する二次曲面上の二種類の線型空間の大きさと、切断上の交わりが与える極性を調べる。交点数は普遍商束の第二Chern類に関する積から求める。導来圏による復元は標数零での証明を使う。

### 平方を含む反転の系と楕円曲線上の六点

反対階数六で平方を含む四次元系を取る。
[無限遠の滑らかな平面三次](../../sections/reflection_square_cubic.tex) と非零二捩れが
最高次部の三式を決める。この三次は変数の平面上で考える。
[一次項と六点の因子](../../sections/reflection_square_cubic_six.tex) から圏を復元し、
[正規化と導手](../../sections/reflection_square_cubic_normalization.tex) で
非正規な偏極曲面を作る。反標準像は [ヤコビアン三次曲面](../../sections/reflection_square_cubic_surface.tex)
となる。一次項が平行移動で消えるときは二成分を貼る。

```sh
python3 computations/reflection_square_cubic.py
python3 -m unittest discover -s tests -p test_reflection_square_cubic.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_square_cubic import anticanonical, hilbert
assert hilbert(6) == 6 and anticanonical().det().expand() == 0
PY
```

### 根を楕円曲線へ制限する条件

[六点の商](../../sections/cubic_six_points.tex) の三次曲面の上で、
[非零二捩れに制限される根](../../sections/reflection_square_roots.tex) の軌道が反転側の圏を分類する。
像は [重み十二の反標準因子](../../sections/reflection_square_roots_divisor.tex) である。
[三次曲面に貼合せを施した抽象曲面](../../sections/reflection_square_roots_forget.tex) が
反対階数六の偏極を許す条件も同じで、一般の二つの圏は二重六を与える。
[例外的な根の増加](../../sections/reflection_square_roots_pairs.tex) を
六点の対から読み、自己同型群の商を取る。検算では複素楕円曲線の六十二捩れの群を使う。

```sh
python3 computations/reflection_square_roots.py
python3 -m unittest discover -s tests -p test_reflection_square_roots.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_square_roots import choices, examples
assert [len(choices(examples(i))) for i in range(4)] == [2, 4, 6, 8]
PY
```

### 一つの三次曲面鉛筆型の圏から反転と七点の圏へ

[短い有理曲線への射](../../sections/reflection_square_pencil.tex) は非零二捩れごとに八重になる。
滑らかな無限遠の平面三次を固定すると、[三重対称性](../../sections/reflection_square_pencil_symmetric.tex) によって反転側の一次項の転置が二重六の交換を表す。
[行列式の展開](../../sections/reflection_square_pencil_fibres.tex) では対称部分が鉛筆の二次項を決め、交代部分を表すベクトルとその負が一つの三次曲面を決める。
一般に [三次曲面鉛筆型の一つの圏に反転の二十四類と七点の百九十二類が対応](../../sections/reflection_square_pencil_three.tex) する。異なる成分の圏の間で同じデータを共有することを数える。
中央側の微分はこの入射条件から外している。

```sh
python3 computations/reflection_square_pencil.py
python3 -m unittest discover -s tests -p test_reflection_square_pencil.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_square_pencil import fibre
for p, (target, jac, c) in fibre().items():
    print(p, target, jac, c)
PY
```

例では $2G(b)=(5,5,5)$ とする。二式の差は $(x-y)(x+y-4z)$ とその巡回置換になる。
三変数が全て異なれば三つの一次式が全て消えるので矛盾する。
従って全て等しい二点と、二つが等しく残りがその三倍となる六点を得る。
対称部分を対角成分 $1,2,3$ として四つの異なる定数項を確認する。

### 三つの分岐面と二重六を入れ替える群

無限遠の滑らかな $E$ と、偏微分で割って非零の二次項 $Q$ を固定し、一次項だけを動かす。
反転の各八点の [分岐面](../../sections/reflection_pencil_vertices.tex) は $E$ の双対を無限遠に持つ錐になる。
[二頂点の差](../../sections/reflection_pencil_vertices_difference.tex) は残る一つの非零二捩れの極二次式系を $Q$ に適用して得る。
従って三つの頂点は異なり、[三つの $W(D_4)$ と停留点の置換が独立](../../sections/reflection_pencil_vertices_independence.tex) になる。

```sh
python3 computations/reflection_pencil_vertices.py
python3 -m unittest discover -s tests -p test_reflection_pencil_vertices.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pencil_vertices import group
g = group()
print(g.order(), g.orbit(0), g.stabilizer(0).order())
PY
```

記号計算では三次式の定数倍を揃え、線型項から三つの頂点を求める。
群の計算では四対を $0,1$ から $6,7$ まで順に並べ、同符号の交換三つと逆符号の交換一つを使う。

### 八停留点の置換群と特殊な鉛筆で残る長さ

[二つの単純分岐の分離](../../sections/reflection_pencil_stationary.tex) では、二次項が偏微分で割って非零であることを使う。
[全ての固定した二次項での群](../../sections/reflection_pencil_stationary_fermat.tex) は、二次項が非零なら Fermat 三次と一交差項のときだけ $S_2\times S_4$、ほかは $S_8$ となる。
二次項が零なら Fermat 三次で独立な三つの符号変更、ほかは $W(D_4)$ である。

各臨界値の重複度は [制限が零になる根の階数](../../sections/reflection_pencil_stationary_loss.tex) であり、
[反転側から七点側に移れる条件と下界二の実現](../../sections/reflection_pencil_stationary_image.tex) が分かる。
二は残る長さを表す。同じ台への合流や自己同型による同一視は別に行う。

```sh
python3 computations/reflection_pencil_stationary.py
python3 -m unittest discover -s tests -p test_reflection_pencil_stationary.py
PYTHONPATH=computations python3 - <<'PY'
from reflection_pencil_stationary import roots, example
print(roots(), example()[1:])
PY
```

例は $xy+x^2y+y^3+xz^2$ である。Jacobi 環での乗法の特性多項式は $t^6(t^2-1/432)$ となる。
別に、変曲点を原点にして六点を同じ非零二捩れとしたとき、制限が零の三十二根は階数六で、残る四十根は同じ非零二捩れに制限される。

### 八つの臨界値からの復元

無限遠の楕円曲線を固定して、臨界値を平均零にし、共通の倍率を除くと
[重み付き射影空間の超曲面](../../sections/cubic_critical_values.tex) を得る。
値が相異なるところで順序と倍率を戻し、超曲面の枝を一つ取る。

1. 法線の八成分を係数にして、各値の微分の平方を足す。[Jacobi 環での積](../../sections/cubic_critical_values_metric.tex) から非退化性が分かる。
2. [倍率に適合する平坦な計量](../../sections/cubic_critical_values_flat.tex) を定数倍を除いて一意に取る。倍率を生成する場の共変微分から、一次項が変わる三方向を取り出す。
3. 八つの微分をその三方向に制限したものが、平行移動を除いた八停留点になる。各点の値と微分で [三次式を一意に補間](../../sections/cubic_critical_values_inverse.tex) する。
4. 一般点では一つの枝だけでよい。値が合流する場合を含めて [全ての非定数な鉛筆は超曲面の正規化](../../sections/cubic_critical_values_degree.tex) で分類する。圏を取り戻すには安定群で割った微分の指定も使う。

```sh
python3 computations/cubic_critical_values.py
python3 -m unittest discover -s tests -p test_cubic_critical_values.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_critical_values import marked, metric_and_points, matrix, hesse
print(marked()[1].T)
print(metric_and_points())
print(matrix(hesse(2, (2, 7, -5), (-1, 4, 3))))
PY
```

例では八点の二十係数に対する補間行列の階数は二十である。
Hesse 形の別の三例で平坦座標のヤコビ行列を用いた変換を確認する。
環の剰余の三次単項式は単項式順序と係数に依存するため、$xyz$ 自身の剰余を使ってその値が一になるように汎関数を取る。

### 八つの留数と種数三の三次微分

値が相異なるとき、各値の重みを停留点での Hessian 行列式の逆数に取る。
[中点での偏極](../../sections/cubic_critical_residue.tex) が、これらの重みと無限遠の Hesse パラメータの微分を結ぶ。
[値と留数からの復元](../../sections/cubic_critical_residue_universal.tex) には無限遠の楕円曲線を指定しなくてよい。
[超楕円曲線と三次微分](../../sections/cubic_critical_residue_hyperelliptic.tex) では八つの値に分岐し、無限遠の上の共役な二点で三次微分が消える。

```sh
python3 computations/cubic_critical_residue.py
python3 -m unittest discover -s tests -p test_cubic_critical_residue.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_critical_residue import sample, differential
print([(v, list(p), 1/h.det()) for v, p, h in sample()])
print(differential()[1].monic())
PY
```

例は $(x^3+y^3+z^3)/3+12yz-x-469y-1309z$ である。
八点が全て有理なので、Hesse パラメータを含む八方向の評価行列と留数の関係を有理数で確認できる。

### 三次微分から共役な二点の印を復元する

超楕円商で微分の六つの零点のうち一つが無限遠になる。
別の零点 $z$ を無限遠に取り直せるなら
[留数の微分関係が可積分](../../sections/cubic_critical_infinity.tex) になる。
実際には一般に [残る五つの全てで非可積分](../../sections/cubic_critical_infinity_five.tex) なので、
[超楕円曲線と反不変な三次微分の射影類だけで鉛筆が戻る](../../sections/cubic_critical_infinity_curve.tex)。
中央側で指定する正則微分は復元した楕円曲線の上で別途記録する。

```sh
python3 computations/cubic_critical_infinity.py
python3 -m unittest discover -s tests -p test_cubic_critical_infinity.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_critical_infinity import check, table
f, b = check()
print(f, f.gcd(b), table())
PY
```

有理数の五次剰余環で外積の係数が単元であることを検査する。
もう一つの検査は、991 で還元して五つの根ごとに直接計算した表との比較である。
零点 $z$ の速度も微分する。値の原点はこの検査では移動していない。

### 停留点の八点と射影直線

滑らかな判別四次を持つ二次式の網に対して、
[交代行列の核](../../sections/cubic_polar_net.tex) が非零なら
[ねじれ三次曲線](../../sections/cubic_polar_net_twisted.tex) が無限遠平面の候補を与える。
この曲線により、網とその変数はそれぞれ二元二次式、三次式に同定される。

[八個の添字の対称性](../../sections/cubic_polar_net_binary.tex) から得る二元八次式を $F$ とする。
射影直線上の一点を一次式 $b$ として、$A(bh)=F(h)$ を満たす二元九次式を双対空間で取る。
[鉛筆と圏への逆構成](../../sections/cubic_polar_net_inverse.tex) は $A(w^3)$ による。
無限遠は $F(b^2q^3)=0$ であり、正則微分はこの曲線上に指定する。
一般の八次式の零点から種数三の超楕円曲線を得るが、臨界値の配置から得る方法とは別である。

```sh
python3 computations/cubic_polar_net.py
python3 -m unittest discover -s tests -p test_cubic_polar_net.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_polar_net import F, Q, net, polar
print(net())
print(polar(F, Q))
PY
```

核の次元二を例で確認し、極大小行列式と偏微分を記号計算する。
判別四次、無限遠の三次、二元八次式には 101 を法に各射影チャートの特異点の不在を検査する。

### 同じ偶シータ標数を与える完全五辺形

[二元八次式の双対性](../../sections/cubic_luroth.tex) で基点自由な二元五次式の鉛筆を作り、射影直線から射影直線への五次被覆 $h$ を取る。
[同じファイバーに含まれる長さ二の因子の四次曲線](../../sections/cubic_luroth_trace.tex) が判別四次になる。
一つのファイバーで二点が分岐するか、四以上の分岐指数が現れると特異になる。
一つの三重分岐だけならその点で滑らかである。

- [十頂点の和から得る偶シータ標数](../../sections/cubic_luroth_pentalateral.tex) は、Cayley 八点の網から定まる標数と同じである。
- [四次曲線と偶シータ標数の組から五次被覆を復元](../../sections/cubic_luroth_theta.tex) できる。同じ標数を与える五辺形は全て同じ二次曲線に外接し、$h$ の不分岐ファイバーをちょうど一度ずつ使う。

```sh
python3 computations/cubic_luroth.py
python3 -m unittest discover -s tests -p test_cubic_luroth.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth import F, pencil, inverse, trace_example
print(inverse(*pencil(F)))
print(trace_example())
PY
```

五次式の鉛筆から戻る原始整数係数の八次式には全体の符号の自由度がある。例では網の行列式と五次被覆の二点の式の比は $1/119$ になる。
三重分岐、四重分岐、二つの二重分岐を持つファイバーも別に調べる。

### 同じ偶シータ標数を与える完全五辺形

[二元八次式の双対性](../../sections/cubic_luroth.tex) で基点自由な二元五次式の鉛筆を作り、射影直線から射影直線への五次被覆 $h$ を取る。
[同じファイバーに含まれる長さ二の因子の四次曲線](../../sections/cubic_luroth_trace.tex) が判別四次になる。
一つのファイバーで二点が分岐するか、四以上の分岐指数が現れると特異になる。
一つの三重分岐だけならその点で滑らかである。

- [十頂点の和から得る偶シータ標数](../../sections/cubic_luroth_pentalateral.tex) は、Cayley 八点の網から定まる標数と同じである。
- [四次曲線と偶シータ標数の組から五次被覆を復元](../../sections/cubic_luroth_theta.tex) できる。同じ標数を与える五辺形は全て同じ二次曲線に外接し、$h$ の不分岐ファイバーをちょうど一度ずつ使う。

```sh
python3 computations/cubic_luroth.py
python3 -m unittest discover -s tests -p test_cubic_luroth.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth import F, pencil, inverse, trace_example
print(inverse(*pencil(F)))
print(trace_example())
PY
```

例では網の行列式と五次被覆の二点の式の比は $1/119$ になる。
三重分岐、四重分岐、二つの二重分岐を持つファイバーも別に調べる。

### 七点側の因子と八つの射影同型

五次被覆 $h$ を、同じ二直線の間の射影同型 $m$ と比較する。
[一致する因子が二倍となる同型](../../sections/cubic_luroth_categories.tex) は八つであり、
その半分の三次因子は Cayley 八点と自然に対応する。
[七点側の圏は一つの同型、中央側の圏は八因子を避ける一点と正則微分](../../sections/cubic_luroth_categories_fibres.tex) を指定する。
被覆に自己同型があればこれによる同一視を行う。

[網の Grassmann 多様体では Plücker 束の二乗](../../sections/cubic_luroth_categories_divisor.tex) による切断である。
一点を指定した七点側は [有理な五次元の部分](../../sections/cubic_luroth_categories_rational.tex) になる。
一般の三次因子を $0,1,\infty$ に正規化すれば、アフィン五次元空間の有限商が得られる。

```sh
python3 computations/cubic_luroth_categories.py
python3 -m unittest discover -s tests -p test_cubic_luroth_categories.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_categories import normal, form
a, b = normal((1, 2, 3, 4, 5))
print(form(a), form(b))
PY
```

指定した三次因子の二倍が固定点因子になることと、Pfaffian の一次変化が消えないことを記号計算し、滑らかな例でも八点の条件を検査する。

### 古典的な次数五十四と標数を忘れたときの一意性

[三十六の対称表示](../../sections/cubic_luroth_degree.tex) について Pfaffian の二乗の積を取る。
[行列式の係数上の有限性](../../sections/cubic_luroth_degree_null.tex) を行列の最大階数から証明し、
[特異四次に入る部分の像](../../sections/cubic_luroth_degree_support.tex) が余分な因子を与えないことを示す。
[ノルムの次数](../../sections/cubic_luroth_degree_norm.tex) は 108 である。
一般の Lüroth 四次の完全五辺形の与える偶シータ標数の個数を $m$、超曲面の次数を $\delta$ とすれば $2m\delta=108$ となる。
[八点の全置換による決定](../../sections/cubic_luroth_degree_unique.tex) では $m$ は 1 または 36 に限るので、$m=1,\ \delta=54$ が従う。

```sh
python3 computations/cubic_luroth_degree.py
python3 -m unittest discover -s tests -p test_cubic_luroth_degree.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_degree import orbit
print(sorted(orbit(15)))
PY
```

十個の余因子と行列式の微分の階数を例で検査する。
Pfaffian は第一行の余因子展開で計算し、三十六通りの標数を保つ計算と、三十五個の四対四分割を動かす計算を区別する。

### 五次被覆の上の K3 曲面

五次被覆に対応する八次式 $F$ を固定する。$F(b^2q^3)=0$ は射影直線と射影平面の積の型 $(2,3)$ の曲面である。
[相対特異スキーム](../../sections/cubic_luroth_k3.tex) は八つの三次因子の非交和である。
[最小解消は K3 曲面](../../sections/cubic_luroth_k3_fibres.tex) で、点 $b$ での重複度の和 $n_b$ からファイバーの型 $I_{n_b}$ が分かる。
[一般には二十四個の節点ファイバー](../../sections/cubic_luroth_k3_general.tex) となる。
[二つの線束と接束](../../sections/cubic_luroth_k3_bundle.tex) により、中央側の正則微分まで含めた全パラメータが得られる。

```sh
python3 computations/cubic_luroth_k3.py
python3 -m unittest discover -s tests -p test_cubic_luroth_k3.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_k3 import nodes, surface
print(surface())
print(nodes())
PY
```

整数係数の例で、三つの微分への一次式の積九本と Jacobian 一本の行列式を 101 を法に補間する。
次数は二十四で、微分と共通根を持たない。六つのチャートでも全空間の滑らかさを確認する。

### 二つの線束からの逆構成

[Clebsch 四次の中間の対](../../sections/cubic_luroth_polar_k3.tex) と
[極三次式の一意性](../../sections/cubic_luroth_polar_k3_unique.tex) により、K3 曲面に二つの線束を与えれば五次被覆が戻る。
[中央と七点の圏への往復](../../sections/cubic_luroth_polar_k3_inverse.tex) では、前者に滑らかなファイバーと許される微分、後者に八つの三次因子の一つを指定する。
[二重平面の例外](../../sections/cubic_luroth_polar_k3_double.tex) は判別四次が滑らかでも起こり、五次被覆とある同型の一致因子が三倍となる。

```sh
python3 computations/cubic_luroth_polar_k3.py
python3 -m unittest discover -s tests -p test_cubic_luroth_polar_k3.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_polar_k3 import SPECIAL, clebsch, coincidence
print(clebsch(SPECIAL))
print(coincidence(SPECIAL, (0, 1, 0)).det())
PY
```

二つの整数例で中間の対がともに階数五である。極四次に特異点 $[st]$ を課した例で一致因子の三倍条件を有理数上で解く。
極と分岐の恒等式では八次式の係数も変数とする。

### 線束を忘れた曲面と五次被覆

[三重極の表示](../../sections/cubic_luroth_period.tex) を使い、
[周期と二階までの微分](../../sections/cubic_luroth_period_span.tex) が二十次元の直交補を張ることを検証する。
型 $(2,3)$ の全線型系に関する一般性を仮定せず、今回の五次元の族の中で
[非常に一般の曲面の Picard 群](../../sections/cubic_luroth_period_picard.tex) を決める。
Picard 数二なら、二つの種数一の鉛筆が対合で交換されるので
[抽象 K3 曲面から五次被覆が復元される](../../sections/cubic_luroth_period_recovery.tex)。
中央に付ける滑らかなファイバーと微分、七点に付ける一つの三次因子は残す。

```sh
python3 computations/cubic_luroth_period.py
python3 -m unittest discover -s tests -p test_cubic_luroth_period.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_period import rows, ranks
r, d = rows()
print(len(r), len(d), ranks())
PY
```

必要なのは $k=2$ の行列である。三百九十行の完全微分の階数は 120、二階微分の四十五行を加えれば 140 列を張る。
法 101 での全列階数は標数零での全列階数を保証する。$k=1,3$ は比較用である。
この一例の Picard 数そのものは主張しない。

### 指数三の鉛筆と捻った K3 曲面

[節点を越えて延びる主等質空間](../../sections/cubic_luroth_jacobian.tex) と
[指数三の条件](../../sections/cubic_luroth_jacobian_index.tex) によって、鉛筆に付随する Jacobian $J$ と三捩れ Brauer 類を得る。
[相対積分変換](../../sections/cubic_luroth_jacobian_kernel.tex) は、核を与える部分格子を整 Hodge 格子として同定する。
Picard 数二なら、[三を法とする平方](../../sections/cubic_luroth_jacobian_twist.tex) が一であることが次数三の平方二の束の存在条件である。
そこで[型 $(2,3)$ の埋込みと極の判定](../../sections/cubic_luroth_jacobian_polar.tex) を使って、中央と七点に対応する部分を取り出す。

```sh
python3 computations/cubic_luroth_jacobian.py
python3 -m unittest discover -s tests -p test_cubic_luroth_jacobian.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_jacobian import lattices, discriminant
for i in range(3):
    c, k, ns, ker = lattices(i)
    print(ns, ker, sorted(discriminant(ker).values()))
PY
```

双曲平面で三通りの平方を代表する持上げを取り、指数三の核と Néron–Severi 格子の判別形式の符号反転を確認する。
積分変換は二枚のパラメータ曲面の間のもの。中央側の微分を移す際には、反転は Brauer 類と微分を同時に負にする。

### 二十四点から八組を検出する

一般の五次被覆について、K3 曲面の二十四の特異値を底に残す。
[幾何的モノドロミー](../../sections/cubic_luroth_values.tex) は八組の置換と組内の独立な置換の全体である。
[九点の階数検査](../../sections/cubic_luroth_values_rank.tex) は順序も分割も指定しない二十四点から八組を検出する。
[五次被覆と圏への逆構成](../../sections/cubic_luroth_values_recovery.tex) により、同じ抽象 Jacobian 上で許される三捩れ類は、該当する Picard 数二の場合にただ一対になる。

```sh
python3 computations/cubic_luroth_values.py
python3 -m unittest discover -s tests -p test_cubic_luroth_values.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_values import critical, results, orbit
print(critical())
print([(a, r, orbit(a)) for a, r in results().items() if r < 9])
PY
```

整数例で、二十四次式は法 17 で既約となる。他の三つの法も使ってこの例の算術的な群を決める。
三つの三点集合を取る 366101120 通りを 78 軌道に分け、法 17 の拡大体上で各代表を検査する。
唯一の階数八の軌道は 56 通りで、他は全て階数九。標数零での階数は還元の階数以上となり、真の三組には上界八もある。

### 三つの超楕円曲線と判別四次

五次被覆から、双対な二元八次式の根、臨界点、分岐値のそれぞれを使って種数三の超楕円曲線を得る。
[三つの対応の次数](../../sections/cubic_luroth_octics.tex) は 1、14、8400 である。
[八点の置換](../../sections/cubic_luroth_octics_groups.tex) を分けると、臨界点と分岐値だけが連動する。
この二曲線の Jacobian の二捩れは自然に同型である。一方、
[三種の退化](../../sections/cubic_luroth_octics_isogeny.tex) によって、判別四次も含め
[四つの有理モノドロミーの独立性](../../sections/cubic_luroth_octics_product.tex) を得る。
[第一の曲線での圏の記述](../../sections/cubic_luroth_octics_marks.tex) では、商直線の四次微分を用いて中央側の微分を運ぶ。

```sh
python3 computations/cubic_luroth_octics.py
python3 -m unittest discover -s tests -p test_cubic_luroth_octics.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_octics import II, III, octics, connected
from sympy import factor
for f in (II, III):
    print([factor(p) for p in octics(f)[1:]])
print(connected(5, 8)//120)
PY
```

一般の分岐値を持つ被覆の個数は、標準生成系を固定して互換の積を数える。
四つの例で二元八次式の重複度を計算し、二を法とした対称行列の独立性を確かめる。
自己準同型環と曲線間の準同型に関する結論は非常に一般の点で用いる。

### 分岐ファイバーの残る三点と種数十一

[五次被覆の引戻し](../../sections/cubic_luroth_residual.tex) を正規化する。
分岐する各ファイバーの残る三点ずつが種数十一の超楕円曲線の分岐点を与え、種数三への射は不分岐である。
[三種類の退化](../../sections/cubic_luroth_residual_loops.tex) から
[各組内の置換の符号の積が正](../../sections/cubic_luroth_residual_group.tex) となることと群の尽性を得る。
[八次元の Prym](../../sections/cubic_luroth_residual_prym.tex) は、種数三の Jacobian と五捩れで貼り合わさる。

```sh
python3 computations/cubic_luroth_residual.py
python3 -m unittest discover -s tests -p test_cubic_luroth_residual.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_residual import residual
w, z = residual()
print(w.as_expr())
print(z.as_expr())
PY
```

五次式の比を微分した分子と、同じ値を取る条件との終結式を計算し、分子の平方を除く。
法 71 で残る二十四次式は既約である。組の交換と二組内の互換の対から生成される群の位数と、二捩れの交点形式を確認する。

### 種数十一の曲線の全ての正種数の商

[八つの平面の Lie 環](../../sections/cubic_luroth_prym.tex) を用いて、
[八次元 Prym のシンプレクティック群](../../sections/cubic_luroth_prym_monodromy.tex) を得る。
[種数十一の Jacobian の自己準同型環](../../sections/cubic_luroth_prym_ring.tex) は非常に一般の場合に、五を法として等しい二整数の環である。
[真の正種数の商](../../sections/cubic_luroth_prym_quotients.tex) は行先の同型を除いて一意であり、商を指定しなくても元の五次被覆が戻る。

```sh
python3 computations/cubic_luroth_prym.py
python3 -m unittest discover -s tests -p test_cubic_luroth_prym.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_prym import dimensions
print(dimensions(8))
PY
```

二を法として、二平面の交換と二つの互換の作用から恒等を引く。
四百二十個の行列は百三十五次元を張る。補助平面を別々に取った括弧積により残る一次元が得られる。
二を法とするのは、節点の局所モノドロミーから得る整な Lie 環の元に対してである。

### Prym の周期写像からの分岐値の読取り

[五次被覆の跡の対](../../sections/cubic_luroth_trace_form.tex) は、一般に
[滑らかな判別四次を持つ網](../../sections/cubic_luroth_trace_form_net.tex) を与える。
[Prym の周期写像の微分](../../sections/cubic_luroth_trace_form_period.tex) をこの対で書くと、
[階数三の八点](../../sections/cubic_luroth_trace_form_branch.tex) が分岐値の四次埋込みになる。
八点から三点を張る平面を中心として射影すれば、残る点の複比が分かる。

```sh
python3 computations/cubic_luroth_trace_form.py
python3 -m unittest discover -s tests -p test_cubic_luroth_trace_form.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_trace_form import A, B, quartic
print(A, B)
print(quartic())
PY
```

法 101 で商代数の乗法の跡から三行列を計算し、線型独立性、行列式の滑らかさと分岐値、微分の五方向の独立性を確認する。
同じ四次式の中で二次曲線に制限して得る八次式は、五次の鉛筆の判別式の定数倍になる。

### 偏極付き Prym の復元と同種性

[二分岐値の衝突](../../sections/cubic_luroth_prym_torelli.tex) では、Prym の局所モノドロミーの対数の階数が二つの互換の一致を検出する。
[どの二被覆も一つの円板で分離できる](../../sections/cubic_luroth_prym_torelli_braid.tex)。
そのため [Prym 写像は像に双有理](../../sections/cubic_luroth_prym_torelli_hodge.tex) となり、非常に一般の点では同種性まで許しても五次被覆が戻る。
[圏への対応](../../sections/cubic_luroth_prym_torelli_inverse.tex) には被覆から復元された印の選択を残す。

```sh
python3 computations/cubic_luroth_prym_torelli.py
python3 -m unittest discover -s tests -p test_cubic_luroth_prym_torelli.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_prym_torelli import graph, components
from collections import Counter
print(Counter(components(t, 0) for t in graph()[0]))
PY
```

検算では星形の互換の列から出発し、組紐群を作用させて同時共役を除いた 8400 個の頂点を得る。
隣り合う全ての分岐値の対の階数を読み、その後に七つの生成元による移動先の分類を加えていく。
分類数は 30、237、1582、5387、8092、8386、8400 となる。
本証明では円板を構成する木の議論を使うため、この数え上げの完了には依存しない。

### 種数十一の分岐点から直接戻る開条件

[二つの四次式の共通根](../../sections/cubic_luroth_resolvent.tex) から、分岐点の三点ずつを同じ鉛筆のファイバーに補う。
[二種類の階数条件](../../sections/cubic_luroth_resolvent_general.tex) は開で、一般の五次被覆で成り立つ。
[次数五の種数三への射の一意性](../../sections/cubic_luroth_resolvent_quotient.tex) は、この開条件を満たす曲線なら個別に使える。
相手が超楕円であることや商直線間の射が単純分岐であることは、別の候補を排除するときに仮定しない。

```sh
python3 computations/cubic_luroth_resolvent.py
python3 -m unittest discover -s tests -p test_cubic_luroth_resolvent.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_resolvent import cases
print(len(cases(3)), len(cases(5)))
PY
```

法 71 の二十四次拡大で、三点集合の 78 軌道と五点集合の 880 軌道を一代表ずつ調べる。
幾何的モノドロミーの各軌道に対応する被覆の既約性を使う。これは還元に使った一つの整数例の全選択での階数の主張までは含まない。

### 正二十面体の射影モノドロミーと最大部分直線束

[五文字の作用からの二つの束](../../sections/cubic_luroth_icosahedral.tex) は超楕円対合で交換される。
[射影表現からの逆構成](../../sections/cubic_luroth_icosahedral_inverse.tex) により、種数三の超楕円曲線上の行列式自明な階数二安定束を、
射影表現の核が対合で保たれ、交代群に外部自己同型を誘導する条件の下で使える。
二捩れ線束を掛ける操作と曲線同型を許す。
[最大次数の部分直線束](../../sections/cubic_luroth_icosahedral_lines.tex) は跡の網の基点であり、
[別の平面七点型の圏](../../sections/cubic_luroth_icosahedral_categories.tex) を与える。

```sh
python3 computations/cubic_luroth_icosahedral.py
python3 -m unittest discover -s tests -p test_cubic_luroth_icosahedral.py
PYTHONPATH=computations python3 - <<'PY'
from cubic_luroth_icosahedral import klein, fixed
print(sorted(fixed(k) for k in klein()))
PY
```

五つの Sylow 部分群への共役作用、二つの五巡回の共役類、持上げの符号から得る六十四の指標と、跡の網での交代行列の非退化性を確認する。
網の相違は偶シータ標数を含めたものである。

### 七点の網と超楕円曲線上の安定束

種数三の超楕円曲線と、対合の引戻しと同型でない行列式自明な階数二安定束を取る。
[二因子を交換する対合の不変直像](../../sections/plane_cayley_spin.tex) が三つの独立な二次式を与える範囲を用いる。
[八つの分岐点で直交束を修正](../../sections/plane_cayley_spin_modify.tex) して、
[二つの線織から安定束を復元](../../sections/plane_cayley_spin_inverse.tex) できる。
判別四次は被約なら特異でも可約でもよい。
[印となる部分直線束と長さ八のスキーム](../../sections/plane_cayley_spin_mark.tex) によって、
横断二次曲線を一つ付けた七点の圏と往復する。

```sh
python3 computations/plane_cayley_spin.py
python3 -m unittest discover -s tests -p test_plane_cayley_spin.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_spin import NODE, LINES, modification
print(NODE.det().expand())
print(LINES.det().expand())
print(modification())
PY
```

分岐点で正負の二つの枠を対にして不変直像の修正を確かめる。
一節点の判別四次と四直線からなる判別四次で、法 101 の横断性を確認する。
一節点の例は根基で三つの微分の階数が二となり、残る六点が単純である。

### 七点の圏から選ぶ二次曲線

[四次式の中間カタレクティカントから五次の共変式を作る](../../sections/plane_cayley_conic.tex)。
[横断する開集合](../../sections/plane_cayley_conic_transverse.tex) で、
七点の圏は [超楕円曲線上の線織面と自己交叉二の切断](../../sections/plane_cayley_conic_intrinsic.tex) に対応する。
この組の同型には底の同型も含める。自己交叉二の切断の法束は非零切断を持たない。

```sh
python3 computations/plane_cayley_conic.py
python3 -m unittest discover -s tests -p test_plane_cayley_conic.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_conic import NODE, LINES, quartic, covariant
for g in (quartic(), NODE.det().expand(), LINES.det().expand()):
    print(covariant(g))
PY
```

法 101 で中間行列と二次曲線の行列式は順に `(92,91)`, `(5,31)`, `(5,55)` となる。
三つのアフィンチャートで二式と勾配の小行列式の共通零点がないことを調べる。
基底変換と階数五での双対性も別に確認する。

### 超楕円的な平面六次の導手

[型 (4,2) の曲線](../../sections/plane_cayley_sextic.tex) の二根の順序を忘れると
[共役点を結ぶ直線が一点に集まらない平面六次](../../sections/plane_cayley_sextic_lines.tex) が得られる。
[正規化の導手の長さは七](../../sections/plane_cayley_sextic_conductor.tex) で、
[局所長と根の一致](../../sections/plane_cayley_sextic_contact.tex) により枝と特異点の型が決まる。

```sh
python3 computations/plane_cayley_sextic.py
python3 -m unittest discover -s tests -p test_plane_cayley_sextic.py
PYTHONPATH=computations python3 - <<'PY'
import sympy as sp
from plane_cayley_sextic import EXAMPLE, MONOMIALS, incidence, branch, conductor
F = EXAMPLE*sp.Matrix(MONOMIALS)
print(incidence(F))
print(branch(F))
print(conductor(F))
PY
```

順序付きの二根で評価する線型写像は階数十五で、核は一次式と恒等写像の積である。
四変数の二次式の二階微分行列式を二次方程式の判別式と照合する。
例では法 101 で分岐が八つ、導手は相異なる七点で、一点だけが対角線の像にある。

### 射影中心としての拡大類

[次数二の法束と二つの鉛筆](../../sections/plane_cayley_projection.tex) による次数六の埋込みを取る。
[拡大の境界写像](../../sections/plane_cayley_projection_boundary.tex) で二つの鉛筆を同定し、
[拡大類そのものを中心に射影](../../sections/plane_cayley_projection_centre.tex) する。
[割線のスキーム](../../sections/plane_cayley_projection_secants.tex) により残りの七本の部分直線束が得られる。

```sh
python3 computations/plane_cayley_projection.py
python3 -m unittest discover -s tests -p test_plane_cayley_projection.py
PYTHONPATH=computations python3 - <<'PY'
import sympy as sp
from plane_cayley_projection import secant, centre
print(secant())
print(centre(sp.Matrix(2, 2, sp.symbols('s0:4'))))
PY
```

二つの鉛筆の同定後の中心は交代行列であり、二根を交換した割線に乗る。
一尖点の例で、型 (4,2) の曲線と交換した像との交叉から対角成分を除く計算を行う。
法 101 のアフィン部分の残りの長さは十四、対角線で切ると一となる。

### 七点を五尖点と二節点にする二十一通りの射影

[五尖点の上限](../../sections/plane_cayley_cusps.tex) と
[対角線と交わる六点での表示](../../sections/plane_cayley_cusps_normal.tex) を用いる。
[横断性の例](../../sections/plane_cayley_cusps_open.tex) から
[一般の七点の圏ごとに二十一通りの六次](../../sections/plane_cayley_cusps_choices.tex) を得る。

```sh
python3 computations/plane_cayley_cusps.py
python3 -m unittest discover -s tests -p test_plane_cayley_cusps.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_cusps import model, octic, QUINTIC, CUBIC, recover
d = model(QUINTIC, CUBIC)
print(d, octic(QUINTIC, CUBIC))
print(recover(d))
PY
```

法 101 で分岐八次式の判別式が 38、導手の消去七次式の判別式が 83 となる。
対角線の像で切ると指定した五点だけが残る。一般係数でも判別式の公式を確認する。

### 七点と種数二の余接束

[六つの二重極に付随する二次微分](../../sections/plane_cayley_genus_two.tex) を引くと
[種数二の曲線上の正則二次微分](../../sections/plane_cayley_genus_two_inverse.tex) が残る。
一つの Weierstrass 点を付けると五尖点の六次曲線が戻る。
[圏と余接束の間の次数は二十一と六](../../sections/plane_cayley_genus_two_incidence.tex) で、
[種数三の一形式の十二の単純極](../../sections/plane_cayley_genus_two_period.tex) による復元もできる。

```sh
python3 computations/plane_cayley_genus_two.py
python3 -m unittest discover -s tests -p test_plane_cayley_genus_two.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_genus_two import all_six, cotangent
for p, a, b in all_six():
    print(p, cotangent(p, a))
PY
```

二次微分の分子の変換則を照合し、六点全てを順に無限遠に移して八次式を復元する。
分子を五次式で割った余りと無限遠での最高次係数から極の係数も確かめる。

### 六本の双接線とCremona変換

[二節点を結ぶ直線の固有変換](../../sections/plane_cayley_six.tex) が
反標準二重平面上の種数三の曲線に接する。
[二節点と一尖点での二次変換](../../sections/plane_cayley_six_change.tex) は、種数二の余接ベクトルを保ち印を替える。
[三十五の隣接圏](../../sections/plane_cayley_six_neighbors.tex) と
[四組からの復元](../../sections/plane_cayley_six_recovery.tex) を得る。

```sh
python3 computations/plane_cayley_six.py
python3 -m unittest discover -s tests -p test_plane_cayley_six.py
PYTHONPATH=computations python3 - <<'PY'
from collections import Counter
from plane_cayley_six import incidence, graph
p, w = incidence()
print(Counter(map(len, w.values())))
print(Counter(map(len, graph().values())))
PY
```

次数二の del Pezzo 曲面の格子上で七本組を二次変換し、Geiser対合を除く。
288 頂点、1008 個の六本組、各頂点で 35 近傍と共有数三を確認する。

### 二次曲面の六点と種数二の余接束

[二つの鉛筆から二次曲面の六点へ移し](../../sections/plane_cayley_quadric.tex)、
[横断性を外して六つの極を保つ](../../sections/plane_cayley_quadric_poles.tex)。
[滑らかな判別四次全体での逆構成](../../sections/plane_cayley_quadric_open.tex) により
[二組の六点付き直線との双有理対応](../../sections/plane_cayley_quadric_tangent.tex) が得られる。

```sh
python3 computations/plane_cayley_quadric.py
python3 -m unittest discover -s tests -p test_plane_cayley_quadric.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_quadric import A, BRANCH, QUINTIC, determinant
print(A)
print(BRANCH.factor())
print(determinant(QUINTIC, A))
PY
```

八次式の根が一組衝突する例で残りの六次式の値と判別式は法 101 で 57, 100 になる。
六つの印を選び直し、どの四次も滑らかでその二次曲線への制限が所定の八次式になることを調べる。

### 三組の六点と Segre 三次上の割線

[十五個の行列式積による三次超曲面](../../sections/plane_cayley_segre.tex) を用いる。
[第六点の積の公式](../../sections/plane_cayley_segre_sixth.tex) により、
[二つの線織の六点組を結ぶ割線の第三交点](../../sections/plane_cayley_segre_line.tex) が種数二の分岐六点を与える。
[固定した曲線の二次微分と割線の方向](../../sections/plane_cayley_segre_direction.tex) が双有理に対応する。

```sh
python3 computations/plane_cayley_segre.py
python3 -m unittest discover -s tests -p test_plane_cayley_segre.py
PYTHONPATH=computations python3 - <<'PY'
import sympy as sp
from plane_cayley_segre import segre, G
x, y, z = sp.symbols('x y z')
print(segre([(1,0), (0,1), (1,1), (1,x), (1,y), (1,z)]).applyfunc(sp.expand))
print(G)
PY
```

一般の五根と二つの母数で十五本の一次関係を照合する。
数値例では割線への三次式の制限を因数分解し、第三交点の位置を確かめる。

### 割線の方向と正則二次微分のアフィン同型

[極形式と二階微分の行列式](../../sections/plane_cayley_polar.tex) により、
[接超平面外の方向を余接空間に移す](../../sections/plane_cayley_polar_affine.tex)。
[一つの節点からの補間](../../sections/plane_cayley_polar_interpolation.tex) で
[正則二次微分と規格化した対数微分の四倍を同定](../../sections/plane_cayley_polar_differential.tex) する。

```sh
python3 computations/plane_cayley_polar.py
python3 -m unittest discover -s tests -p test_plane_cayley_polar.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_polar import sample
print([4*i % 101 for i in sample(65, 19, 77, 69)])
print([4*i % 101 for i in sample(77, 69, 65, 19)])
PY
```

三点を規格化して二つの行列式恒等式を一般係数で調べる。
補間の式を照合し、法 101 の五尖点の例で両線織から同じ五係数を回収する。

### 三交点の対称性と標準二形式

[三交点の任意の二つから二次曲面上の六点を得る](../../sections/plane_cayley_triple.tex)。
[十五平面と二次方程式による開条件](../../sections/plane_cayley_triple_open.tex) で、
[三つの余接束の標準二形式の和が零](../../sections/plane_cayley_triple_forms.tex) となり、
[各六点組を固定する三次元の族は全てラグランジュ](../../sections/plane_cayley_triple_leaves.tex) となる。

```sh
python3 computations/plane_cayley_triple.py
python3 -m unittest discover -s tests -p test_plane_cayley_triple.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_triple import triple, form
x, y, z = triple()
print(z[0])
print(form(x,y)+form(y,z)+form(z,x))
PY
```

二つの数値例で六変数全ての微分を取り、三つの交代行列が階数六で和が零になることを確かめる。
第三交点の計算で割線が三次に含まれる例と、第三交点が六点相異なる開集合を外れる例も検査する。

### 七点の圏の余接空間と十六節点

[Segre 三次の十節点の像](../../sections/plane_cayley_sixteen.tex) と
[分岐六点を一つずつ動かす六方向](../../sections/plane_cayley_sixteen_infinity.tex) が
割線の判別四次の十六節点となる。
[十六平面の接触と節点からの射影](../../sections/plane_cayley_sixteen_planes.tex) で
[次数一の Picard 多様体の Kummer 四次](../../sections/plane_cayley_sixteen_cover.tex) を復元する。

```sh
python3 computations/plane_cayley_sixteen.py
python3 -m unittest discover -s tests -p test_plane_cayley_sixteen.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_sixteen import projected_nodes, linear
for index, p in projected_nodes():
    print(sorted(index), list(p), linear(p))
PY
```

六点を 0, ∞, 1, 2, 3, 5 とし、六方向と十節点の像で四次の勾配と二階微分の階数を計算する。
十六節点と十六平面の入射を座標で調べ、各平面に六点、各二平面に共通の二点があることを確かめる。

### ねじれ三次上の六点と Kummer 四次の対称行列

[射影三空間での Gale 変換](../../sections/plane_cayley_twisted.tex) により、
[ねじれ三次上の六点が Segre 三次での第三交点](../../sections/plane_cayley_twisted_gale.tex) になる。
[二次曲面の式](../../sections/plane_cayley_twisted_formula.tex) を偏極と正則二次微分で書くと、
[Kummer 四次は四次対称行列の行列式](../../sections/plane_cayley_twisted_rank.tex) となる。

```sh
python3 computations/plane_cayley_twisted.py
python3 -m unittest discover -s tests -p test_plane_cayley_twisted.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_twisted import matrix, QUINTIC, CUBIC, cotangent
print(matrix(QUINTIC, cotangent(QUINTIC, CUBIC)))
PY
```

六点 0, 1, 2, 3, 4, ∞ に対して方向の四変数を全て残し、
極形式の対数微分、対称行列の行列式、三次からの射影の判別式を照合する。
一般の二元六次式でねじれ三次への制限も確認する。

### 平面四次の二捩れ、七元の集合と非退化平面

[六十三の根の対](../../sections/plane_cayley_symplectic.tex) から
[滑らかな判別四次を持つ七点の無標識圏](../../sections/plane_cayley_symplectic_seven.tex) と
[種数二曲線の余接束の開集合](../../sections/plane_cayley_symplectic_pair.tex) を
それぞれ対がすべて一の七元と二元で記述する。
[第三の六特異値](../../sections/plane_cayley_symplectic_third.tex) が
Segre 三次の第三交点を与える。

```sh
python3 computations/plane_cayley_symplectic.py
python3 -m unittest discover -s tests -p test_plane_cayley_symplectic.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_symplectic import septads, pairing
a = next(septads())
print(a, [[pairing(x, y) for x in a] for y in a])
PY
```

六次元のシンプレクティック空間の七元集合を全て取り、二元集合との包含を調べる。
二つの六点組の例では線織を入れ替えて双方の鉛筆の特異値を比較する。

### 平面四次の不分岐二重被覆の Prym 多様体

[接触二次曲線の行列式](../../sections/plane_cayley_prym.tex) の
六零点からなる二重被覆を [二次錐の線織](../../sections/plane_cayley_prym_ruling.tex) で
ノルムのファイバー内に写す。
[シータ因子の二重の零点](../../sections/plane_cayley_prym_theta.tex) と交点数から
[主偏極付きの同型](../../sections/plane_cayley_prym_jacobian.tex) を得る。

```sh
python3 computations/plane_cayley_prym.py
python3 -m unittest discover -s tests -p test_plane_cayley_prym.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_prym import model, smooth, A, B, C
print(smooth(model(a=C, b=B, c=A)[0]))
PY
```

対角行列の例で平面四次の滑らかさを有理数上の微分イデアルで調べる。
行列式の六単根と階数の低下、二次曲面での線織交換を確認する。
偏極の半分の整数性と制限の重複度は原稿で証明する。

### 一節点四次の六対の成分

[種数二曲線と節点の二分枝](../../sections/plane_node_ruling.tex)、
[二つの線織面](../../sections/plane_node_ruling_parity.tex)、
[三十二本の切断](../../sections/plane_node_ruling_sections.tex) を参照。

```sh
python3 computations/plane_node_ruling.py
python3 -m unittest discover -s tests -p test_plane_node_ruling.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_ruling import section, product
print(product(section(3), section(5)))
PY
```

一つの負切断のある表示を原点にする。各ファイバーの選択の変更を六桁の二進数で表す。
負切断のある表示は変更が偶数のものに対応する。吹上げの交点格子で全組を検算する。

### 一節点四次の二種類の印

[三つのファイバー](../../sections/plane_node_markings.tex)、
[六つの成分と一つの指定](../../sections/plane_node_markings_double.tex)、
[もう一方の鉛筆](../../sections/plane_node_markings_pencils.tex) を参照。

```sh
python3 computations/plane_node_markings.py
python3 -m unittest discover -s tests -p test_plane_node_markings.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_markings import cliques, pencils
print(list(cliques(7, 0, 4)), pencils(7, 0))
PY
```

各型の印から得る切断の組を、六対における選択が二箇所ずつ異なる全ての組と比較する。
同時反転を除いた八十組と九十六組、もう一方の射影との対応を検算する。

### 対合付き射影直線から作る一節点四次

[商写像のグラフと四次式](../../sections/plane_node_involution.tex) と
[圏との全単射](../../sections/plane_node_involution_inverse.tex) を参照。

```sh
python3 computations/plane_node_involution.py
python3 -m unittest discover -s tests -p test_plane_node_involution.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_involution import branch, a, b
import sympy as sp
print(branch(sp.prod(a-i*b for i in range(1, 7))))
PY
```

任意の二元六次式から四次式を得る。一般係数で判別式と対合による積の等式を確認する。
固定点を二つとも選ぶ例と、一軌道を二度使うため許容されない例を比較する。

### 一節点の二種類の印の共通のモノドロミー

[二つの有理商](../../sections/plane_node_moduli.tex)、
[共通のGalois閉包](../../sections/plane_node_moduli_group.tex)、
[組にした五成分](../../sections/plane_node_moduli_incidence.tex) を参照。

```sh
python3 computations/plane_node_moduli.py
python3 -m unittest discover -s tests -p test_plane_node_moduli.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_moduli import orbits
a, b, c = orbits()
print([(n//a, n//b) for n in c])
PY
```

基本対称式で表した残りの対合が五座標のうち三座標の符号を変えることを検算する。
六文字の隣接互換と一対の符号交換で二種類の印の積に作用させ、全軌道を数える。

### 一節点の七つのシータ曲線の安定極限

[七点を射影する六方向](../../sections/plane_node_prym.tex)、
[階数一の拡大とアフィン四点](../../sections/plane_node_prym_recovery.tex)、
[滑らかな曲線と対合](../../sections/plane_node_prym_choices.tex) を参照。

```sh
python3 computations/plane_node_prym.py
python3 -m unittest discover -s tests -p test_plane_node_prym.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_prym import double, tangent, profile
print(profile(double, tangent))
PY
```

共線三点を持つ七点と、指定された接線を持つ長さ二の点を含む例で、
長さ六の全ての二次曲線条件と射影の重複を計算する。
長さ二の台と他の一点を結ぶ直線へ接線を変更したときの差も比べる。

### 共線三点と三つの階数一の極限Prym

[射影平面での整列](../../sections/plane_node_affine.tex)、
[特殊値を含む全逆像](../../sections/plane_node_affine_inverse.tex)、
[一般の一意性と二つの圏を持つ例](../../sections/plane_node_affine_generic.tex) を参照。

```sh
python3 computations/plane_node_affine.py
python3 -m unittest discover -s tests -p test_plane_node_affine.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_affine import cases, solutions
for row in sorted(solutions(*cases()[1])):
    print(row)
PY
```

各アフィン四点を整数の原始な四つ組に正規化する。
最初の組を固定して残りの二組を並べ替え、共線条件と二次曲線の除外を検査する。
一斉置換と三方向の交換を除いて逆像を列挙する。

### 三つの階数一の極限Prymの像の正規化

[四基点の鉛筆](../../sections/plane_node_image.tex)、
[共線条件の像の正規化](../../sections/plane_node_image_normal.tex) と
[二つの許容な枝の横断](../../sections/plane_node_image_local.tex) を参照。

```sh
python3 computations/plane_node_image.py
python3 -m unittest discover -s tests -p test_plane_node_image.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_image import cases, incidence
print(incidence(*cases()[1]))
PY
```

複比の鉛筆の基点と特異値を検算する。
アフィン四点の相対置換の全てで共線条件を調べ、二枝の例の余法線を比較する。

### 三つの半アーベル曲面の積の同種類

[局所双正則写像の射影性](../../sections/plane_node_isogeny.tex)、
[同種対応と四基点](../../sections/plane_node_isogeny_single.tex)、
[積の同種類からの復元](../../sections/plane_node_isogeny_product.tex) を参照。

```sh
python3 computations/plane_node_isogeny.py
python3 -m unittest discover -s tests -p test_plane_node_isogeny.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_isogeny import mixed
print(mixed())
PY
```

直線の像の速度と加速度の比例式を係数比較し、混合偏微分から
射影変換の分母を与える一次式の可積分条件を確認する。
積と同種対応の議論は本文の証明を使う。

### 長さ二の点と五点を通る二次曲線

[対合と指定した接線](../../sections/plane_node_conic.tex)、
[階数一の五群](../../sections/plane_node_conic_prym.tex)、
[三次曲面の直線の十方向](../../sections/plane_node_conic_identity.tex) を参照。

```sh
python3 computations/plane_node_conic.py
python3 -m unittest discover -s tests -p test_plane_node_conic.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_conic import matrix
print(matrix([0, 2, 3, 4, 5])[0])
PY
```

五点のうち四点と射影中心を通る二次曲線の接線を求める。
五つの方向と五つの接線が同じ対合で交換されることを検算する。

### 逆向きの二重被覆と次数四の力学系

[五点で決まる逆向きの写像](../../sections/plane_node_dynamics.tex)、
[力学系から圏に戻る](../../sections/plane_node_dynamics_category.tex) と
[二重被覆の順序の交換](../../sections/plane_node_dynamics_switch.tex) を参照。

```sh
python3 computations/plane_node_dynamics.py
python3 -m unittest discover -s tests -p test_plane_node_dynamics.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_dynamics import a, b, return_map
print(return_map(a*b*(a-b)*(a-2*b)*(a-4*b)))
PY
```

最初の対合を符号変更に取る。五点を切る二元五次式を
`a D(a²,b²) - b N(a²,b²)` と分け、`[N:D]` を得る。
二つの固定点因子の関係と、順序を交換したときの乗数の一致を確認する。

### 二直線を持つ三次曲面と力学系

[二つの接平面写像](../../sections/plane_node_cubic.tex)、
[三次曲面からの逆構成](../../sections/plane_node_cubic_category.tex)、
[零の乗数とEckardt点](../../sections/plane_node_cubic_eckardt.tex) を参照。

```sh
python3 computations/plane_node_cubic.py
python3 -m unittest discover -s tests -p test_plane_node_cubic.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_cubic import smooth, singular
print(smooth(), singular())
PY
```

二つの二乗写像を使い三次式を作る。四枚のチャートで滑らかさを検査し、
接平面切断が三直線になる点と、固定点が重なる別の例の特異点を確認する。

### 乗数から作る二次曲面

[五点の積の式](../../sections/plane_node_weights.tex)、
[同じ二次曲面と逆数](../../sections/plane_node_weights_quadric.tex)、
[余分な交点を除く条件](../../sections/plane_node_weights_boundary.tex) を参照。

```sh
python3 computations/plane_node_weights.py
python3 -m unittest discover -s tests -p test_plane_node_weights.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_weights import indices
print(indices([1, 3, 7, 13, 19]))
PY
```

各乗数を一から引いた値の逆数を求める。係数比較の四本の式が、
射影点とその座標ごとの逆数が同じ二次曲面上にある条件になることを検算する。

### 五つの乗数の上の十二組と六組

[長さ二十四の交叉](../../sections/plane_node_degree.tex)、
[順序と交換](../../sections/plane_node_degree_six.tex)、
[許される点の十二本の直線](../../sections/plane_node_degree_directions.tex) を参照。

```sh
python3 computations/plane_node_degree.py
python3 -m unittest discover -s tests -p test_plane_node_degree.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_degree import check_weights
print(check_weights())
PY
```

交点数を取り、標数1009の一例で二十四点を直接点検する。
第五座標を一とし、第一座標のモニックな二十四次式と残る三座標の補間式を
定数項からの順で格納した。全根で五つの重みを再計算する。
一般の個数の証明は本文の完全交叉と部分分数展開による。

### 周期二の乗数の二乗和で六つを分離

[二次の合成から戻す方法](../../sections/plane_node_spectrum.tex)、
[六つの値の計算](../../sections/plane_node_spectrum_certificate.tex)、
[復元と順序の不定性](../../sections/plane_node_spectrum_inverse.tex) を参照。

```sh
python3 computations/plane_node_spectrum.py
python3 -m unittest discover -s tests -p test_plane_node_spectrum.py
PYTHONPATH=computations python3 - <<'PY'
from flint import nmod_poly
from plane_node_spectrum import P, separate
print(nmod_poly(separate()[1], P).factor())
PY
```

前の二十四点で重みの微分を計算し、合成写像の固定点環で一乗と二乗の跡を取る。
二乗の跡は各四回ずつ六つの値を取り、その多項式の因数次数は 1, 1, 4。
六値の分離を標数零へ移すには本文のエタール性を使う。

### 全反復の乗数の和と二直線上の分岐四点

[大域ベクトル場への作用の跡](../../sections/plane_node_trace.tex)、
[反復の公式](../../sections/plane_node_trace_iterate.tex)、
[二つの複比の積](../../sections/plane_node_trace_branch.tex) を参照。

```sh
python3 computations/plane_node_trace.py
python3 -m unittest discover -s tests -p test_plane_node_trace.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_trace import index_trace, P
print([(index_trace()**n-4**n) % P for n in range(1, 4)])
PY
```

二十四点のそれぞれで三回目の反復まで固定点の乗数の和を計算し、
微分の分子とファイバーの判別式から二組の複比も求める。
全反復の公式は本文で留数を使って証明した。最小周期だけの和とは区別する。

### 一本の直線に付随する楕円曲線

[二同種の構成](../../sections/plane_node_elliptic.tex)、
[十二組の微分の比較](../../sections/plane_node_elliptic_independence.tex)、
[楕円曲線の同種類からの復元](../../sections/plane_node_elliptic_inverse.tex) を参照。

```sh
python3 computations/plane_node_elliptic.py
python3 -m unittest discover -s tests -p test_plane_node_elliptic.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_elliptic import verify
print(verify()[1])
PY
```

分岐点を与える二次式を五点の座標で微分し、重みについての偏微分に変換する。
標数1009の同じ重みの上の十二組で六十六対の微分の外積を調べる。
一般の乗数では楕円曲線の同型類、非常に一般の乗数では同種類で一組に決まる。

### 二直線の順序と横断線の偶奇

[積の平方根の定義](../../sections/plane_node_sign.tex) と
[番号を忘れた交代式](../../sections/plane_node_sign_order.tex) を参照。

```sh
python3 computations/plane_node_sign.py
python3 -m unittest discover -s tests -p test_plane_node_sign.py
PYTHONPATH=computations python3 - <<'PY'
from math import prod
from plane_node_degree import WEIGHTS, P
print(prod(WEIGHTS) % P, 121**2 % P)
PY
```

横断線の一互換または二直線の交換で符号が変わり、座標の逆数では変わらない。
標数1009の二十四点で両符号を点検し、終結式の係数を恒等式として検算する。

### 乗数を動かしたときの六組と十二組

[三つの特殊化](../../sections/plane_node_monodromy.tex)、
[六次対称群](../../sections/plane_node_monodromy_group.tex)、
[一斉に変わる順序](../../sections/plane_node_monodromy_order.tex) を参照。

```sh
python3 computations/plane_node_monodromy.py
python3 -m unittest discover -s tests -p test_plane_node_monodromy.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_monodromy import SAMPLES, check
print([check(*s)[1:] for s in SAMPLES])
PY
```

各行で二十四点とヤコビアンを確認し、二つの複比の和の六次式を作る。
同じ標数で判別式の平方剰余記号と重みの積の記号を別々に変える。
幾何的モノドロミーへの移行は本文の推移性、正規部分群と平方類の議論を使う。

### 長さ二の型で階数一と滑らかな極限Prymを一つずつ固定

[全単射の許容条件](../../sections/plane_node_mixed.tex)、
[一般の七百二十組](../../sections/plane_node_mixed_cover.tex)、
[残る楕円曲線の比較](../../sections/plane_node_mixed_sample.tex) を参照。

```sh
python3 computations/plane_node_mixed.py
python3 -m unittest discover -s tests -p test_plane_node_mixed.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_mixed import solutions
print(next(solutions()))
PY
```

順列ごとに二次式の対を二度求め、商写像、被覆対合と禁止方向を検査する。
指定した有理配置では七百二十通り全てが許容される。
各組で残る四つのアーベル商の楕円曲線の j 不変量を既約分数で比較する。

### 二つの四点を結ぶ直線と三つ目のアーベル商

[直線の鉛筆](../../sections/plane_node_pencil.tex)、
[二次 Cremona 変換と独立性](../../sections/plane_node_pencil_separation.tex)、
[一つの楕円曲線で復元](../../sections/plane_node_pencil_inverse.tex) を参照。

```sh
python3 computations/plane_node_pencil.py
python3 -m unittest discover -s tests -p test_plane_node_pencil.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_pencil import plane, pencil_j, FRAME
print(pencil_j(plane((0,2,7,11)), FRAME[:3]+[plane((0,4,49,121))]))
PY
```

前の有理数配置で四直線から求める楕円曲線と補間で求める楕円曲線の
j 不変量を全て比較する。関数の独立性は本文で各鉛筆の一般の直線を使って示す。

### 一分岐点の移動を保つ同種対応

[階数一の二次曲線と忘却射](../../sections/plane_node_vertical.tex)、
[縦方向を保つ同種対応の剛性](../../sections/plane_node_vertical_rigidity.tex) を参照。

```sh
python3 computations/plane_node_vertical.py
python3 -m unittest discover -s tests -p test_plane_node_vertical.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_vertical import matrices
a, b = matrices([0, 1, 4, 7, 10, 12])
print(a*b)
PY
```

分岐点での留数対と忘却射の微分を点検し、縦方向での接線を記号計算する。
同種対応への結論には本文の平坦接続と衝突時のモノドロミーを使う。

### 一節点の極限Prymの積の同種類

[鉛筆からの縦方向の検出](../../sections/plane_node_product.tex)、
[五次元の積による復元](../../sections/plane_node_product_torelli.tex)、
[七つの極限Prymの積](../../sections/plane_node_product_all.tex) を参照。

```sh
python3 computations/plane_node_product.py
python3 -m unittest discover -s tests -p test_plane_node_product.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_product import constraints
print(constraints()[0].nullspace())
PY
```

二つの一般の中心からの射影の微分について、共通の核が第六点の移動だけになることを点検する。
同種対応の剛性と非捩れの拡大類を合わせるのは本文の証明による。
長さ二の型ではトーラス階数一の群、滑らかな曲面、別の群の楕円商の積で十分。
七つの積の同種類は一節点の両方の型で非常に一般の圏を識別する。

### 五つの拡大類を全て忘れる効果

[五点と三曲線](../../sections/plane_node_abelian.tex)、
[七百二十通りの対応](../../sections/plane_node_abelian_matching.tex)、
[同種なアーベル商の積の稠密性](../../sections/plane_node_abelian_density.tex) を参照。

```sh
python3 computations/plane_node_abelian.py
python3 -m unittest discover -s tests -p test_plane_node_abelian.py
PYTHONPATH=computations python3 - <<'PY'
from plane_node_abelian import AFFINE, INFTY, SMOOTH, matches
print(next(matches([(i,1) for i in AFFINE]+[INFTY], [(i,1) for i in SMOOTH])))
PY
```

今回は二次曲線上の五点そのものを固定する。同じ五つの楕円商と主偏極付きの曲面を与え、
二重被覆の対合が異なる七百二十通りを有理数で検査する。
積の同種類だけを残したときの稠密性は周期写像の局所同型から従う。

### 平面の葉層と微分作用素

[S(2,3) の一般点](../../sections/plane_field_order.tex) は固定因子を除いた平面の葉層の有理方向から得る微分作用素の商可除環である。[微分次数と中心](../../sections/plane_field_order_formal.tex) を使い、係数体を有限拡大した形式級数環で [正の次数の元の中心化代数](../../sections/plane_field_order_root.tex) を一変数の Laurent 級数体として記述する。

### 係数体を指定しない可除環からの復元

[係数体で次数が非自明](../../sections/plane_field_residue.tex) なら、剰余体は定数体の有限拡大上の有理関数体に入る。[自明な場合](../../sections/plane_field_residue_direction.tex) は剰余が方向を移す同型を与える。これで [複素曲面の有理方向の双有理類と可除環の同型](../../sections/plane_field_residue_classification.tex) が対応する。中心が一変数のときも、幾何学的一般葉の種数で場合を分けて双方を扱う。

### 一般点から七点へ

[点爆発での葉層の標準束](../../sections/plane_field_canonical.tex) を使う。七点が単純で全固有値比が正の有理数を避ければ三本の標準切断がどの模型でも残る。[相手を成分全体で動かした復元定理](../../sections/plane_field_canonical_inverse.tex) は可除環から射影平面と七点を戻す。[仮定の例外](../../sections/plane_field_canonical_general.tex) は切断空間の可算個の真閉集合で覆える。

### 放射状の点と三指数

[放射状の点での爆発](../../sections/plane_leaf_radial.tex) で直線の束を得る。不変直線三本のそれぞれに残りの二点があり、接方向と法方向の [固有値比の平方](../../sections/plane_leaf_radial_exponents.tex) が一致する。値が 0 と 1 を避ける範囲で [三点と三つの値から圏を戻す](../../sections/plane_leaf_radial_inverse.tex)。順序は不要である。

### 三点のモノドロミー

[指数差が整数でない対数接続](../../sections/plane_leaf_triangle.tex) では射影モノドロミーの共役が有理なファイバーの同型を与える。[三つの跡](../../sections/plane_leaf_triangle_trace.tex) のうち無限遠だけに負号が付く。従って [固定点がある条件](../../sections/plane_leaf_triangle_simple.tex) は指数差を適当に符号付けした和が奇数になることである。

### 一般点で残る二本の切断

[二本の標準切断](../../sections/plane_leaf_pencil.tex) が残るので相手も直線の束を持ち、共役はその上の一次分数変換になる。[比較相手の一次部](../../sections/plane_leaf_pencil_form.tex) が零なら射影モノドロミーに固定点がある。三指数差が有理数でなく固定点もない場合、[一般点の同型は三点付き直線上の射影局所系の同型と同値](../../sections/plane_leaf_pencil_return.tex) であり、この条件は相手にも戻る。

### アフィン Weyl 群と一般点

[圏は符号付き置換、一般点はさらに偶数和の平行移動で割る](../../sections/plane_leaf_weyl.tex)。これは有限とアフィンの B3 型 Weyl 群を比較する写像である。各可除環の上に可算稠密な圏の集合がある。[三点の指標多様体](../../sections/plane_leaf_weyl_character.tex) に直接座標を取れる。[射影対称性と双有理対称性](../../sections/plane_leaf_weyl_symmetry.tex) はそれぞれ指数差の平方と余弦の平方を保つ三点の置換群になる。

### 可約な場合の不変曲線

指数差は非整数とする。符号を選んで和を −2h−1 とすると、[共通固定点は一つで直線部分束の次数は −h](../../sections/plane_leaf_jacobi.tex) である。射影平面には [次数 h+1 の不変有理曲線](../../sections/plane_leaf_jacobi_plane.tex) が一つだけ加わる。放射状の点での h 本の接線は [Jacobi 多項式の根](../../sections/plane_leaf_jacobi_polynomial.tex) である。

### 一次部が零の一点と三直線

[長さ四の点を爆発する](../../sections/plane_leaf_affine.tex) と三点のアフィン接続になり、例外切断は不変である。[もう一つの固定点](../../sections/plane_leaf_affine_split.tex) がある条件は中心を通らない不変直線が存在することである。各指数が非整数なら [和が 1 の三指数と分裂性](../../sections/plane_leaf_affine_class.tex) で無標識圏と有界導来圏が分類される。

### 可約な三点の局所系を固定する

[共通固定点での接表現](../../sections/plane_leaf_reducible.tex) により、非有理指数では [分裂性と三つの指数の整数を法とする類](../../sections/plane_leaf_reducible_inverse.tex) が一般点の完全不変量になる。非分裂なら一つの可除環の上に長さ四の点と [全ての正の次数の不変曲線](../../sections/plane_leaf_reducible_fibers.tex) が現れる。

### 葉層の共役の次数

直線の束の上の行列を [同時零点なしに正規化](../../sections/plane_cremona_degree.tex) すると、その行列式の各零点の位数が [対応する指数の整数移動の絶対値](../../sections/plane_cremona_degree_local.tex) になる。従って h+1 次の追加不変曲線を持つ放射状の七点から長さ四の点への [最小次数は h+2](../../sections/plane_cremona_degree_minimal.tex) である。

### 最小次数の具体的な変換

[Jacobi 多項式を法とする逆元](../../sections/plane_cremona_jacobi.tex) を使って長さ四の点を作る。[平面写像](../../sections/plane_cremona_jacobi_map.tex) は不変有理曲線と一本の直線だけを縮める。指数が有理数でなければ [平坦な退化](../../sections/plane_cremona_jacobi_family.tex) で非分裂の圏を分裂した圏に移すと特殊ファイバーの可除環が変わる。

### 三点の軌道曲線と多重標準環

非整数の三指数について局所射影モノドロミーの位数を q とする。[正の有理比の解消](../../sections/plane_leaf_orbifold.tex) から [全模型で正則な多重標準環](../../sections/plane_leaf_orbifold_ring.tex) は三点に 1−1/q を付けた射影直線の標準環になる。[双曲型での射影局所系による分類](../../sections/plane_leaf_orbifold_inverse.tex) には有限位数の点も許す。ここでの比較は三点型同士である。

### 別の平面に現れる鉛筆

[不変でない成分の重複度](../../sections/plane_cremona_pencil.tex) は局所位数の倍数である。葉層に沿って底の座標を微分して [次数と三つの床関数の等式](../../sections/plane_cremona_pencil_bound.tex) を得る。三つの特別なファイバーに含まれる不変成分の被約な和を取ると [対数接束が二方向に分裂](../../sections/plane_cremona_pencil_free.tex) する。

### 高次の鉛筆の制限

[床関数と曲線次数](../../sections/plane_cremona_orders.tex) から高次には位数 2 が必要と分かる。[次数一の葉層に由来する鉛筆](../../sections/plane_cremona_orders_linear.tex) を使うと [高次の候補は 2,3,4,6,12 に限られる](../../sections/plane_cremona_orders_inverse.tex)。位数 2 の点がなければ平面成分全体に比較相手を広げても三点の分類が使える。

### 二次の鉛筆を持つ圏

[放物線の鉛筆](../../sections/plane_cremona_conic.tex) では一般ファイバー上で横断性が破れる。残る [二接点の鉛筆](../../sections/plane_cremona_conic_equation.tex) は底の三点を区別する。[その圏の全分類と存在](../../sections/plane_cremona_conic_inverse.tex) により、双曲型で位数 2 の点があれば必ず直線以外の模型がある。

### 尖点三次の鉛筆

[三次の模型](../../sections/plane_cremona_cusp.tex) では二重直線を含むファイバーと三重直線がある。[圏の母数](../../sections/plane_cremona_cusp_class.tex) は残る一点での指数の平方である。[位数 2 と 3 がそろうこと](../../sections/plane_cremona_cusp_fiber.tex) が三次の模型を持つための必要十分条件で、可除環には余弦の平方が残る。

### 四次鉛筆の二次曲線

二重の二次曲線が三重直線と残る直線の [交点を通る場合](../../sections/plane_cremona_quartic.tex) は二つの形がある。[交点を避ける場合](../../sections/plane_cremona_quartic_conic.tex) は一般ファイバーの有理性と [正規化上の横断性](../../sections/plane_cremona_quartic_third.tex) により一つの形だけが残る。

### 四次の三つの母数直線

[三つの配置と指数差](../../sections/plane_cremona_four.tex) のうち、交点を避ける配置だけに [母数の符号反転](../../sections/plane_cremona_four_class.tex) がある。[三次の模型との比較](../../sections/plane_cremona_four_cover.tex) では一次の同型、一つの二重被覆、分岐位置が違う二つの二重被覆の対応が現れる。

### 六次の鉛筆の二式

[二次式と三次式の微分](../../sections/plane_cremona_sextic.tex) を同時に正規化する。二次式が 1 となる曲面で [一次座標の微分](../../sections/plane_cremona_sextic_coordinate.tex) を調べると、[二次式は必ず非退化](../../sections/plane_cremona_sextic_split.tex) と分かる。

### 六次鉛筆の三次曲線からの射影

[種数四の完全交叉の特異点](../../sections/plane_cremona_projection.tex) から、平面三次曲線が特異で二次曲線との交点数が三以上の点を得る。[その点から射影](../../sections/plane_cremona_projection_form.tex) し [例外的な座標を除く](../../sections/plane_cremona_projection_exception.tex) と、二進三次形式は二重根と単根を持つ。

### 六次の三つの模型

[三次式からの指数差](../../sections/plane_cremona_six.tex) を求め、二次曲線に残る [二係数の三解](../../sections/plane_cremona_six_solutions.tex) を全て実現する。[無標識圏と有界導来圏](../../sections/plane_cremona_six_class.tex) は解の番号と一母数で分類される。三次の模型を持つ一般点には三解とも現れる。

### 三つの局所位数で決まる全次数

[七重直線での二式の比較](../../sections/plane_cremona_twelve.tex) によると、十二次の候補は [種数一](../../sections/plane_cremona_twelve_elliptic.tex) で除かれる。[全ての鉛筆と圏の分類](../../sections/plane_cremona_twelve_spectrum.tex) では双曲型の三点で位数 2 がなければ次数 1 だけ、2 があり 3 がなければ 1,2 の二つ、両方あれば 1,2,3,4,6 の五つが現れる。各次数の模型の間では、方向を三点の局所系に戻して可除環を比較する。

### 放物型での標準切断

共鳴する [局所方程式](../../sections/plane_leaf_parabolic.tex) では対数項が非零なら [無限位数の重み](../../sections/plane_leaf_parabolic_model.tex) で多重標準環が戻る。[平行な座標の比較](../../sections/plane_leaf_parabolic_gauge.tex) により射影局所系の同型は有理な変換に延びる。

### 三点の指数差が整数になる場合

[三つの跡による既約性と剛性](../../sections/plane_leaf_resonant.tex) は整数を含めても保たれる。可約なら [固定直線の次数](../../sections/plane_leaf_resonant_scalar.tex) を使って、放物型になる場合と射影的に自明になる場合を分ける。[放射状の圏](../../sections/plane_leaf_resonant_class.tex) は三点の作用が全て非自明なら平方が 0,1 でも三つの値から復元できる。

### 例外切断を保つ放物型

[アフィン型での整数指数](../../sections/plane_leaf_translation.tex) は全て非負である。三点とも放物型なら指数は 1,0,0 であり、[三つの平行移動量と一つの標識](../../sections/plane_leaf_translation_residue.tex) が圏を分類する。[一般点では標識が外れる](../../sections/plane_leaf_translation_inverse.tex)。相手は平面成分の全ての圏に許す。

### 平行移動量と二捩れ点

三つの留数を根に持つ三次式から [楕円曲線と非零の二捩れ点](../../sections/plane_leaf_modular.tex) を得る。一般点への写像は二捩れ点を忘れる。重根を許すと [節点と滑らかな二捩れ点](../../sections/plane_leaf_modular_node.tex) が二つの圏に対応する。[三重被覆の式](../../sections/plane_leaf_modular_map.tex) で除かれる j は 1728 だけである。

### 同じ可除環で成分の数が変わる節点

[閉じた有理一形式の分母](../../sections/plane_leaf_logarithmic.tex) は有理第一積分がなければ一意である。[平行移動型の二重極](../../sections/plane_leaf_logarithmic_limit.tex) が L(1,1,2) から来る条件は残る二つの留数が等しいことである。従って節点では [標識が節点か滑らかな二捩れ点かで二重交叉と三重交叉に分かれる](../../sections/plane_leaf_logarithmic_node.tex)。

### 放物型を含む全ての双曲型

[局所位数と横断性を使う次数制限](../../sections/plane_cremona_parabolic.tex) は放物型を含めても有効である。位数 2,3 と放物型の一点では [六次の二つの解が合流する場合](../../sections/plane_cremona_parabolic_high.tex) がある。[非自明な三点の双曲型に対する分類](../../sections/plane_cremona_parabolic_class.tex) では、同じ可除環を持つ平面成分内の圏を全て求めた。

### モジュラー群と五つの鉛筆

[j が 1728t の楕円曲線の二つの周期](../../sections/plane_leaf_period.tex) の比を変換すると [全モジュラー群を持つ放射状の七点](../../sections/plane_leaf_period_triangle.tex) が得られる。[一つの可除環に五種類の鉛筆](../../sections/plane_leaf_period_division.tex) があり、各次数で導来同値類も可算無限個である。

### 双曲型の一般葉

[有限モノドロミーの一般葉](../../sections/plane_leaf_genus.tex) は底の正規被覆になり種数は少なくとも 2 である。[例外型からの平面制限](../../sections/plane_leaf_genus_exception.tex) では六次の積分があり、鉛筆の極限にも種数 2 以上の成分はない。[双曲型の三点で S と交わり得るのは対数二成分だけ](../../sections/plane_leaf_genus_exclude.tex) となる。

### 一般ファイバーの不変微分

[閉じた一形式の制限](../../sections/plane_leaf_invariant.tex) の極は鉛筆の次数の四倍を超えない。[有限群の軌道の個数](../../sections/plane_leaf_invariant_orbit.tex) と合わせると、交叉が可能なのは [二点を固定する群か三つの平行移動](../../sections/plane_leaf_invariant_group.tex) に限られる。

### 双曲型三点の所属

[分裂型の式](../../sections/plane_leaf_support.tex) に対しては、一般葉の次数から [閉形式の分母の一意性](../../sections/plane_leaf_support_unique.tex) が従う。[所属表](../../sections/plane_leaf_support_all.tex) は次数と留数だけで追加の成分を返す。モジュラー群の圏はどの次数でも平面成分だけである。

### 標準切断から得る楕円曲線

三つの有限位数の逆数の和が一なら [切断の根](../../sections/plane_leaf_elliptic.tex) を取ると楕円曲線上の線織面になる。[底と分岐の復元](../../sections/plane_leaf_elliptic_base.tex) により、正の次数の切断の比が全て定数でも [射影局所系との往復](../../sections/plane_leaf_elliptic_inverse.tex) ができる。

### 十個の可除環

三型で [分裂性と接作用の符号](../../sections/plane_leaf_euclidean.tex) が三通りずつ、三つとも位数三の場合にはさらに [正四面体群](../../sections/plane_leaf_euclidean_tetrahedron.tex) がある。[中心による区別](../../sections/plane_leaf_euclidean_ten.tex) では六個と四個に分かれる。

### 射影束で十個を分離する

[並進の周期](../../sections/plane_leaf_suspension.tex) のうち複素共役側だけが [自明な直線束の非分裂拡大](../../sections/plane_leaf_suspension_bundle.tex) を与える。正四面体群の射影束は位相的にも非自明で [二倍写像](../../sections/plane_leaf_suspension_four.tex) で自明化される。被覆次数、正則な射影束、中心の超越次数で十個が判別できる。

### 平面の六次巡回被覆

[鉛筆の微分](../../sections/plane_cremona_elliptic.tex) と [三つの余り](../../sections/plane_cremona_elliptic_orders.tex) から、高い次数が残るのは位数二、三、六だけである。鉛筆の次数は [一般の直線の六重被覆から楕円曲線への次数](../../sections/plane_cremona_elliptic_sextic.tex) として測れる。

### Eisenstein整数で測る写像の次数

直線の巡回被覆から楕円曲線への写像のうち、被覆変換と六乗根の作用を保つものを [周期の格子](../../sections/plane_cremona_eisenstein.tex) に移す。[回転の平行移動部](../../sections/plane_cremona_eisenstein_periods.tex) を使うと、[重みの分割](../../sections/plane_cremona_eisenstein_collision.tex) で整性が残る条件も分かる。

### 六つの回転と根

[種数二からの二重被覆](../../sections/plane_cremona_eight.tex) が格子の規格化を決定する。[隣り合う二点を交換する組紐](../../sections/plane_cremona_eight_braid.tex) の式で交点を読み、次数を三で割ると [階数八の偶ユニモジュラー格子](../../sections/plane_cremona_eight_unimodular.tex) となる。

### 不変な写像の格子

平面の直線を動かして得られる [不変な一次類](../../sections/plane_cremona_cycles.tex) は被覆曲面に延びる。[固定格子の原始性](../../sections/plane_cremona_cycles_primitive.tex) には切断を使う。[重み二の点を分けた場合](../../sections/plane_cremona_cycles_integral.tex) はその点の像に応じて指数三の補正が入る。

### E8の固定空間

[根と鏡面](../../sections/plane_cremona_roots.tex) を使うと、固定部分の直交補から三つの根を取れる。[三つの面積](../../sections/plane_cremona_roots_volume.tex) で [次数の上限](../../sections/plane_cremona_roots_degree.tex) が出る。四次以上では四、六、十二、十八だけが残る。

### 六重成分上での接触

[水平な正則葉層](../../sections/plane_cremona_contact.tex) を使うと各ファイバーの非不変成分は高々一つで、[六重成分の分岐点](../../sections/plane_cremona_contact_branch.tex) は二つである。[接触による位数の下限](../../sections/plane_cremona_contact_order.tex) と突き合わせる。

### 十八次までの候補から残る次数

[十二次を除いて残る二点](../../sections/plane_cremona_spectrum.tex) では二次曲線を保つ [対合](../../sections/plane_cremona_spectrum_symmetry.tex) が式を固定し、分岐の奇数の位数と両立しない。[上限表](../../sections/plane_cremona_spectrum_all.tex) には直線、二次、三次、四次、六次のみが残る。

### 二次と三次の分裂性

[三指数の符号](../../sections/plane_cremona_sign.tex) を決めると、位数二を含む型で [二次鉛筆](../../sections/plane_cremona_sign_conic.tex) が全ての一般点に存在する。位数二、三、六では [三次の母数の一点](../../sections/plane_cremona_sign_cusp.tex) が分裂と非分裂の二符号の三つに分かれる。

### 十個の可除環の上の全ての圏

[四次](../../sections/plane_cremona_finite.tex) と [六次](../../sections/plane_cremona_finite_conic.tex) は非分裂の両符号にのみ現れる。六次では母数一の所で例外的な二次式が必要である。[対応表](../../sections/plane_cremona_finite_class.tex) は十個それぞれについて平面成分内の全ての圏を与える。

[九型のトーラス階数](../../sections/plane_node_many.tex) は七点が相異なるときの分岐四次の型を区別する。[二つの視点での有限復元](../../sections/plane_node_many_two.tex) に加え、[五節点では一つの楕円曲線の拡大から全域で復元](../../sections/plane_node_many_grid.tex) し、六節点は一類になる。

[四節点の二次曲線対と三点・二点に分けた五点](../../sections/plane_node_pair.tex) は、[二つの楕円曲線の二捩れの貼合せ](../../sections/plane_node_pair_gluing.tex) と同じ圏を記述する。[主偏極付き極限 Prym に残る曖昧さ](../../sections/plane_node_pair_fibres.tex) は六点の安定群で決まり、一般には一意で常に二類以下となる。

[二節点の二つの滑らかな因子](../../sections/plane_node_binodal.tex) で共通な四点部分集合は一般に二つである。[交わりで原点を選ぶ四通り](../../sections/plane_node_binodal_four.tex) が圏の一般ファイバーになり、[モノドロミーは位数八の二面体群](../../sections/plane_node_binodal_group.tex) となる。

[長方形の各辺の楕円曲線](../../sections/plane_node_rectangle.tex) を使うと、一般の二節点では[四候補、同じ分岐を持つ二候補、拡大一つで一意](../../sections/plane_node_rectangle_two.tex) の三段階になる。[二次変換が唯一の非自明な被覆変換](../../sections/plane_node_rectangle_odd.tex) である。

[同じ直線上の八点と一つの印](../../sections/plane_node_eight.tex) から[群作用付きの一点付き種数九曲線](../../sections/plane_node_eight_curve.tex) が得られる。その [Jacobi 多様体は九つの楕円曲線の積に同種](../../sections/plane_node_eight_split.tex) である。

[九因子の同種性の分離](../../sections/plane_node_nine.tex) で[群を忘れた一点付き種数九曲線](../../sections/plane_node_nine_inverse.tex) が一般の圏を区別する。[唯一の自由対合の Prym](../../sections/plane_node_nine_free.tex) は四つの楕円商の積から次数十六の同種写像で得られる。

[四つの複比の積一](../../sections/plane_node_cycle.tex) を保つ[同種対応](../../sections/plane_node_cycle_isogeny.tex) から、非常に一般の四楕円商の積の同種類を固定すると[三本の有理曲線](../../sections/plane_node_cycle_three.tex) が残る。

[四点で分岐する二次微分の比](../../sections/plane_node_three.tex) の次数二と三により[印を移す射影同型](../../sections/plane_node_three_rigidity.tex) が得られる。二節点の非常に一般の圏は[階数一の任意の三群の積の同種類](../../sections/plane_node_three_product.tex) から決まる。

[二つのアフィン四点の接合](../../sections/plane_node_two.tex) では、一般に[対辺144と隣辺288の計432の圏](../../sections/plane_node_two_degree.tex) を得る。[置換群と積の同種類での可算無限性](../../sections/plane_node_two_monodromy.tex) により三つの必要性も分かる。[有理数での全候補の検算](../../computations/verify_plane_node_two.py) を付した。

[四次元Prymの貼合せ](../../sections/plane_node_glue.tex) は八辺の閉路で記述できる。[偏極次数二の楕円部分多様体](../../sections/plane_node_glue_elliptic.tex) を使うと[一般の主偏極付きPrymから被覆が戻る](../../sections/plane_node_glue_inverse.tex)。

[印の許容範囲は十点を除いた射影直線](../../sections/plane_node_opposite.tex) である。[閉路の二捩れ基底](../../sections/plane_node_opposite_kernel.tex) から、四楕円因子が相異なり群自己同型が符号だけなら[逆像は一本または二本](../../sections/plane_node_opposite_double.tex) と分かる。二本は向かい合う複比の積が負の一になる因子に限る。

[印の直線は任意の三射影で閉埋込み](../../sections/plane_node_mark.tex) となり、二射影で九節点を持つ。[二重値での像の分離](../../sections/plane_node_mark_separate.tex) を使い、一般および二重値因子の一般点で[一つの五次元半アーベル多様体と商の偏極から圏を復元](../../sections/plane_node_mark_extension.tex) した。[検算](../../computations/verify_plane_node_mark.py) は両配置とその間の射影同型を扱う。

[偏極次数二の楕円曲線四本の非分解な貼合せは二型](../../sections/plane_node_schottky.tex) であり、[Jacobi軌跡には入らない](../../sections/plane_node_schottky_curve.tex)。[楕円曲線のモジュライの有限商](../../sections/plane_node_schottky_moduli.tex) で像の二枝は一般に横断する。

[八点を独立にした被覆](../../sections/plane_node_level.tex) のPrym写像の[一般の逆像は種数一曲線の開部分](../../sections/plane_node_level_curve.tex) であり、[七点の圏の与える特別な点](../../sections/plane_node_level_point.tex) はその中で対合により切り出せる。

[三節点の三角形](../../sections/plane_node_triangle.tex) は種数二曲線と三対の各々での一点の選択に対応する。[三つの拡大の表示](../../sections/plane_node_triangle_extensions.tex) で比較すると[逆像は一般に120、8、4、2](../../sections/plane_node_triangle_degree.tex) と減る。全反転は七つの極限Prymを保つ。

[三対の双対](../../sections/plane_node_richelot.tex) が[Richelot対応](../../sections/plane_node_richelot_map.tex) を与え、[三つの楕円商は双対の曲線のエタールPrymの二次同種商](../../sections/plane_node_richelot_elliptic.tex) となる。

[双対の三対のGram行列](../../sections/plane_node_gram.tex) を用い、滑らかな曲面を忘れた[三つの楕円商の一般の逆像は五十四の三対付き曲線と四百三十二の圏](../../sections/plane_node_gram_degree.tex) になる。

[節点種数一曲線の群法則と向き](../../sections/plane_node_hexagon.tex) は全三角形型を分類する。[次数六のdel Pezzo曲面](../../sections/plane_node_hexagon_surface.tex) の境界に六角形が現れ、[階数一の二群で六個、三群で二個](../../sections/plane_node_hexagon_inverse.tex) の圏が一般に残る。

[共通三点を保つ同種対応](../../sections/plane_node_common.tex) は剛性を持つ。[積の同種類](../../sections/plane_node_common_product.tex) だけでも非常に一般に二拡大で六個、三拡大で二個である。

[三本が一点で交わる型の接線対と二捩れ](../../sections/plane_node_concurrent.tex) から、[楕円曲線の連結二重被覆と持ち上げた三点による全域分類](../../sections/plane_node_concurrent_cover.tex) を得た。[ノルムによる平面写像](../../sections/plane_node_concurrent_image.tex) の二次曲線網が被覆を記憶する。

[放射状特異点と一点付き二次曲線網](../../sections/plane_node_net.tex) が対応する。合流時にも残る六点は長さ三の二重被覆となり、[反標準分岐は鉛筆と判別三次の和](../../sections/plane_node_net_branch.tex) である。[七点が相異なるときの四点のファイバー](../../sections/plane_node_net_pair.tex) からも復元できる。

[滑らかな判別三次の二次曲線網はノルム写像](../../sections/plane_node_norm.tex) から戻る。[双対六次と分岐源の三次は九点で接し](../../sections/plane_node_norm_sextic.tex)、[七点と接点対の二つの復元は一致する](../../sections/plane_node_norm_match.tex)。

[射影枠の一関係](../../sections/plane_node_lengths.tex) の係数の比は[葉層の三つの指数差](../../sections/plane_node_lengths_ratios.tex) に等しい。[符号付き零和](../../sections/plane_node_lengths_square.tex) が二重直線と三次の節点を決める。

[複素平面の四辺形の配置曲線](../../sections/plane_node_linkage.tex) が二重被覆になり、[対角線の平方](../../sections/plane_node_linkage_diagonal.tex) が四分岐点と二捩れを、[零と極](../../sections/plane_node_linkage_marks.tex) が割線の三交点を与える。

[対角線の四分岐値と順序付き三交点](../../sections/plane_node_f4.tex) から、[F4の射影群と短根直線の固定群による商](../../sections/plane_node_f4_weyl.tex) と[十二類のモノドロミー](../../sections/plane_node_f4_twelve.tex) を得る。

同じ三次と割線で合流する七点は[五本の接線](../../sections/plane_node_sixty.tex) から戻る。[四十八選択は共線三接点と一つの指定](../../sections/plane_node_sixty_line.tex) に対応し、[十二と四十八の共通モノドロミーは射影F4](../../sections/plane_node_sixty_group.tex) である。

[節点三次と割線での根の並び方](../../sections/plane_node_nodal.tex) と[非共線三接点](../../sections/plane_node_nodal_tangent.tex) により、[三十一の全選択と合流した七点の逆構成](../../sections/plane_node_nodal_all.tex) を得た。

[零の指数差での平方完成](../../sections/plane_node_wall.tex) により、[一つの短根超平面から七選択](../../sections/plane_node_wall_seven.tex) が戻る。[全三十一のモノドロミーは対称群S4](../../sections/plane_node_wall_monodromy.tex) である。

[節点上での重み](../../sections/plane_node_frame.tex) と[共通接線対を交換する二重互換](../../sections/plane_node_frame_pair.tex) により、二次曲線対での合流は[鉛筆での三特異元の順序](../../sections/plane_node_frame_order.tex) に対応する。

[五節点での十四選択](../../sections/plane_node_last.tex) のうち二つの合流型は各々[レベル二構造](../../sections/plane_node_last_order.tex) で分類できる。[六節点は合流を含め二つの圏](../../sections/plane_node_last_six.tex) となる。

既約な節点四次では[支持別の接触直線](../../sections/plane_node_contact.tex) を使い、[三本ずつの二次式による平方根の障害](../../sections/plane_node_contact_sign.tex) と重みで[合流点まで含む全域の逆構成](../../sections/plane_node_contact_inverse.tex) ができる。

既約三節点で[正規化の双対三対](../../sections/plane_node_cube.tex) から立方体を作ると、[四本の接触直線が四つの対頂点](../../sections/plane_node_cube_sign.tex) に対応し、[五十八選択を五軌道で分類](../../sections/plane_node_cube_all.tex) できる。

既約二節点では[種数一の曲線上の二対と四つの平方根](../../sections/plane_node_halves.tex)、[線束の和の条件](../../sections/plane_node_halves_sum.tex) と[四元群の符号](../../sections/plane_node_halves_sign.tex) が接触直線を記述する。

その[部分選択の補完](../../sections/plane_node_klein.tex) で[百四選択](../../sections/plane_node_klein_all.tex) を復元し、[四次元立方体の全対称群](../../sections/plane_node_klein_group.tex) の四軌道を得る。

一節点の[種数二の十六平方根](../../sections/plane_node_theta.tex) では[二点差](../../sections/plane_node_theta_pairs.tex) が適合性を決め、[八十と九十六の二軌道](../../sections/plane_node_theta_all.tex) が得られる。

[三分岐点と非退化な二捩れ部分群](../../sections/plane_node_kummer.tex) の対応から、[型 (1,4) の偏極アーベル曲面と一点](../../sections/plane_node_kummer_inverse.tex) で相異なる七点を分類できる。[除く四曲線](../../sections/plane_node_kummer_divisor.tex) は一つずつ通常三重点を持つ。

[六接線の四重被覆](../../sections/plane_node_sextic.tex) から[三つの二次曲線で分岐するKummer曲面](../../sections/plane_node_sextic_model.tex) が現れ、[四本の共通接線の二つの持上げ](../../sections/plane_node_sextic_lines.tex) が四例外曲線と除く四曲線を区別する。

[双対の鉛筆からの復元](../../sections/plane_node_origin.tex) により、[三つの二次曲線と一本の持上げと一点](../../sections/plane_node_origin_inverse.tex) で圏に戻る。[原点の印を忘れた一般のファイバー](../../sections/plane_node_origin_degree.tex) は八類である。

[自由な四元群を持つ種数五の超楕円曲線](../../sections/plane_node_five.tex) は[七次の双対Prymの鉛筆の二重被覆](../../sections/plane_node_five_pencil.tex) でもある。[二点の和](../../sections/plane_node_five_sum.tex) が圏を復元する。

[二組の衝突での変動](../../sections/plane_node_variation.tex) は異なる。解析的に非常に一般には[準同型が消え](../../sections/plane_node_variation_hom.tex)、[二つのKummer曲面間に支配的有理写像もない](../../sections/plane_node_variation_k3.tex)。

[十二点上の四元群は共役](../../sections/plane_node_free.tex) なので[十二特異要素で両曲面を復元](../../sections/plane_node_free_surface.tex) できる。[二点付き種数五曲線の上の圏](../../sections/plane_node_free_points.tex) は一、二、三、五類である。

[残る節点の重みの保存](../../sections/plane_node_transition.tex) と[橋の上の二種類の平方根](../../sections/plane_node_transition_root.tex) から[一節点から二節点への百五十二の有限な特殊化](../../sections/plane_node_transition_table.tex) を得る。

二組が重なるときも[算術種数五の曲線と四元群商](../../sections/plane_node_overlap.tex) から[四節点までの平面四次](../../sections/plane_node_overlap_quartic.tex) が戻る。[分割ごとに四選択](../../sections/plane_node_overlap_count.tex) がある。

[分離の局所次数](../../sections/plane_node_sheets.tex) により[鉛筆の二重被覆上の二点と節点付き圏の対応](../../sections/plane_node_sheets_inverse.tex) が全ての重なりで延びる。[節点の指定を外す](../../sections/plane_node_sheets_forget.tex) と無標識の圏になる。

[重複付き十二点を共有する二曲面](../../sections/plane_node_weighted.tex) は[二つの商座標](../../sections/plane_node_weighted_parameter.tex) で区別される。[二つの正規化は巡回四次同種](../../sections/plane_node_weighted_cyclic.tex) である。

[楕円因子の和積公式](../../sections/plane_node_factors.tex) で[正方格子の共通因子](../../sections/plane_node_factors_common.tex) が見える。[両曲面の準同型群](../../sections/plane_node_factors_hom.tex) は高々可算個を除きガウス整数の一つのイデアルである。

[算術種数五の抽象曲線と二点から戻る節点付き圏の全ファイバー](../../sections/plane_node_discriminant.tex)。[正規化の楕円因子](../../sections/plane_node_discriminant_jacobian.tex) から[各層での準同型の消滅](../../sections/plane_node_discriminant_hom.tex) が従う。

[一尖点の四次と種数二](../../sections/plane_node_cusp.tex) から
[六本の収縮](../../sections/plane_node_cusp_basis.tex) を行うと、
[二つの交点型](../../sections/plane_node_cusp_vectors.tex) が九十の選択を与える。

[二捩れの対と偶奇](../../sections/plane_node_cuspmark.tex) から
[一尖点の圏と印を持つ種数二曲線](../../sections/plane_node_cuspmark_class.tex) の対応が得られる。
[二つの四次元空間](../../sections/plane_node_cuspmark_spaces.tex) は有理である。

[尖点を避ける十直線と二十本の切断](../../sections/plane_node_cusplines.tex) から
[重み付き七直線の和](../../sections/plane_node_cusplines_seven.tex) を計算し、
[直線の一部からも圏を復元](../../sections/plane_node_cusplines_class.tex) する。

[十六本の極限](../../sections/plane_node_cusplimit.tex) と
[重みを保つ候補](../../sections/plane_node_cusplimit_choices.tex) を
[有限平坦性で実現](../../sections/plane_node_cusplimit_flat.tex) し、
二枝が尖点へ合流する圏を決める。

[三つの商とPrym](../../sections/plane_node_cuspchord.tex) を使うと
[二次曲線の八点と二直線](../../sections/plane_node_cuspchord_class.tex) が圏を決め、
[Prymの各ファイバー](../../sections/plane_node_cuspchord_prym.tex) は長さごとに有理となる。

[二尖点の加法的な拡大](../../sections/plane_node_cuspgroup.tex) と
[シータ因子のGauss写像](../../sections/plane_node_cuspgroup_gauss.tex) で
[一般Jacobi多様体と一平面から復元](../../sections/plane_node_cuspgroup_inverse.tex) する。

平面を忘れると [対合の共役類](../../sections/plane_node_cuspfibre.tex) を使って
[六圏または三圏](../../sections/plane_node_cuspfibre_degree.tex) を数え、
[対称性の層](../../sections/plane_node_cuspfibre_strata.tex) を区別できる。

[二つの楕円Prymと双対の核](../../sections/plane_node_cuspfricke.tex) は
[モジュラー曲線のFricke対合](../../sections/plane_node_cuspfricke_modular.tex) を与え、
[二捩れ点付き楕円四次型の周期一の部分族](../../sections/plane_node_cuspfricke_negative.tex) と対応する。

[二つのPrymと第三の楕円商](../../sections/plane_node_cusptriple.tex) が
[八次同種写像と二捩れ](../../sections/plane_node_cusptriple_kernel.tex) を定め、
[加法拡大の分裂](../../sections/plane_node_cusptriple_split.tex) で第三の商を区別できる。

[二捩れのある楕円曲線の座標](../../sections/plane_node_cuspcayley.tex) が
[Cayley三次曲面](../../sections/plane_node_cuspcayley_class.tex) を与え、
[非同種のときは偏極も復元](../../sections/plane_node_cuspcayley_bare.tex) できる。

[五点のうち三点の順序](../../sections/plane_node_cuspfive.tex) が負の圏を与え、
[三次曲面の三座標](../../sections/plane_node_cuspfive_surface.tex) と
[三成分の交叉](../../sections/plane_node_cuspfive_log.tex) を結ぶ。

[四座標と三つの平方](../../sections/plane_node_cuspsquare.tex) から
[三点の二乗と射影の一致](../../sections/plane_node_cuspsquare_map.tex) を得る。
[一般の二次曲線対に負の二十四圏、尖点の七十二圏](../../sections/plane_node_cuspsquare_degree.tex) が対応する。

[Humbert曲線の二文字の積](../../sections/plane_node_cusphumbert.tex) と
[八点を二組に分ける四元群](../../sections/plane_node_cusphumbert_inverse.tex) が
[楕円二因子の直積と二捩れの貼合せ](../../sections/plane_node_cusphumbert_prym.tex) を与える。

二乗の四逆像について [互いに非同種な六つの楕円曲線](../../sections/plane_node_cusptetra.tex) が
[四面体の辺ごとの準同型](../../sections/plane_node_cusptetra_hom.tex) と
[一般Jacobi多様体間の準同型の向き](../../sections/plane_node_cusptetra_group.tex) を決める。

[八点上で自由な四元群](../../sections/plane_node_cuspforget.tex) を数え、
[種数三だけでの全候補](../../sections/plane_node_cuspforget_log.tex) と
[二候補の交換](../../sections/plane_node_cuspforget_exchange.tex) を求める。

[種数二側の交換](../../sections/plane_node_cusptorelli.tex) と比較すると、
[種数二、三、五が全て一致する二圏は一組](../../sections/plane_node_cusptorelli_pair.tex) だけで、
[その一組も楕円曲線で区別](../../sections/plane_node_cusptorelli_resolve.tex) できる。

[二乗の逆像と不変な偶標数](../../sections/plane_node_cuspspin.tex) から
[自己双対な偏極の正規化](../../sections/plane_node_cuspspin_normal.tex) を取り、
[二色の一致を含め対数型の圏を復元](../../sections/plane_node_cuspspin_class.tex) する。

[二つの交換対合](../../sections/plane_node_cuspspinpair.tex) が
[第三成分との交叉](../../sections/plane_node_cuspspinpair_exchange.tex) を検出する。
[自己双対偏極と種数二か三の一曲線](../../sections/plane_node_cuspspinpair_class.tex) で復元できる。

### 反標準分岐と双対 Kummer 曲面

[割線上の二次式](../../sections/plane_cayley_dual.tex) の判別式を
[次数零の Kummer 四次](../../sections/plane_cayley_dual_jacobian.tex) の切断として表す。
[その双対](../../sections/plane_cayley_dual_section.tex) は
六点を通る二次曲面の線型系での行列式であり、
滑らかな切断全体が正確に余接束の開集合に対応する。

```sh
python3 computations/plane_cayley_dual.py
python3 -m unittest discover -s tests -p test_plane_cayley_dual.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_dual import QUINTIC, quartic
print(quartic(QUINTIC))
PY
```

二種類の分岐六次で二次微分の三係数を文字として残し、割線の式の判別式と照合する。
一例で十六点の勾配と Hessian の階数、平面切断の滑らかさを計算する。

### Abel–Prym 写像と十六の原点

[切断の逆像の埋込みと Abel–Prym 写像の差](../../sections/plane_cayley_abel.tex) は
[二線織の対の一方の引戻し](../../sections/plane_cayley_abel_mark.tex) である。
[同じ被覆を与える切断](../../sections/plane_cayley_abel_translation.tex) は
主偏極を同定すると二捩れ平行移動で移り合う。

```sh
python3 computations/plane_cayley_abel.py
python3 -m unittest discover -s tests -p test_plane_cayley_abel.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_abel import fixed
print(fixed(1, 8))
PY
```

非直交な対ごとに固定される非零元と非零剰余の一意性を調べる。
非零二捩れごとに十六の印への作用が単純推移的であることも確認する。
部分集合としての切断が常に十六個相異なるとは主張しない。

### 三つの Prym と四つの主偏極付き曲面による復元

[第三の特異値の十六候補](../../sections/plane_cayley_prym_triples.tex) を
[一つの特殊化](../../sections/plane_cayley_prym_triples_separate.tex) で分離する。
[一般の三つの Prym](../../sections/plane_cayley_prym_triples_torelli.tex) は
元の四次と三つの印を決める。
[七点の圏](../../sections/plane_cayley_prym_triples_four.tex) は
七つのうち四つから復元でき、三つでは二つの可能性が残る。

```sh
python3 computations/plane_cayley_prym_triples.py
python3 -m unittest discover -s tests -p test_plane_cayley_prym_triples.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_prym_triples import FIRST, SECOND, gale, invariant
print(invariant(gale(FIRST, SECOND)))
PY
```

最初の二組の六点の 720 の対応ごとに、Gale 変換と十五の割算を比較する。
各候補の十五の四点不変量の多重集合を昇順に並べて直接比較し、
合計 11,520 通りの相違を確かめる。
全ての分母と行簡約を検査し、一般点での非一致に使う。
三元と四元の七元への延長数は二元体上で別途全列挙する。

### 四つの Prym の積を偏極なしで使う判定

[二捩れの独立な三元の割算](../../sections/plane_cayley_prym_isogeny.tex) から
[同種対応の共通の指数](../../sections/plane_cayley_prym_isogeny_germ.tex) を取り出す。
[二点の衝突の局所モノドロミー](../../sections/plane_cayley_prym_isogeny_collision.tex) で
許容される写像を特定し、[非常に一般の三元](../../sections/plane_cayley_prym_isogeny_torelli.tex)
と [八次元の積の同種類](../../sections/plane_cayley_prym_isogeny_product.tex) から復元する。

```sh
python3 computations/plane_cayley_prym_isogeny.py
python3 -m unittest discover -s tests -p test_plane_cayley_prym_isogeny.py
PYTHONPATH=computations python3 - <<'PY'
from plane_cayley_prym_isogeny import ROOTS
print(sorted(ROOTS))
PY
```

基底の像となる根の三つ組を列挙し、置換と一斉反転だけが得られることを調べる。
局所モデルの平滑化パラメータと変換の正冪、トーラスの割算との整合も確認する。
同種対応での局所系の比較と非常に一般の点への移行は本文で証明する。

### 量子閉代表の二点付き巡回四次

[四次曲線上の二点と向き](../../sections/quantum_cyclic.tex) で
[四平面型の量子閉代表の圏](../../sections/quantum_cyclic_category.tex) を復元する。
[曲線の特異点と中間被覆の成分](../../sections/quantum_cyclic_incidence.tex) で他成分との交叉を読み、
[巡回中心](../../sections/quantum_cyclic_center.tex) を四次の極で判定する。

```sh
python3 computations/quantum_cyclic.py
python3 -m unittest discover -s tests -p test_quantum_cyclic.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_cyclic import curve
print(curve([1, 1, 1, 1]).factor())
PY
```

三変数を独立にして辺から面への写像と二十四通りの置換作用を確かめる。
二重根の二組で二点が別成分にある条件、跡形式の判別式も確認する。

### ガウス整数のアーベル曲面の六つの楕円曲線対

[型 (1,2) の鉛筆](../../sections/quantum_gaussian.tex) に
[滑らかな巡回平面四次](../../sections/quantum_gaussian_smooth.tex) と
[六つの特異な員](../../sections/quantum_gaussian_six.tex) が現れる。
[中間二重被覆の楕円線織](../../sections/quantum_gaussian_kummer.tex) は
二捩れ点付き楕円四次型の例外に現れた Kummer 曲面に載る。

```sh
python3 computations/quantum_gaussian.py
python3 -m unittest discover -s tests -p test_quantum_gaussian.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_gaussian import PAIRS
for m in PAIRS:
    print(m, m.det().expand())
PY
```

三つの分解の Hermite 行列と行列式のノルムを確かめる。
二捩れ上で四基点、六つの交点対、スカラー作用を区別する。
特異値の尽性は吹上げの Euler 数から証明する。

### レベル四と二点の同時作用

[四捩れ切断と複比](../../sections/quantum_modular.tex) を用いて巡回四次の全実現を示す。
[同型の延長](../../sections/quantum_modular_extension.tex) により
[底での八面体群と位数十六の核](../../sections/quantum_modular_group.tex)
を得て、[二点の同時作用から量子閉代表を復元](../../sections/quantum_modular_category.tex) する。

```sh
python3 computations/quantum_modular.py
python3 -m unittest discover -s tests -p test_quantum_modular.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_modular import modular
print(modular().subs({'z': 2}))
PY
```

Hermite 形式の短いベクトルから等長群を求める。基点での平行移動も合わせ、
特異な六員の二捩れの上で像と核を計算する。複比から得る j の極の位数も確認する。

### 中間の楕円曲線を固定した量子閉代表の K3 曲面

[対角商の特異点](../../sections/quantum_diagonal.tex) を解消して
[二本の曲線を収縮](../../sections/quantum_diagonal_minimal.tex) する。
[二十曲線の交点格子](../../sections/quantum_diagonal_boundary.tex) と
[開集合からの圏の復元](../../sections/quantum_diagonal_category.tex) を得る。

```sh
python3 computations/quantum_diagonal.py
python3 -m unittest discover -s tests -p test_quantum_diagonal.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_diagonal import intersection
print(intersection().det())
PY
```

二形式が解消でどう変わるかを局所座標で照合する。
二十曲線の行列から原始的な関係一つと十九次の小行列式を求める。
ここでの判別式は曲線が生成する格子のものである。

### 二点のK3曲面と二本の対角線を含む分岐

[片側の対合の商](../../sections/quantum_kummer.tex) は
中間楕円曲線の平方の Kummer 曲面を与える。
[分岐は二本のグラフと六つの節点の例外曲線](../../sections/quantum_kummer_branch.tex)
であり、[二つの平方根で方程式](../../sections/quantum_kummer_equation.tex) を書ける。

```sh
python3 computations/quantum_kummer.py
python3 -m unittest discover -s tests -p test_quantum_kummer.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_kummer import fibres
print(fibres()[(2, 0), (0, 2)])
PY
```

四捩れ上で和と差の写像を計算し、十六節点の上の二点の符号と
方程式の付値の偶奇で別々に六成分を決める。

### 整数周期で復元する中間楕円曲線

[二重被覆での可除性](../../sections/quantum_transcendental.tex) と
[六節点の偶奇](../../sections/quantum_transcendental_parity.tex) から、
[二点の K3 曲面の整数超越格子](../../sections/quantum_transcendental_lattice.tex) を決定する。
[複素乗法のない場合の抽象曲面および導来圏](../../sections/quantum_transcendental_abstract.tex)
から楕円曲線を取り出せる。

```sh
python3 computations/quantum_transcendental.py
python3 -m unittest discover -s tests -p test_quantum_transcendental.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_transcendental import GRAM, BASIS
print(BASIS.T*GRAM*BASIS)
PY
```

六節点の全部分集合と八つの類について、法二の極形式を比較する。
二十曲線の格子からの指数、二次形式の対称行列表示も照合する。

### 調和な中間楕円曲線での三つの K3 と捻った導来圏

[二点の K3](../../sections/quantum_harmonic.tex) に非自明な二捩れの捻りが対応する。
[二対合の同時商](../../sections/quantum_harmonic_square.tex) と
[三つの中間商](../../sections/quantum_harmonic_middle.tex) により
二捩れ点付き楕円四次型の多角形と二重平面に接続する。
[二十一曲線の補集合](../../sections/quantum_harmonic_category.tex) が
中間の j が 1728 の量子閉代表を分類する。

```sh
python3 computations/quantum_harmonic.py
python3 -m unittest discover -s tests -p test_quantum_harmonic.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_harmonic import boundary
print(boundary((0, 2, 1, 3), True))
PY
```

ガウス整数の場合の超越格子と指数二の偶な拡大を確認する。
二十曲線の置換が交点行列を保ち十三軌道となることも確認する。
導来同値は二捩れ点付き楕円四次型で構成した核と曲面の同型を使う。

### 等調和な中間楕円曲線での四尖点曲線

[三巡回作用の固定集合](../../sections/quantum_equianharmonic.tex) から
[十二本の境界を収縮](../../sections/quantum_equianharmonic_blowdown.tex) し、
[二つの三次の鉛筆](../../sections/quantum_equianharmonic_pencils.tex) を決める。
[対角線と四尖点曲線の補集合](../../sections/quantum_equianharmonic_category.tex) は
中間の j が零である量子閉代表を分類する。

```sh
python3 computations/quantum_equianharmonic.py
python3 -m unittest discover -s tests -p test_quantum_equianharmonic.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_equianharmonic import pullbacks, reduce_d, vertical_jets
print((vertical_jets() * pullbacks()).applyfunc(reduce_d))
PY
```

Wronski 行列式の係数、第二 Hirzebruch 曲面を排除する四つの微分条件、
二つの三次写像から消去した曲線の双次数と対角線への制限を検算する。

### 四尖点曲線からの二つの同種写像

[三重被覆の解消](../../sections/quantum_cuspidal.tex) には
[四つの I₀* を持つ二本の楕円線織](../../sections/quantum_cuspidal_rulings.tex) がある。
[j が 54000 と 0 の二曲線の積の Kummer](../../sections/quantum_cuspidal_kummer.tex) では
[四尖点曲線の正規化からの射影](../../sections/quantum_cuspidal_sections.tex) が
平方が −3 の自己同種写像から得られる。

```sh
python3 computations/quantum_cuspidal.py
python3 -m unittest discover -s tests -p test_quantum_cuspidal.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_cuspidal import branch, d, reduce_d, t, x
print(reduce_d(branch(d).subs(x, 3*d*t)/9))
PY
```

二次の同種写像と両方の三次写像を検算する。
底座標を `3*d` で割ると、分岐二重被覆の方程式は `y²=t⁴+3*d*t²−1` となる。
`(0,i)` を原点にした三次写像の持上げは、第一座標を `phi_d(t)/(3*d)`、
第二座標を `y*(t⁴−1)/(3*(t²+d)²)` とする。微分の倍率は `−3*d` である。

### 二十曲線を忘れた K3 が識別する中間楕円曲線

[複素乗法の判別式が奇のときだけ Kummer](../../sections/quantum_cm.tex) となる。
[平方の張る周期格子](../../sections/quantum_cm_period.tex) は
[抽象曲面または Fourier–Mukai 同値で見たファイバー](../../sections/quantum_cm_classification.tex)
を決定する。[二つの例](../../sections/quantum_cm_examples.tex) で同一視の違いを比較する。

```sh
python3 computations/quantum_cm.py
python3 -m unittest discover -s tests -p test_quantum_cm.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_cm import quotient_lines
print(quotient_lines(1, 1, 1), quotient_lines(2, 1, 2))
PY
```

原始線型形式の核と偶対角の部分格子の判別式を検算する。
二次同種写像の選び方と、判別式 −20、−24 で積と平方が作る二種類の格子を確認する。
ここで分類されるのは境界を忘れた K3 の同型である。

### 二単位面の部分解消と二重直線の貼合せ

[標準類を保つ部分解消](../../sections/quantum_crepant.tex) は
[安定群次元三の圏](../../sections/quantum_crepant_category.tex) を分類する。
[二つの頂点の衝突](../../sections/quantum_crepant_family.tex) で例外方向と貼合せの比が対応し、
[二次錐型、二捩れ点付き楕円四次型との交叉](../../sections/quantum_crepant_incidence.tex) は固有変換になる。

```sh
python3 computations/quantum_crepant.py
python3 -m unittest discover -s tests -p test_quantum_crepant.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_crepant import blowup
(r, s), _ = blowup()
print(r-s, r+s)
PY
```

符号付き置換による三形式の不変性、共鳴点での二互換、
エタール座標の指数、例外因子上の三補正と貼合せを確認する。

### 部分解消が幾何商になること

[共通対角トーラスの固定部分](../../sections/quantum_geometric.tex) と
[共鳴点を含む被約四面体型の切片](../../sections/quantum_geometric_slice.tex) を用いる。
[比例する二行列の商](../../sections/quantum_geometric_model.tex) を貼り合わせ、
[四位置窓の幾何商](../../sections/quantum_geometric_quotient.tex) として特殊化も示す。

```sh
python3 computations/quantum_geometric.py
python3 -m unittest discover -s tests -p test_quantum_geometric.py
PYTHONPATH=computations python3 - <<'PY'
from quantum_geometric import ranks
kernel, gauge, faces, fixed = ranks()
print(kernel-gauge, faces, fixed == gauge)
PY
```

三文字の比較、末尾と先頭の交換、位置別基底変更から三つの自由度を確認する。
二十四語の全隣接交換を直接課した場合の次元とも照合する。
交換子の三成分と小行列式、非零冪零行列を通る切断での不変式を検算する。
幾何商の主張は被約な四面体型に限る。

### 平面七点型と四面体型の交叉に現れる二つの二次曲線

[四節点三次の射影](../../sections/log_cayley.tex) と
[分岐四次](../../sections/log_cayley_branch.tex) により、
[相異なる七点の圏](../../sections/log_cayley_category.tex) を
[射影直線上の三点集合と二点集合](../../sections/log_cayley_five.tex) に移す。
二つの集合の一致点は可約な二次曲線を表す。

```sh
python3 computations/log_cayley.py
python3 -m unittest discover -s tests -p test_log_cayley.py
PYTHONPATH=computations python3 - <<'PY'
from log_cayley import pair_sums, pencil_discriminant
for points in [(1, 2, 3, -6), (1, -1, 2, -2), (1, 1, -1, -1)]:
    print(pair_sums(points), pencil_discriminant(points))
PY
```

三次式からの判別四次、鉛筆上の判別式、射影枠の全置換、二次曲線が
零個、一個、二個可約な場合の平方根による逆構成を検算する。

### 可換点での四面値の方向と七点の圏

[強エタールな交換子の縮約](../../sections/log_direction.tex) と
[被約七点で四平面が衝突しないこと](../../sections/log_direction_limits.tex) を使って
[特殊化可能性と極限の一意性](../../sections/log_direction_arc.tex) を示す。
[吹上げ上の族](../../sections/log_direction_extension.tex) が任意の接触次数に対応する。

```sh
python3 computations/log_direction.py
python3 -m unittest discover -s tests -p test_log_direction.py
PYTHONPATH=computations python3 - <<'PY'
from log_direction import flow
print(flow((1, 1, -1, -1)))
PY
```

行和零の交代行列と四面の接方向の相互変換、極限の導分の発散、
Euler 場と体積による一形式、第七点での零点条件を検算する。

### 三表示の貼合せと四平面の幾何商

[四平面を選ぶ正規化](../../sections/log_arrangement.tex) と
[三通りの完全四辺形](../../sections/log_arrangement_three.tex) を調べる。
[三つの枝に沿う正則関数の降下](../../sections/log_arrangement_glue.tex) によって、
[方向の吹上げの幾何商](../../sections/log_arrangement_quotient.tex) を得る。

```sh
python3 computations/log_arrangement.py
python3 -m unittest discover -s tests -p test_log_arrangement.py
PYTHONPATH=computations python3 - <<'PY'
from log_arrangement import minor
print(minor())
PY
```

三表示が同じ一形式を与えること、三枝の接空間の和と、
正規化からの降下に使う二十一行二十一列の小行列式を整数で調べる。

### 四位置窓と被約七点の共通の商

[留数空間による正規化](../../sections/log_quotient.tex) と
[二種類の吹上げの比較](../../sections/log_quotient_comparison.tex) から
[被約七点までの分離的な幾何商](../../sections/log_quotient_separated.tex) を得る。
[二色の五点での対合](../../sections/log_quotient_involution.tex) は 二次錐型も通ることを判定する。

```sh
python3 computations/log_quotient.py
python3 -m unittest discover -s tests -p test_log_quotient.py
PYTHONPATH=computations python3 - <<'PY'
from log_quotient import quad
print(quad(1, -1, 0).expand(), quad(0, 0, 1))
PY
```

四文字の符号付き置換から三つの平方に誘導される全作用、二つの差積の比、
二元を交換する対合と二元を個別に固定する対合の違いを確認する。

### 二次曲線の対から中間楕円曲線と一点へ

Ore の外で、[被約七点の交叉](../../sections/log_elliptic.tex) を
[無限遠二点の差](../../sections/log_elliptic_difference.tex) で分類する。
[第二の冪のグラフ](../../sections/log_elliptic_graph.tex) の上で
[三つの通常二重点](../../sections/log_elliptic_fiber.tex) が非零二捩れになる。

```sh
python3 computations/log_elliptic.py
python3 -m unittest discover -s tests -p test_log_elliptic.py
PYTHONPATH=computations python3 - <<'PY'
from log_elliptic import a, b, c, constants
h, k, d = constants()
print([z.subs({a:1,b:2,c:3}) for z in (h,k,*d)])
PY
```

四次から三次への座標変換、無限遠二点の差を計算する接線、
除外条件と二捩れの両立不能、合流する二点の最初の法方向を検算する。

### 一つの零留数と固定直線

[直線と三固有点](../../sections/log_fixed_line.tex) で
[零留数を許しても一意な四平面](../../sections/log_fixed_line_unique.tex) が得られる。
[幾何商の延長](../../sections/log_fixed_line_space.tex) と
[原点以外の全ての点](../../sections/log_fixed_line_elliptic.tex) を参照。

```sh
python3 computations/log_fixed_line.py
python3 -m unittest discover -s tests -p test_log_fixed_line.py
PYTHONPATH=computations python3 - <<'PY'
from log_fixed_line import arithmetic, differences
for t in [(0,1,2), (0,1,3)]:
    print(t, differences(t), arithmetic(t))
PY
```

対角場の縮約、四次因子の候補、二つの二次曲線が一致する判別式、
三重交叉で検出される等差数列と留数の重複を確認する。

### 二重平面と二つの残る留数

[二重平面の一意性](../../sections/log_double.tex) から
[無標識の圏と留数の比](../../sections/log_double_category.tex) を得る。
[長さ七と固定直線の二種類の極限](../../sections/log_double_scheme.tex) と
[任意の接触次数での特殊化条件](../../sections/log_double_directions.tex) を参照。

```sh
python3 computations/log_double.py
python3 -m unittest discover -s tests -p test_log_double.py
PYTHONPATH=computations python3 - <<'PY'
from log_double import directions, m, n, s
for a in [0, 1, -1, 2]:
    print(a, [v.subs({m: 1, n: a}) for v in directions()])
PY
```

二重平面への分離母数、四一次式の行列式と二つの法座標を確認する。
平面の三係数については七点の値と接方向、留数が零のときの固定因子を照合する。

### 二回の吹上げと可換点の上の曲面

[対数型の二段の吹上げ](../../sections/log_proper.tex) と
[切断と軌道](../../sections/log_proper_section.tex) で作る商は
[分離性に関して極大](../../sections/log_proper_category.tex) となる。
[可換点を覆う曲面](../../sections/log_proper_surface.tex) では
節点三次曲線の非自明な二捩れ点が中心に対応する。

```sh
python3 computations/log_proper.py
python3 -m unittest discover -s tests -p test_log_proper.py
PYTHONPATH=computations python3 - <<'PY'
from log_proper import exceptional
for t in [1, 0, -1]:
    print((1,t), exceptional(1,t))
PY
```

二つの互換の作用と切断の座標を検算し、例外直線を横切る三曲線を別々に求める。

### 二組の合流とフロップの三直線

[二つの二重点の圏への特殊化](../../sections/log_flop.tex) と
[順序付き模型の通常二重点の小解消](../../sections/log_flop_geometry.tex) から
[任意の二類の非分離性](../../sections/log_flop_limits.tex) を得る。

```sh
python3 computations/log_flop.py
python3 -m unittest discover -s tests -p test_log_flop.py
PYTHONPATH=computations python3 - <<'PY'
from log_flop import limits
for a, b in [(0,1), (2,3), (3,-3)]:
    print(limits(a,b))
PY
```

与えた二つの母数に対し、同じ四留数の弧で二通りに対を作り、各極限を照合する。
分割を固定した後は、二組の交換で母数の符号が変わる。

### 三平面の合流と四本の逆フリップ

[三重点ができる弧の必要十分条件](../../sections/log_triple.tex) を
二次の補間で求める。[表示の局所的な一意性](../../sections/log_triple_inverse.tex) と
[四本の曲線の法束と逆フリップ](../../sections/log_triple_flip.tex) を参照。

```sh
python3 computations/log_triple.py
python3 -m unittest discover -s tests -p test_log_triple.py
PYTHONPATH=computations python3 - <<'PY'
from log_triple import interpolation, a, l
for value in [0, 1, 2]:
    print(interpolation()[2].subs({a: 2, l: 8*value}))
PY
```

三つのモーメント、差からの復元、零留数で一次変形を排除する二次項と
二つのチャートでの母数の一致を確認する。

### 固定直線の代わりに三重点を入れる幾何商

[六直線のイデアルからの吹上げ](../../sections/log_second.tex) で
[対数型の切断](../../sections/log_second_additive.tex) を作り、
[四面体型の別の分離的幾何商](../../sections/log_second_category.tex) を得る。

```sh
python3 computations/log_second.py
python3 -m unittest discover -s tests -p test_log_second.py
PYTHONPATH=computations python3 - <<'PY'
from log_second import orders
for i in range(4):
    v = [1]*4
    v[i] = 2
    print(i, orders(v))
PY
```

射影座標の関係、三重点の母数の座標変換と、例外曲線上の四つの除外点に至る弧での位数を照合する。

### 第二の幾何商の端点

[平面で長さ三の二点を持つ圏](../../sections/log_endpoint.tex) と
[同時符号で割ったチャート](../../sections/log_endpoint_chart.tex) を
[三重点の直線の完備化](../../sections/log_endpoint_category.tex) で比較する。

```sh
python3 computations/log_endpoint.py
python3 -m unittest discover -s tests -p test_log_endpoint.py
PYTHONPATH=computations python3 - <<'PY'
from log_endpoint import chart, s, u, v
r, f, a = chart()
print((s**2*f).subs({u: 0, v: 0}))
PY
```

二つの長さ三の点の接触条件と、三根の差から端点の偶次座標へのエタールな変換を確認する。

### 分離的幾何商を持つ全ての開集合

[二組の合流が妨げる退化](../../sections/log_maximal.tex) と
[平面の候補の全点検](../../sections/log_maximal_plane.tex) により
[二つの極大な選択](../../sections/log_maximal_two.tex) で尽くす。
一般の四位置商のファイバーでの軌道次元が、開集合を選ぶ際の制約になる。

```sh
python3 computations/log_maximal.py
python3 -m unittest discover -s tests -p test_log_maximal.py
PYTHONPATH=computations python3 - <<'PY'
from log_maximal import pair
for x, y in [(1,1), (1,3)]:
    for t in [0,2]:
        print(pair(x,y,t))
PY
```

長さ四の二局所型を二組の二重点に分離したときの汎関数を計算し、
固定直線と三重点の二つの母数が同じ弧から独立に指定できることを検算する。

### 二つの商上の曲面と尖点の反標準曲線

[四節点三次の商](../../sections/log_exchange.tex) の
[重み一と三の吹上げ](../../sections/log_exchange_weight.tex) で
[尖点曲線と三次接触](../../sections/log_exchange_cusp.tex) を比較する。

```sh
python3 computations/log_exchange.py
python3 -m unittest discover -s tests -p test_log_exchange.py
PYTHONPATH=computations python3 - <<'PY'
from log_exchange import curve, z, factor
print(factor(curve().subs(z, 0)))
PY
```

三次変換後の基本対称式を求め、消去で生じる直線を除いてから平方完成し、
二次錐上の曲線の尖点と付着点における接触次数を確認する。

### 調和な七点と Legendre 族の節点

[順序付き分岐値と商曲線](../../sections/harmonic_legendre.tex) を
[尖点を持つ反標準曲線](../../sections/harmonic_legendre_cusp.tex) に延ばす。
[節点三次曲線の乗法群](../../sections/harmonic_legendre_order.tex) で三次曲面鉛筆型との交叉を読む。

```sh
python3 computations/harmonic_legendre.py
python3 -m unittest discover -s tests -p test_harmonic_legendre.py
PYTHONPATH=computations python3 - <<'PY'
from harmonic_legendre import cusp
for t in [-3, 0, 1]:
    print(t, cusp(t))
PY
```

二次同種写像、標識の交換、尖点の正規化と節点三次曲線上の印の位数を照合する。

### 指定点と切断群の生成元

[二重被覆上の有理楕円曲面](../../sections/harmonic_surface.tex) で
[指定点の四つの半分](../../sections/harmonic_surface_half.tex) を取り、
[交点格子と切断群](../../sections/harmonic_surface_mw.tex) の指数を求める。

```sh
python3 computations/harmonic_surface.py
python3 -m unittest discover -s tests -p test_harmonic_surface.py
PYTHONPATH=computations python3 - <<'PY'
from harmonic_surface import cartan
print(-cartan(3).inv())
PY
```

有理性を与える切断、接線の三次式、四角形の向かいの成分での補正、
指定点の高さと半分を加えた格子の判別式を検算する。

### Poncelet の二次曲線対と七点の圏

[順序付きの三つの特異元を持つ鉛筆](../../sections/harmonic_poncelet.tex)
から元の圏が戻る。[接線と弦の二つの対合](../../sections/harmonic_poncelet_translation.tex) と
[六角形と特異な二次曲線](../../sections/harmonic_poncelet_boundary.tex) を参照。

```sh
python3 computations/harmonic_poncelet.py
python3 -m unittest discover -s tests -p test_harmonic_poncelet.py
PYTHONPATH=computations python3 - <<'PY'
from harmonic_poncelet import step, h
for i in range(1, 7):
    print(i, step().subs(h, -3)**i)
PY
```

巡回基底での二次曲線の行列式と特異元の階数を確認する。
接する場合には外側を `2xy+z²=0` とし、点 `[-r²/2:1:r]` と同様に定めた
もう一点を結ぶ弦が内側に接する条件を双対二次式で調べる。

### 三次曲面鉛筆型での閉多角形の個数

[零切断との交点数](../../sections/harmonic_polygons.tex) から
[特異値の補正](../../sections/harmonic_polygons_bad.tex) を求め、
[全最小周期の個数](../../sections/harmonic_polygons_count.tex) を得る。
[六角形の六類](../../sections/harmonic_polygons_six.tex) では全て重複度一である。

```sh
python3 computations/harmonic_polygons.py
python3 -m unittest discover -s tests -p test_harmonic_polygons.py
PYTHONPATH=computations python3 - <<'PY'
from harmonic_polygons import hexagons, factor
print(factor(hexagons))
PY
```

三倍の交点条件と二倍の公式を合成し、三角形の因子を外す。
一般の個数は切断の交点重複度を付けて数え、三角形と六角形では重根も検査する。

### Poncelet 作図の最小周期を固定した曲線

[法二の標識と原始ベクトル](../../sections/harmonic_modular.tex)により成分を決め、
[三つの尖点の置換](../../sections/harmonic_modular_genus.tex) から各成分の種数を読む。
[単純接触に延びる点](../../sections/harmonic_modular_tangent.tex) は
偶数周期のとき半周期が特定の二捩れ点になる成分に限られる。

```sh
python3 computations/harmonic_modular.py
python3 -m unittest discover -s tests -p test_harmonic_modular.py
PYTHONPATH=computations python3 - <<'PY'
from harmonic_modular import components
for points, cycles in components(8):
    print(len(points), cycles)
PY
```

三つの置換を直接作り、連結成分の分解、各成分の分岐の寄与を約数和と照合する。
ここでの周期は調和な七点に伴う作図の周期である。

### 実数に固定したときの閉多角形の横断性

[楕円対数の微分](../../sections/harmonic_betti.tex) の回転数を
[節点の乗法座標](../../sections/harmonic_betti_node.tex) で計算する。
[五つの指数の総和](../../sections/harmonic_betti_real.tex) から
[三次曲面鉛筆型での個数](../../sections/harmonic_betti_count.tex) では全周期で重複度を外せる。

```sh
python3 computations/harmonic_betti.py
python3 -m unittest discover -s tests -p test_harmonic_betti.py
PYTHONPATH=computations python3 - <<'PY'
from harmonic_betti import critical, pentagon
print(critical(pentagon))
PY
```

楕円曲面の無限遠の式と三倍・五倍の分割多項式の判別式を検算する。
五倍では零と一を除く有限の分岐値が非実共役の二点である。一般の指数計算は本文による。

### 五点のうち動く分岐値を忘れる

[二つの射影の次数比](../../sections/harmonic_projection.tex) は半周期ごとに同じである。
[開集合に残る尖点](../../sections/harmonic_projection_cusps.tex) と種数を使って
[三点の外で分岐しない場合](../../sections/harmonic_projection_branch.tex) を決める。

```sh
python3 computations/harmonic_projection.py
python3 -m unittest discover -s tests -p test_harmonic_projection.py
PYTHONPATH=computations python3 - <<'PY'
from harmonic_projection import profile
print(profile(6))
PY
```

出力は半周期の印、次数、開集合に入る尖点数、三点の外の分岐値数である。
奇数周期では印がない。

### 六分岐の楕円二重被覆とシータ基底曲線

[四枚の不分岐被覆](../../sections/septic_six_theta.tex)、
[型 (1,1,2) の中での像](../../sections/septic_six_theta_inverse.tex)、
[同型の持上げ](../../sections/septic_six_theta_isom.tex) を参照。

```sh
python3 computations/septic_six_theta.py
python3 -m unittest discover -s tests -p test_septic_six_theta.py
PYTHONPATH=computations python3 - <<'PY'
from septic_six_theta import base_curve
print(base_curve())
PY
```

平面三次曲線 `y²=x³-x` と二次曲線 `y²+x=2` の六交点を二倍写像で引き戻す。
二十四点の被約性、種数と双対偏極の次数を調べる。直交補との整数格子の貼合せは交代形式の基底変換で確かめる。

### 七次の一節点と拡大類

[ノルムの核と貼合せ](../../sections/septic_node_extension.tex)、
[次数二十四の曲線](../../sections/septic_node_extension_curve.tex)、
[印付きの半アーベル多様体との往復](../../sections/septic_node_extension_category.tex) を参照。

```sh
python3 computations/septic_node_extension.py
python3 -m unittest discover -s tests -p test_septic_node_extension.py
PYTHONPATH=computations python3 - <<'PY'
from septic_node_extension import example
print(example())
PY
```

`y²=x³-3x²/2+x` 上の `L=O(4O)`、印 `O,(0,0)` を使う。平行移動は `(1/x,-y/x²)` で、印で消える二固有直線は `x,y` が張る。分岐切断
`y(x²-1)+(20x²-29xy)/6` は印で単純に消え、反不変部分が `xy` の倍数である。
`v=y/x` と `m=x-1/x` を使うと残りの零は六次式で計算でき、`v=1` の二重零は `(2,2)` にある。
局所的には `h²=t²` を二つの分枝に制限して長さ一の差を確かめる。

### 四分岐被覆と型 (1,2) の鉛筆

[四つの基点と積型](../../sections/septic_two_pencil.tex)、
[正規化の埋込み](../../sections/septic_two_pencil_embed.tex)、
[被覆の逆構成](../../sections/septic_two_pencil_inverse.tex) を参照。

```sh
python3 computations/septic_two_pencil.py
python3 -m unittest discover -s tests -p test_septic_two_pencil.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_pencil import dual_kernel
print(dual_kernel())
PY
```

一節点の例と同じ楕円曲線で分岐切断を `y(x²-1)+(11x²-29y²)/12` に替える。
印を交換する平行移動で不変になり、六次式の二重根に当たる二点も交換される。
偏極と双対偏極の二捩れでの像と核は基本因子の座標で比較する。

### 四分岐の鉛筆のKummer曲面

[四元群と超楕円要素](../../sections/septic_two_kummer.tex)、
[鉛筆の節点](../../sections/septic_two_kummer_singular.tex)、
[楕円曲面の特異ファイバーと四切断](../../sections/septic_two_kummer_surface.tex) を参照。

```sh
python3 computations/septic_two_kummer.py
python3 -m unittest discover -s tests -p test_septic_two_kummer.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_kummer import profiles
print(profiles((1, 2)))
PY
```

偏極の核を `0,1,2,3` と書き、加法をビットごとの排他的論理和とする。
主偏極の降下が積となる元を指定し、各切断の成分、分離する切断対の数、交叉行列とEuler数を検算する。

### Kummer楕円曲面の四角形と二次同種写像

[二つの楕円曲線の貼合せ](../../sections/septic_two_split.tex)、
[符号の違う同型のグラフ](../../sections/septic_two_split_graphs.tex)、
[対角上のFricke対合](../../sections/septic_two_split_moduli.tex) を参照。

```sh
python3 computations/septic_two_split.py
python3 -m unittest discover -s tests -p test_septic_two_split.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_split import isogeny
print(isogeny())
PY
```

`y²=x³+ax²+bx` の `(0,0)` による商を代入し、座標 `z=a²/b` での変換 `4z/(z-4)` を調べる。
対角で自己同型の符号を除き、非零二捩れ点を固定する同型の個数を比較する。

### 四本の切断から作る七次の二節点

[十六本の分岐と平方根](../../sections/septic_two_reverse.tex)、
[楕円K3曲面と偏極曲面の往復](../../sections/septic_two_reverse_polarization.tex)、
[一ファイバーと二組の点](../../sections/septic_two_reverse_category.tex) を参照。

```sh
python3 computations/septic_two_reverse.py
python3 -m unittest discover -s tests -p test_septic_two_reverse.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_reverse import support
print(support(5, False), support(5, True))
PY
```

切断とファイバー成分の交叉を組み、切断が通らない成分と四本の切断を抜き出す。
二元関係の長さの制約と重みの合計、二重被覆の縮約による自己交叉の変化を確認する。

### ファイバー上の二捩れ条件と切断の高さ

[四本の切断が与える高さ](../../sections/septic_two_sections.tex)、
[二点の交換と候補数](../../sections/septic_two_sections_quotient.tex) を参照。

```sh
python3 computations/septic_two_sections.py
python3 -m unittest discover -s tests -p test_septic_two_sections.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_sections import bounds
print(list(bounds((1, 2))))
PY
```

零切断とファイバー、各ファイバーの負定値な鎖を使って有理数上で直交射影を計算する。
二倍の切断では零切断との交点を零とした場合の高さとの差から交点数を求める。
`None` は全ての滑らかなファイバーで二捩れとなる場合である。

### 二節点の位置を決める二条件

[超楕円性と分岐切断](../../sections/septic_two_gluing.tex)、
[対称平方上の第二Chern数](../../sections/septic_two_gluing_bundle.tex)、
[非超楕円の場合の長さ二](../../sections/septic_two_gluing_length.tex) を参照。

```sh
python3 computations/septic_two_gluing.py
python3 -m unittest discover -s tests -p test_septic_two_gluing.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_gluing import chern
print(chern())
PY
```

普遍線束を一点で規格化した際の次数と二条件の交叉数を検算する。
`y²=x³+6x²+x` の例では `b=±2` について `d=(y-bx)/(x+1)` と置き、分岐切断 `(y+x)(1-d)²` の反不変部分と二点の零因子を計算する。

### 貼合せの二解の交換と超楕円曲線の例外

[二解の例](../../sections/septic_two_sheets.tex)、
[連結な二重被覆](../../sections/septic_two_sheets_generic.tex)、
[超楕円の場合](../../sections/septic_two_sheets_hyperelliptic.tex) を参照。

```sh
python3 computations/septic_two_sheets.py
python3 -m unittest discover -s tests -p test_septic_two_sheets.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_sheets import exchange
print(exchange(2), exchange(-2))
PY
```

前項の三次曲線で `-τ` が二つの零因子を交換することを両座標で確認する。
超楕円で分岐切断が不変でない場合は最後に残る係数を調べる。

### 二節点での調和条件と一般次数

[節曲線での調和条件](../../sections/septic_two_degree.tex)、
[六交点の横断性](../../sections/septic_two_degree_simple.tex)、
[九つの被覆と十八類](../../sections/septic_two_degree_count.tex) を参照。

```sh
python3 computations/septic_two_degree.py
python3 -m unittest discover -s tests -p test_septic_two_degree.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_degree import harmonic
print(harmonic((0, 1), (1, 0), (1, 2), (-3, 6)))
PY
```

特異ファイバー上の二乗の貼合せを斉次座標で検算する。
六交点の単純性は本文で示し、その後の自由な平行移動の軌道を数える。

### 二節点の拡大類と双接線

[標準因子の条件](../../sections/septic_two_bitangents.tex)、
[平面四次と十二対](../../sections/septic_two_bitangents_plane.tex)、
[超楕円からの種数二の商](../../sections/septic_two_bitangents_hyperelliptic.tex) を参照。

```sh
python3 computations/septic_two_bitangents.py
python3 -m unittest discover -s tests -p test_septic_two_bitangents.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_bitangents import lines, involution_counts
print([involution_counts(m) for m in lines()])
PY
```

Fermat 四次で二点に接する十六本と四重接線十二本を式に代入し、
第三座標を反転したときの固定と交換を数える。二枝が接する場合の二次項も検算する。

### 拡大類の四通りの半分と七つの複比

[二節点での逆像](../../sections/septic_two_halves.tex)、
[平行移動の制限](../../sections/septic_two_halves_maps.tex)、
[七つの複比](../../sections/septic_two_halves_ratio.tex) を参照。

```sh
python3 computations/septic_two_halves.py
python3 -m unittest discover -s tests -p test_septic_two_halves.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_halves import orbit, quotient
print(quotient(orbit(8, (1, 0)), (17, 1), 101))
PY
```

四分岐値の像を順に無限遠点、零、一、複比に正規化する。四元群の各軌道と
商写像のファイバーの一致を小さな素体で検算する。無限遠点や固定点も含む。

### 二節点の七次の圏を半アーベル多様体から復元する

[貼合せの三つの評価](../../sections/septic_two_torelli.tex)、
[七複比の分離](../../sections/septic_two_torelli_example.tex)、
[一般の十八類の識別](../../sections/septic_two_torelli_inverse.tex) を参照。

```sh
python3 computations/septic_two_torelli.py
python3 -m unittest discover -s tests -p test_septic_two_torelli.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_torelli import seven
print(len(set(seven())))
PY
```

法 101 で分岐値、印の一意性、貼合せの三評価と行列式、七値の分離を確認する。
微分は楕円曲線の方程式に沿って取る。標数零への持上げと開条件の証明は本文にある。

### 射影直線の二つの三点集合と型 (1,2) の曲面

[動く完全系の複比](../../sections/septic_two_triples.tex)、
[七点から四分岐被覆へ](../../sections/septic_two_triples_cover.tex)、
[二つの三点集合から偏極曲面へ](../../sections/septic_two_triples_surface.tex) を参照。

```sh
python3 computations/septic_two_triples.py
python3 -m unittest discover -s tests -p test_septic_two_triples.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_triples import reconstruct
print(reconstruct([(1, 45), (2, 74), (8, 45)]))
PY
```

二組の三点集合の重なりと動く点の所属の七通りを取る。法 101 の楕円曲線の
全有理点で複比の式を検算し、三点の持上げの符号と順序を変えたときの同型を確かめる。

### 九つの印付き被覆に作用する二つの対称群

[三対の交換](../../sections/septic_two_grid.tex)、
[重なりと一母数](../../sections/septic_two_grid_overlap.tex)、
[九枚のモノドロミー](../../sections/septic_two_grid_monodromy.tex) を参照。

```sh
python3 computations/septic_two_grid.py
python3 -m unittest discover -s tests -p test_septic_two_grid.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_grid import candidates
print(sorted(candidates({0, 1, 3}, {7, 12, 20})))
PY
```

二対を交換する射影対合を有理数上で計算する。有限候補と一母数族の組数は
配置の自己同型で割る前の数である。二つの三点集合の置換の積作用も点検する。

### 双対偏極と三点集合の交換

[正規化での二次微分](../../sections/septic_two_duality.tex)、
[双対側の超楕円要素](../../sections/septic_two_duality_cover.tex)、
[和と差](../../sections/septic_two_duality_addition.tex)、
[二組の交換](../../sections/septic_two_duality_swap.tex) を参照。

```sh
python3 computations/septic_two_duality.py
python3 -m unittest discover -s tests -p test_septic_two_duality.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_duality import multiplicities
print(multiplicities((1, -1, 2, -2)))
PY
```

二枝の二次微分の係数と、四次式の楕円曲線で二次式のグラフを使って
得る残余交点の複比を記号計算する。二点ずつの一致を含む例も調べる。

### 貼合せの二解を交換する楕円曲線の反転

[三係数と加法](../../sections/septic_two_gluing_class.tex)、
[種数二の曲線](../../sections/septic_two_gluing_class_curve.tex)、
[圏と楕円曲線の平方](../../sections/septic_two_gluing_class_kummer.tex) を参照。

```sh
python3 computations/septic_two_gluing_class.py
python3 -m unittest discover -s tests -p test_septic_two_gluing_class.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_gluing_class import point_check
print(point_check())
PY
```

原点での極を払って三係数を求め、楕円曲線の式で加法の恒等式を簡約する。
法 101 の例でも貼合せの線束と分岐の平方根の差を照合する。

### 九つの独立な交換と十八類のモノドロミー

[縦座標の比](../../sections/septic_two_monodromy.tex)、
[九つの因子](../../sections/septic_two_monodromy_divisors.tex)、
[十八類の置換群](../../sections/septic_two_monodromy_group.tex) を参照。

```sh
python3 computations/septic_two_monodromy.py
python3 -m unittest discover -s tests -p test_septic_two_monodromy.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_monodromy import divisors
print(divisors().det())
PY
```

一般座標で平方類を表す有理関数を照合し、九つの因子の位数を法二で求める。
順序を付けた配置空間で行列が単位行列になることを検算する。

### 偏極曲面から三点集合への自己同型の制限

[持上げ](../../sections/septic_two_symmetry.tex)、
[共通点の符号](../../sections/septic_two_symmetry_signs.tex)、
[反交換する対合](../../sections/septic_two_symmetry_kernel.tex) を参照。

```sh
python3 computations/septic_two_symmetry.py
python3 -m unittest discover -s tests -p test_septic_two_symmetry.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_symmetry import center
print(center(3))
PY
```

二重互換と反転で許される符号を列挙する。関係式で各生成元を順番に並べるときの
交換数から乗法を計算し、核の位数と中心を確認する。

### 二組の三点の粗モジュライと自己双対性

[二重剰余類と有理性](../../sections/septic_two_self_dual.tex)、
[自己双対な曲面と孤立点](../../sections/septic_two_self_dual_locus.tex)、
[二つのFricke固定点](../../sections/septic_two_self_dual_fricke.tex) を参照。

```sh
python3 computations/septic_two_self_dual.py
python3 -m unittest discover -s tests -p test_septic_two_self_dual.py
PYTHONPATH=computations python3 - <<'PY'
from septic_two_self_dual import fixed_points
print(fixed_points())
PY
```

対合で入れ替わる二組の三点で安定化群が自明な例、対称式への逆数の作用、
楕円曲線の商の式、固定点の j 不変量を確認する。

### 三節点の正規化と相補楕円曲線

[位数四の部分群](../../sections/septic_three_complement.tex)、
[双対Prymの二捩れ点](../../sections/septic_three_complement_dual.tex)、
[節点の位置の逆像](../../sections/septic_three_complement_inverse.tex) を参照。

```sh
python3 computations/septic_three_complement.py
python3 -m unittest discover -s tests -p test_septic_three_complement.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_complement import exceptional
print(exceptional())
PY
```

二つの楕円商、二倍写像、特別な j 不変量での因数分解を確認する。
拡大類が零となる場合も本文の逆像に含まれる。

### 三節点の貼合せを切る二つの二次式

[四つの解](../../sections/septic_three_gluing.tex)、
[例外と被約な零因子](../../sections/septic_three_gluing_special.tex)、
[四次被覆と圏の分類](../../sections/septic_three_gluing_family.tex) を参照。

```sh
python3 computations/septic_three_gluing.py
python3 -m unittest discover -s tests -p test_septic_three_gluing.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_gluing import discriminants
print(discriminants())
PY
```

一般の線束と例外二種の条件を元の式で確認する。二つの三次式の
判別式が同時に零になるのは、楕円曲線が特異な場合に限られる。

### 三節点の貼合せと巡回四次同種写像

[二つの平方根](../../sections/septic_three_isogeny.tex)、
[双対の核](../../sections/septic_three_isogeny_kernel.tex)、
[反転商の二次曲線](../../sections/septic_three_isogeny_quotient.tex) を参照。

```sh
python3 computations/septic_three_isogeny.py
python3 -m unittest discover -s tests -p test_septic_three_isogeny.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_isogeny import dual
print(dual())
PY
```

二つの二分岐の組、被覆変換の位数と二倍写像の分解を確認する。
位数四の部分群の生成元は中間曲線で同じ点に移る。反転商の有理表示も検算する。

### 三点を除いた射影直線の上の圏

[三つの横座標](../../sections/septic_three_line.tex)、
[実際の合流](../../sections/septic_three_line_collision.tex)、
[三節点の全許容範囲](../../sections/septic_three_line_open.tex) を参照。

```sh
python3 computations/septic_three_line.py
python3 -m unittest discover -s tests -p test_septic_three_line.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_line import cubic, x, d, v
print(cubic(x, d, v).expand().collect(x))
PY
```

第三対称積から反転商へ押し出して得る三次式を計算する。
判別式の二因子、終結式、二因子が同時に消える場合の二重根と三重根も調べる。

### 三節点の半アーベルPrymの復元

[次数八の曲線](../../sections/septic_three_torelli.tex)、
[印を検出する因子](../../sections/septic_three_torelli_mark.tex)、
[全ての相補曲線での一般の一意性](../../sections/septic_three_torelli_inverse.tex) を参照。

```sh
python3 computations/septic_three_torelli.py
python3 -m unittest discover -s tests -p test_septic_three_torelli.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_torelli import extension_form, v, Y
import sympy as sp
print(sp.factor(extension_form(5).coeff(Y, 3)))
PY
```

横座標を二倍写像で押し出した二元三次式を作る。
無限遠での微分、零を含む超平面の引戻し、そこから印を復元する係数を調べる。

### 三節点の全体での有限例外

[二組の終結式](../../sections/septic_three_embedding.tex) と
[三曲線の分離](../../sections/septic_three_embedding_finite.tex) を参照。

```sh
python3 computations/septic_three_embedding.py
python3 -m unittest discover -s tests -p test_septic_three_embedding.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_embedding import coefficients, v
print([x.coeff(v, 8) for x in coefficients(0)])
PY
```

標数101、分岐値 0,1,5,∞ で二つの印を選ぶ。
同じ印の場合は対角で割り、接線を含めて調べる。
二組の終結式の最大公約数と無限遠での像から全ての点対の分離を確認する。

### 拡大類の符号と順序を持つ曲線

[四十八次被覆](../../sections/septic_three_signed.tex)、
[七分岐値](../../sections/septic_three_signed_branch.tex) と
[分岐値の合流](../../sections/septic_three_signed_special.tex) を参照。

```sh
python3 computations/septic_three_signed.py
python3 -m unittest discover -s tests -p test_septic_three_signed.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_signed import genus
print(genus([2]*7), genus([2]*4+[6]))
PY
```

三次式を傾きの二次式として読んだ判別式と、三根における平方根の中身の積を求める。
二つずつ分岐が重なる場合の接線と慣性指数から種数の変化を確かめる。

### 三節点の曲線と同種写像

[平行移動の排除](../../sections/septic_three_rigidity.tex)、
[符号付き置換群の極大性](../../sections/septic_three_rigidity_group.tex)、
[共通の像からの復元](../../sections/septic_three_rigidity_curve.tex) を参照。

```sh
python3 computations/septic_three_rigidity.py
python3 -m unittest discover -s tests -p test_septic_three_rigidity.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_rigidity import invariants
print(invariants())
PY
```

直交行列の半整数成分の制限、二種類の鏡映の共役類、
分岐値の二つの平均と積からの母数復元を確認する。

### 三節点で基底を忘れた半アーベル群

[群準同型の条件](../../sections/septic_three_unmarked.tex)、
[同種類からの復元](../../sections/septic_three_unmarked_isogenous.tex)、
[多様体の自己同型](../../sections/septic_three_unmarked_variety.tex) と
[基底付きでも一致する二点](../../sections/septic_three_unmarked_exception.tex) を参照。

```sh
python3 computations/septic_three_unmarked.py
python3 -m unittest discover -s tests -p test_septic_three_unmarked.py
PYTHONPATH=computations python3 - <<'PY'
from septic_three_unmarked import p, repeated
import sympy as sp
print(sp.factor(repeated(p)-repeated(-p)))
PY
```

前半の定理は貼合せの傾きが印の母数上で超越的な場合を扱う。
後半の例で三次式の因数分解と二倍写像を検算する。
二つの許容な傾きで、無限遠に一根を持つ同じ二元三次式が戻る。

### 判別四次のGauss写像と平方根

[既存の型別の分類](../../sections/reflection_quartic_image.tex) に対して、[接錐](../../sections/reflection_gauss.tex) と [接平面のグラフの正規化上の直線束](../../sections/reflection_gauss_graph.tex) を全ての型で使う。[余核の復元](../../sections/reflection_gauss_push.tex) には、二重曲線の一般点で二つの核の極限が独立であることが効く。逆に [偏微分の導手と完全対](../../sections/reflection_gauss_pairing.tex) から [対称な一次分解](../../sections/reflection_gauss_linear.tex) を作り、[接錐上での判定](../../sections/reflection_gauss_test.tex) を経て [全域の往復](../../sections/reflection_gauss_inverse.tex) を得る。平方根の同型類を使い、二乗の自明化の選択は不要である。

```sh
python3 computations/reflection_gauss.py
python3 -m unittest discover -s tests -p test_reflection_gauss.py
python3 - <<'PY'
from computations.reflection_gauss import tangent_net
m,n=tangent_net()
print(n.det().expand())
PY
```

三次錐の例は既存の計算を使う。同じ判別式の同じ点で、Gauss写像の値と、三つの表示での核の値を比べる。最後の例は基点を持つ系で、三重点の射影接錐が節点を持ち、そこで一次部分の余階数が1になる。

### 楕円四次の族の極因子

[一般の鉛筆の四交点](../../sections/reflection_line_j.tex) から得る j 不変量の [極因子](../../sections/reflection_line_j_divisor.tex) は直線の空間で十二次である。[余法線が与える旗](../../sections/reflection_line_j_contact.tex) の第一因子と [平面成分の回収](../../sections/reflection_line_j_planes.tex) を使う。[二族の交換](../../sections/reflection_line_j_dual.tex) は四平面の場合に限る。[圏の復元](../../sections/reflection_line_j_inverse.tex) には平面と滑らかな三次曲線の錐の場合だけ交線の非零二捩れを加える。

```sh
python3 computations/reflection_line_j.py
python3 -m unittest discover -s tests -p test_reflection_line_j.py
python3 - <<'PY'
import sympy as sp
from computations.reflection_line_j import tetrahedron, invariants
print(sp.factor(invariants(tetrahedron(*sp.symbols("a b c d"))[0])[-1]))
PY
```

二根が一般の接触で合流する場合と交叉する二枝に対応する場合を比べる。四面体の六つの稜の条件は一つの座標図では一つが単元となり、残る五つが二乗で現れる。双対図でも不変量は一致する。

### 特異繊維のある被約三次元多様体

[特異繊維の軌跡と埋込みの一意性](../../sections/reflection_line_reduced.tex) は型 (2,d) の完全交叉で d が6以上であることを使う。極の重複度を忘れると、直線の空間の双対により接線の因子が二重曲線に交わる直線の因子に移る可能性がある。[双対曲線と錐](../../sections/reflection_line_reduced_cone.tex) で残る候補を [二次曲線と二直線](../../sections/reflection_line_reduced_conic.tex) で除く。[二族の交換](../../sections/reflection_line_reduced_dual.tex) は四平面の場合だけで、[抽象スキームと必要な印](../../sections/reflection_line_reduced_inverse.tex) から圏が戻る。

```sh
python3 computations/reflection_line_reduced.py
python3 -m unittest discover -s tests -p test_reflection_line_reduced.py
python3 - <<'PY'
from computations.reflection_line_reduced import polynomial
print(polynomial(6),polynomial(12))
PY
```

接触平面での三重接触による尖点、二次錐の双対二次曲線と二直線の張る平面、一次式・二次式の次元とHilbert多項式を検算する。

### 点対と二成分の選択

[Hilbert多項式による平面二次曲線](../../sections/reflection_family_components.tex) の相対Hilbertスキームは [点対スキーム上の射影平面束](../../sections/reflection_family_components_pairs.tex) である。二次曲面の [極大平面上の切断](../../sections/reflection_family_components_sections.tex) で点対を復元する。二重曲線上の [二成分の選択](../../sections/reflection_family_components_cover.tex) は [例外の非零二捩れと純平方の被覆](../../sections/reflection_family_components_mark.tex) を与える。[特異繊維の被約軌跡の導来圏](../../sections/reflection_family_components_derived.tex) からも軌跡の標準環が戻る。

```sh
python3 computations/reflection_family_components.py
python3 -m unittest discover -s tests -p test_reflection_family_components.py
python3 - <<'PY'
from computations.reflection_family_components import residual
print(residual(5),residual(5,True))
PY
```

二平面の場合と重なる場合で、片方の一次式を掛けて二次曲線の残余を確かめる。三つの数は二次曲線の座標環の指定次数の次元、乗法の階数、完全交叉の次の次数の次元である。二次被覆には二項二次式の二因子の外積を使う。

### 二次曲線の族の射の上の全ての圏

[十点配置の復元](../../sections/reflection_ten_conics.tex) と [節点を固定した四次の全族](../../sections/reflection_ten_conics_family.tex) により、相対Hilbertスキームの射の上の全ての圏を求める。[K3曲面の三つの四次表示](../../sections/reflection_ten_conics_surface.tex) で [自由度を測る因子](../../sections/reflection_ten_conics_lines.tex) を求め、[五面体と二つの鉛筆](../../sections/reflection_ten_conics_small.tex) と [二つの三角形](../../sections/reflection_ten_conics_triangles.tex) を区別する。[十節点の全表](../../sections/reflection_ten_conics_fibers.tex) では十一配置で一意、二配置で一次元、一配置で四次元となる。

```sh
python3 computations/reflection_ten_conics.py
python3 -m unittest discover -s tests -p test_reflection_ten_conics.py
python3 - <<'PY'
from computations.reflection_ten_conics import configuration, fiber_dimension, rows
print([(name,len(v)) for name,v in rows() if fiber_dimension(configuration(v))==1])
PY
```

既存の十四配置の表から直接、三つ組の交わりと交点行列を検算する。五面体では十点での四次式の偏微分を評価して階数30を確認する。一次元の二配置は同じ十点を持つ四次曲面の鉛筆を与える。

### 八点の二点同時移動と位数六

[定理](../../sections/octad_coupled.tex) は二点を結ぶ直線からの六点の射影が相異なり、二点に周期を足しても六点と衝突しないときに適用する。[逆向きで必要な全射](../../sections/octad_coupled_heart.tex) と [周期降下](../../sections/octad_coupled_period.tex) を参照。独立稿 [octads](../../papers/octads.tex) の末尾の二つの圏は同値になる。

```sh
python3 computations/octad_coupled.py
python3 -m unittest discover -s tests -p test_octad_coupled.py
python3 - <<'PY'
from computations.octad_coupled import joined_planes, evaluation
assert joined_planes(5) == 4
print(evaluation(True, 5), evaluation(False, 5))
PY
```

直交三根と十五分割、位数六の例外の行列式と階数は整数で検算する。貼合せと二余核は節点曲線の乗法群で位数六の例を素数1009で還元して検査する。一次から四次でそれぞれ (3,2,1,0), (2,3,2,0)。この標本から一般の消滅を推論しない。有限降下の元の証明書は [独立稿の計算](../octad_descent.py) にある。

### 四点同時移動と高さ二の根

[二組を保つ例外列](../../sections/octad_double.tex) と [その心](../../sections/octad_double_heart.tex) を使う。[高さ二の根](../../sections/octad_double_conic.tex) は六点を通る二次曲線から作る。[九族の表](../../sections/octad_double_walls.tex) の番号は [独立稿の十一族](../octad_descent.py) の記載順。

```sh
python3 computations/octad_double.py
python3 -m unittest discover -s tests -p test_octad_double.py
python3 - <<'PY'
from computations.octad_double import CERTIFICATES, certify
print([(i, certify(i)[0]) for i in CERTIFICATES])
PY
```

変換の三分割、正係数関係、非負整数解と合同式を整数と有理数で検算する。節点曲線の標本で、一組の射影が一致した場合の二余核と、平面三次の六点を切る二次曲線を素数1009で検査する。位数二と四では全被約配置を扱える。第六、十一族は位数三である。

### 位数三の三角形と整な曲線での全周期

[二つの星形の例外列](../../sections/octad_triangle.tex)、[平面の二次変換](../../sections/octad_triangle_arrows.tex)、[二つの平面三次の積の核](../../sections/octad_triangle_plane.tex) を使う。[降下の結論](../../sections/octad_triangle_period.tex) で整な四次曲線における八点稿の位数制限が外れる。

```sh
python3 computations/octad_triangle.py
python3 -m unittest discover -s tests -p test_octad_triangle.py
python3 - <<'PY'
from computations.octad_triangle import fermat, walls
x = fermat(moved=True)
print(walls(x), walls(x[[0, 1, 2, 3, 6, 7, 4, 5]]))
PY
```

数値作用と壁の核は厳密計算。第六族は節点曲線、第十一族はFermat三次の変曲点九つから一点を除いた標本を素数1009で用いた。移動後に周期が反転するので、二組の添字の巡回順をどちらも逆にすると元の壁の番号に戻る。四つの平面の二次曲線、積の核と射の非消滅、四次で消える二種類の余核を検査する。

### 八点の圏に付随する平面四次と直線

[弱del Pezzo曲面の制限](../../sections/octad_del_pezzo.tex) を使い、[平面四次と直線への対応](../../sections/octad_del_pezzo_mark.tex) を得る。位数を固定して [三十六の部分系](../../sections/octad_del_pezzo_lift.tex) を判定する。滑らかな分岐四次で [七点の圏と八点の圏の二つの印](../../sections/octad_del_pezzo_line.tex) は独立に動く。

```sh
python3 computations/octad_del_pezzo.py
python3 -m unittest discover -s tests -p test_octad_del_pezzo.py
python3 - <<'PY'
from computations.octad_del_pezzo import mark_count, transvections
print([(m, mark_count(m), transvections(m)) for m in (2, 3, 4, 6, 12)])
PY
```

根格子の七生成元の等長性と全63対の次数、八文字の22分割で持上げの合同式、基本変換の原始ベクトル上の軌道を点検する。全ての位数での主張は整数計算の一般式と局所的な消滅サイクルの証明による。

### 分岐四次の特異点と許される印

[47 軌道](../../sections/octad_branch_types.tex) を用い、八点の圏の [実現条件](../../sections/octad_branch_types_result.tex) を特異点の型で記述した。位数二で二つの A3 がある場合と位数四で A7 がある場合には [二つの二次曲線が切る二捩れ](../../sections/octad_branch_types_conics.tex) を使う。横断直線上で残る印の空間は [判別式の比の巡回被覆](../../sections/octad_branch_types_cover.tex) で、平面の自己同型で割る前に有理である。

```sh
python3 computations/octad_branch_types.py
python3 -m unittest discover -s tests -p test_octad_branch_types.py
python3 - <<'PY'
from computations.octad_branch_types import ROOTS, REFLECT
assert len(ROOTS)==63 and all(all(w[w[i]]==i for i in range(63)) for w in REFLECT)
print(len(REFLECT))
PY
```

根を符号で同一視したときの反射で閉じた 107911 集合の軌道を数える。表には曲面で実現しない部分系も含む。
