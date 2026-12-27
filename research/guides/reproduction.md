# 対象を選ぶ再現ガイド

2026-12-23 / 現行版。

研究の実行状態は `research/STATE.json` に従う。コマンドの記載は実行済み・数学的検証済みを意味しない。全検算を毎回の起動条件にせず、対象の主張・入力・仮定に関係するものを選ぶ。

## 添字保持族の復元と通常表示

[節点と尖点の逆判定](sklyanin-boundary.md)で、有限安定群の境界への所属と有理同型行列を調べる。

[純平方 AS 商の多項式表示](sklyanin-model.md)で全商点の代表を作り、節点と尖点も検算する。

[二射影の不変式と周期](sklyanin-invariants.md)で商座標、代表の被覆次数と境界を照合する。

[六関係からの純平方安定域の認識](sklyanin-edge.md)で両射影の所属検査と二つの鉛筆の方程式を再現する。

[固定楕円グラフの四つの商](sklyanin-pencils.md)で位数4を含む二つの鉛筆と、幾何的周期と有理周期が異なる例を検算する。

[対称化できる辺の位数5](cyclic-five.md)では点対を選ばず母数、全射影群と通常表示の数を求める。[位数7と8](symmetric-high-orders.md)では全所属と中山位数も検算する。[位数6](symmetric-order-six.md)では三行と各端点を調べ、位数5との重複も復元する。

[全射影同型と定義体](edge-etale.md)では、安定群が有限なら全ての同型を一つの分離多項式で求める。[一評価が単射のとき](edge-spectrum.md)には消去を省ける。[切断の跡随伴](edge-adjoint.md)で共役の候補を絞る。

[印のない二辺の比較](edge-comparison.md)で別々の剰余体を使う入力の添字保持同型と最小周期を判定する。[起点を変えた比較](edge-shifts.md)は四つの移動量を調べ、整節点四次では同型の剰余体と有理周期も求める。[奇数移動の全同型](edge-odd.md)は有限群で一移動から通常の六関係を出す。[二移動の全同型](edge-opposite.md)は交互に繰り返す六関係と各周期の最小次数も求める。[周期2構造の同型類](edge-two-classes.md)で通常表示の二乗と入れ替えを調べる。[安定多角形](edge-polygons.md)では通常表示の実現体と両方の六関係も求める。[巡回五次の実現体](cyclic-unmarked.md)では枠を外した最小次数と六関係を求める。[通常同型類と剰余体](edge-classes.md)はその軌道と入力の二枠を保つ表示の最小拡大次数を求める。

[任意の一辺のAS判定と補完](edge-completion.md)は印のない六関係を扱い、必要なら点の剰余体で四移動を求める。[外枠と補完の最小次数](edge-outer.md)では有理数体への降下を判定する。[一枠・二枠と標識](walsh-frame-indices.md)は指定後の最小次数と有理係数の非分裂例を扱う。

[有限辺のAS補完と全所属](finite-completion.md)を六関係だけから判定する。

[点対を指定しない有限切断](edge-sites.md)で六関係から点対と局所層を求める。

[一辺の四移動と補完](edge-transport.md)で指定した任意の点対から全次数判定と四窓の復元を行う。

[十七成分の有理曲線と最短鎖](as-connections.md)で指定点を含む最少本数と周期1の接点を決める。

[楕円四成分の一辺の逆表示](elliptic-inverse.md)は未知の六平面から所属、反復と同型を判定する。

[楕円四成分の開座標](elliptic-charts.md)で両符号と分裂・非分裂の通常代表を与え、係数体上で比較する。

[複比六直線型の二段の比較](eighth-comparison.md)で通常入力間の添字付き同型と通常同型を決め、指標と基底変換を復元する。

[例外三類の通常形式](split-forms.md)で通常入力の復元と二次・巡回拡大からの降下を検算する。
[調和六直線型の通常形式](mixed-forms.md)では単独文字の順序を使って通常同型と添字付き同型を比較する。

[三つの例外類の通常表示](split-graded.md)で六関係と中山を構成し、通常同型・右twistを比較する。

[一辺からの三成分の判定](split-inverse.md)で交点、周期、固定軌道の特殊化と二平面を区別する体を求める。

[二平面分解の三成分](split-representatives.md)で同型類の座標から四窓と一辺を作り、正則な境界と有理被覆を検算する。

[負交換の代表と定義体](negative-descent.md)で有理商の値、二次体のノルムと四次での代表を検算する。

[双楕円七次曲線型の全域](septic-inverse.md)で六関係と幾何学的な同型類の座標を相互に変換し、全特殊化を列挙する。

[双楕円七次曲線型の五座標](septic-rational.md)で二つの有理点と順序を忘れた周期、降下を検算する。

[二つの中心印と六重交叉](sixfold-graded.md)で全通常表示と右twist、五類の通常同型判定を検算する。

[反転型の一印と可換代数](reflection-frobenius.md)で六つの型の復元、十四母数の微分、ソクルでのAS判定と二中心印への変換を検算する。

[二切断の六つの有理横断族](component-charts.md)で基点の正則性、成分の分離、一辺の微分を検算する。

[部分跡と一辺](indexed-comparison.md)で有理入力の添字保持同型と最小周期を判定し、二成分での行列環の生成を検算する。

[固定接平面の三次式](fixed-cubics.md)で有限辺の高位数候補を反対階数によらず排除できる。
[任意の接写像](fixed-tangent-monodromy.md)で非有限辺を含む三次核の二分法と純四次への適用を検算する。
[有限辺被覆の仮定と四色の加法表示](nine-additive.md)で、局所四型、三部の色、射影配置の八閉路を検算する。
[二窓の延長](two-windows.md)で辺の有限性の組合せと対辺の階数を照合する。
[交叉検算](incidence.md)で全分解と最小所属条件を照合する。[各層の有理点](incidence-fields.md)で所属と周期を指定した代表を検算する。
[反転と中心](reflection-center.md)で30節点四次三様体型との交叉の全次数の対角形と中心からの逆判定を調べる。
[四次中心のEuler判定](klein-euler.md)で第二補完の三つの関数体を扱う。
[片側直交](long-contact.md)では六次式の高次消滅で切断を縮約する。
[有限辺の一般被約性](long-small.md)の別証明で比を一括して扱う。
[長い印の六次式](long-sextic.md)で三段目の行列式と四錐を検算する。
[30節点四次三様体型の分岐因子](double-walsh.md)で所属・中心商・十八点を検算する。
[四辺の単純分岐](double-discriminant.md)で長さ二の印の定数項と判別式を検算する。
[平面印の双線型方程式](plane-incidence.md)で非曲線状部分の次元を調べる。
[通常像の閉包](ordinary-boundary.md)で四行の判定と七変形を確認する。
[商点を固定した周期](fiber-period.md)で三成分と一軌道の整除性を調べる。
[六次の直線軌道](sextic-lines.md)で被覆の二経路を照合する。
[周期の特殊化の全組](period-jumps.md)で反転付き重複の十六指標を検算する。
[有限な閉代表と量子商](finite-period.md)で周期が跳ぶ台を検算する。
[通常像の非閉性](ribbon-boundary.md)で混合対合の変形と巡回式を検算する。
[七次の通常成分](septic-images.md)で三十九成分と像の合流を検算する。
[点列中の完備曲線](complete-path-curve.md)で正次元の全点判定を検算する。
[中心の平面と補直線](central-plane-line.md)で方向の選択と量子点の全層を検算する。
[中央対合と中心方向](central-direction.md)で三例の全始点と無限商の次元を検算する。
[周期一と周期二の全接触](walsh-period-incidence.md)で平行移動核と二指標を検算する。
[通常像と反転の交叉](walsh-period-one.md)で二指数の全28組と二反転の五軌道を検算する。
[Walsh単独の最小周期二](walsh-period-two.md)で全交叉表と二法線の指標を検算する。
[楕円八次被覆型と30節点四次三様体型の共通境界](graded-contact.md)で節点四配置の鉛筆と混合指標を検算する。
[通常表示での閉路の障害](graded-cycle.md)で二つの両負の直線への作用を検算する。
[有限安定群の最大値](sharp-stabilizer.md)で二十点の全置換群と通常五類を検算する。
[六次の三次生成と七次検出](sextic-cubics.md)で、行列式の展開、二次曲面、Hilbert分子とChern類を検算する。[共通方向が一つの全表示](single-direction.md)では二切断・第一辺・一移動を再計算する。[同時零二方向](two-base-directions.md)では例外階数と軸の作用、[二方向の指数](cubic-exponents.md)では四表示と十五例を照合する。[相反型の通常表示](coprime-cubics.md)と[二方向型の作用](cubic-direction-action.md)で全ての残る周期を判定する。

[多項式窓の六枝](poisson-etale.md)では一般安定群と、商で局所化する前後の通常成分を比較する。[支配と例外](graded-dominance.md)で母数変更と法接作用を検算する。[中山の共鳴面と方向](spectrum-surfaces.md)では巡回ブロックと指標を照合する。[三つの一母数方向](spectral-pairs.md)では二符号と三次テンソルの43行を検算する。[二平面の全方向](split-spectrum.md)では部分転置と符号の同一視を確認する。[中央二重と定スペクトル](stationary-spectra.md)では八方向の最後の式と一定の場合の候補を検算する。[単純スペクトルと重複固有値](simple-stationary.md)では全51支持の消去と位数16、8の二文字・三文字の検査を行う。[位数12](twelfth-skew.md)では二切断と四極限、鉛筆の行列式を検算する。[対称切断](symmetric-pencil.md)では位数3と6の反対核と正次元辺を検算する。[位数3の全数](third-binary.md)では両切断と単冪極限、三次元数を検算する。[位数6の二曲線](sixth-cross.md)で全点の反転・Walsh交叉を認証する。[二平方の四族](sixth-diagonal.md)では等方族と三つの有限辺を検算する。[位数四の三固有値と三重根](fourth-three-values.md)では群環と奇数切断を検算する。[位数四の二平面](fourth-balanced.md)では交代切断の両階数と変形を検算する。[片側純と三重符号](fourth-single-pure.md)では二鎖と純反転四乗の八類を照合する。[補方向の消去](signed-triples.md)では三つの主小行列と二追加軌道の同型を確かめる。
[二対二符号の単冪](sign-unipotent.md)と[四元群](sign-klein.md)で変形、通常ファイバーと全置換を照合する。
[可逆鉛筆](sign-pencil-fibres.md)で例外曲線、捩れ、Walsh変換を照合する。
[SS1](sign-ss-fibres.md)で二次双対、二切断の共変量、全置換、SI4との合流を照合する。
[TD1](sign-td-fibres.md)で共通双対、全ずらし、原始四乗根、平方因子との合流を照合する。
[一般化Weyl](sign-weyl.md)と[平方因子の割線](sign-square-secant.md)で巡回・逆捻り、交叉と評価の小行列式、共変量と全添字群を照合する。
[接線と成分判定](sign-square-tangent.md)で六関係、逆捻り、二切断のSchur微分と例外曲線上の階数を照合する。
[SI4](sign-si.md)で二切断の共変量、例外曲線での分離、四操作の全係数を照合する。
[SI4通常逆像](sign-si-roots.md)で追加列の作用、巡回倍率、非対角の無限小群の小行列式を検算する。
[SI4のOre因子](sign-si-ore.md)で非対角微分と共鳴表の二つの比を検算する。
[通常成分と周期別の母数](graded-source-totals.md)で固定版の一般族表を再集計する。
[割線と一交換子](graded-chord.md)で次数分割、節点環の置換、三標識の例を検算する。

[量子点の十五枝と二移動](half-quantum.md)で位数4を必要とする台を検査する。

[一移動の線型上界](formal-sixteen.md)と[二移動の五十検査](half-bound.md)は非被約な完備局所基底でも使える。

[長さ三・四の検算、二対合と中山位数](family-descent.md)を使う。

## 共鳴二切断の完備環

[混合次数、十三文字、四つの持ち上げ](resonant-artin.md)を検査する。

## 共鳴の交叉と全軌道の射影

[初期式、イデアル、重複度の検算](resonant-schemes.md)を使う。

## 四元群の二重被覆と証明の依存関係

[二点の有理係数と証明の接続](proof-links.md)で全256係数、二次式の符号、階数10から一般点への移行と証明先の抽出を点検する。

## Walsh表示の反対切断

[通常ファイバーの全列挙](walsh-fiber-check.md)で射影共役、線型中山、右twist、母数の符号変更と合流先を照合する。

[逆テンソルと例外安定群](walsh-inverse-check.md)で、反対階数16の対角核、二方向の縮約、二形式と例外点の全256対を確認する。

[階数低下の二領域](walsh-rank-check.md)で全余因子、同型曲面の不変式、移動固定部と対称側の全符号パターンを検算する。

## 階数15の全付値域

[表示の分岐と剰余計算の照合](rank-fifteen-check.md)に、核の文字別確認、有限例外、追加検算群の選択手順をまとめる。

## 五中心商と十六表示

[可換例とWalsh標本](five-central-check.md)で相補次数、下界等号、各始点の第五中心倍を照合する。特性多項式の数値代入は全変数の恒等式を証明するためには使わない。

## 中心四元と六組のサイクル

[有理数上の検算](central-cycle-check.md)は四始点で第一・第二ホモロジーを再構成する。反交換多項式環の四乗とWalshの一例を使う。定理の一般性は本文の証明による。

## 共鳴閉包の検算

[共鳴全特殊化](../../sections/resonant_orbit_specializations.tex)の三つの消去式と正規化の恒等式を有理数上で確認する。判別式比 h と混合比 t は変数のままにする。第二式と第三式は非零の μ を Z に吸収している。μ=0 の混合族では Z=0 を置き、C,X,Y が自由である。P の μ は非零に限る。最初の式の補助変数 u は 1/(cr) で、ru が非零の部分が稠密である。閉包への包含は本文の稠密性と固有射の証明を使う。

```sh
python3 - <<'PY'
from sympy import Matrix, eye, groebner, symbols, cancel, expand
u,v,r,c,d,b,A,B,C,X,Y,Z,n,h,mu,t,z=symbols('u v r c d b A B C X Y Z n h mu t z')
# h=delta. Free parameter included in the base ring.
def eliminate(eq,aux,target,expected):
    basis=groebner(eq,*aux,*target,order='lex',domain='QQ')
    out=[p for p in basis if not (p.free_symbols & set(aux))]
    assert groebner(out,*target,order='lex',domain='QQ')==groebner(expected,*target,order='lex',domain='QQ'),out
    print(out,flush=True)
eliminate([n-r,A-u,B-2*b*r*u,C-r**2*u*(h+b**2)],[r,b,u],[A,B,C,n,h],[4*A*C-B**2-4*h*n**2*A**2])
# Z here denotes Z/mu. Auxiliary parameters satisfy v=cd, u=c/d.
eliminate([n-C*c,X-v,Z-u,c**2-u*v],[u,v,c],[n,C,X,Z],[n**2-C**2*X*Z])
eliminate([n-t*C*c,Y-c,X-v,Z-u,c**2-u*v],[u,v,c],[n,C,X,Y,Z,t],[n-t*C*Y,X*Z-Y**2])
D=Matrix([[B/2,-A],[C,-B/2]])
J=Matrix([[0,0],[1,0]])
P=Matrix([[1,0],[b*r,r]])
F=Matrix([[(B+2*A*b)/2,-A/r],[r*(C+B*b+A*b*b),-(B+2*A*b)/2]])
assert (P*D*P.inv()-F).applyfunc(cancel).is_zero_matrix
assert P*J*P.inv()==r*J
assert expand((D.det()-h*((n*J*D).trace())**2).subs({A:z**2,B:2*z,C:1+h*z**2,n:1}))==0
# Normalization of the trace-zero incidence.
a=Matrix([u,v])
N=a*Matrix([[-v,u]])*r
L=a*Matrix([[b,c]])
nu=L.trace()/2
T=L-nu*eye(2)
assert all(expand(e)==0 for e in [N.det(),(N*T).trace(),T.det()+nu**2,*(T*N-nu*N)])
print('conjugation, specialization and normalization OK')
PY
```

## 固定射影の検算

[固定射影](../../sections/finite_projection_section.tex)の重みは六文字から四つを取る十五組に各文字が十回ずつ現れることで確認できる。次項の二重点例では同じ六本を使うので既知の四次式のピボット十五行をそのまま使える。

## 有限辺の一印検査

[一印検査](../../sections/finite_one_sided_completion.tex)の関連検算は `python3 scripts/replay_classification.py --extended --only verify_finite_cubic_separators --only verify_unconditional_edge_finiteness --only verify_nineteen_point_edge --only verify_isolated_linear_completion --workers 2 --bind-sources --run /tmp/ncp3-single-mark` を新規出力先で実行する。

末尾の二重点例はガウス有理数体で六本を列とする行列 S を作る。印を b,c として U=(b⊗I)S と V=(I⊗c)S の核基底を S で戻し u,v とする。v の三列を左に、u の三列を右に新しい三文字を添えて束ね、中央二文字のうちそれぞれ右、左で縮約した像を L,M とする。I₃⊗S⊗I₃ を両商へ射影すると階数47。A=(c⊗I)S の核基底にピボット列番号の標準ベクトルを添えた行列を B とし、D は単位行列の先頭行を c に変更する。D(I⊗y)SB の右下三次を t 倍し、四列ずつ辞書順で行列式を並べる。和4の非負整数四組 y を辞書順に走査し t=1 で独立な行を貪欲に十五本取り、同じ行で t=2 と行列式比を照合する。

## 隣接二辺と楕円八次被覆型

関連検算は `python3 scripts/replay_classification.py --extended --only verify_finite_window_rigidity --only verify_finite_rank_recognition --only verify_universal_edge --only verify_finite_square_chart --only verify_finite_square_tangent_instantons --workers 2 --bind-sources --run /tmp/ncp3-adjacent` を新規出力先で実行する。
[隣接二辺](../../sections/adjacent_pair_reconstruction.tex)の直接検算では `verify_finite_window_rigidity.py` の `verify_flip_obstructions()` が返す関係行列、その転置辺、外積六関係の各々を $R$ とする。$S=R^t$、$Q$ は $S$ の列を消す十行の基底とする。有理数上で $[R\otimes I,-I\otimes S]$ は階数44、$(I\otimes Q\otimes I)(R\otimes R)$ は階数35となる。前者の核の基底四列の上半分に $R\otimes I$ を掛けた64行4列を四テンソルとし、両隣接切断の階数6を確認する。

## 固定有限辺の補完

関連検算は `python3 scripts/replay_classification.py --extended --only verify_isolated_edge_descent --only verify_isolated_linear_completion --only verify_finite_pure_relation_locus --workers 2 --bind-sources --run /tmp/ncp3-fixed-finite` を新規出力先で実行する。
[長さ六](../../sections/pure_six_growth.tex)の直接検算は有理数上で $F=t^6$ と $F=\prod_{a=0}^5(t-a)$ を使い、全位置で $1,t,t^2,t^3$ を取る。$R_{(i,j),k}$ を $t^{i+j}$ の $F$ による剰余の $k$ 次係数とする。$B$ の階数は54である。根を重複込みで0から番号付けし、三根を零点とするモニック三次式と残り三根の三次式を点対とする。第一の印を012、第二を012、013、345の順にして[二印行列](../../sections/finite_completion_fibres.tex)の階数は一点集中で36、36、36、六点で36、37、39となる。両商への射影は列行列の転置の核の基底を行に並べる。分母六方向を除く前の81行54列でSymPyの `to_DM().rank()` を使える。この標本はスキーム等式や全次数の証明に用いない。

## 二印による四移動

[二印の行列](../../sections/two_point_shift_recovery.tex)の関連検算は `python3 scripts/replay_classification.py --extended --only verify_isolated_edge_descent --only verify_isolated_linear_completion --only verify_universal_edge --workers 2 --bind-sources --run /tmp/ncp3-two-mark` を新規出力先で実行する。
量子直線の二変数版では `computations/verify_universal_edge.py` のコピーで `reduce_units` の局所変数 `t` を改名し、記号 `t` を追加する。`D2` とその評価検査だけ `s` を `t` に変え、商のピボット探索は両変数を零に特殊化する。単元検査の `.has(s)` は全て `.has(s,t)` に変え、`target` の代入以降に代えて `print(rank,tail)` で47と本文末の四項を確認する。一般のイデアル等式は局所環上の証明による。

## 一切断からの復元

[二直線の二重点への合流](../../sections/opposite_support_reconstruction.tex) は $y=(s^3,s^2t,st^2,t^3)$ を表の行列に代入し、三つの二次小行列式を有理数係数で展開すればよい。一次係数のイデアルは $s=1$ と $t=1$ の両方で単位となる。既存の点グラフ、有限性と正次元判定の関連検算は `python3 scripts/replay_classification.py --extended --only verify_point_graph_curves --only verify_positive_rank_recognition --only verify_unconditional_edge_finiteness --workers 2 --bind-sources --run /tmp/ncp3-opposite` を新規出力先で実行する。線織面の排除は原稿の証明を使う。

## 忘却ファイバーの次元

`python3 computations/verify_graded_fibre_dimension.py` は [例外群と三つの一形式](../../sections/graded_fibre_dimension.tex) を有理数上で検算する。単冪不変空間の次元は3、2、1、混合重複度の三行のブロック安定Lie代数はスカラー込みで各4次元となる。周辺検査は `python3 scripts/replay_classification.py cor:graded-forty-five cor:graded-spectral-twenty-one cor:fibre-exact-dimension thm:fibre-every-partition --only verify_graded_fibre_dimension --extended --only verify_graded_orbit_samples --only verify_polynomial_ore --only verify_period_four_symmetry --only verify_shift_fourth_order --only verify_nakayama_support_bound --workers 4 --bind-sources --run /tmp/ncp3-fibres` を新規出力先で実行する。

## 通常表示の代表次元

`python3 computations/verify_graded_orbit_samples.py` は [三次一形式と重み平面](../../sections/graded_sample_projection.tex) の有理数上の独立検算を行う。中山と微分Ore表示の既存検査も含める場合は `python3 scripts/replay_classification.py cor:graded-forty-five cor:graded-spectral-twenty-one --extended --only verify_graded_orbit_samples --only verify_polynomial_ore --only verify_period_four_symmetry --only verify_shift_fourth_order --only verify_nakayama_support_bound --workers 4 --bind-sources --run /tmp/ncp3-ordinary` を新規出力先で実行する。閉軌道商の有限性は原稿の証明を使う。

## 一括検算後の変更と二平方の検算

`python3 scripts/replay_classification.py --refresh --bind-sources --workers 4 --run /tmp/ncp3-refresh` は空いている新規ディレクトリに84群の記録を作る。入力を変更せず、終了後は次の手順で計画、終了コード、ログと入出力のハッシュを照合する。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from pathlib import Path
from replay_classification import ROOT, refresh_plan
from check_classification_replay import check
import replay_inputs
runs = [Path("/tmp/ncp3-refresh")]
print(check(refresh_plan(), runs))
print(replay_inputs.compare(ROOT, runs))
PY
```

`--refresh` は c6aec8ba 以後の計算変更に対して数学版2384で固定した選択である。変更した検証本体62本、従来の拡張計画での関連呼出元19本、三割線関係3本を含む。将来の追加や動的依存を自動取得する機能ではない。八起点と拡張計画の全群を現行入力で再実行したという意味も持たない。

`python3 computations/verify_two_square_projection.py` は [二方向の表](../../sections/two_mark_square_projection.tex) から三段目32式と四段目の二係数を直接計算する。分母は明記した単元だけである。

## 二十印の局所グラフ

`python3 computations/verify_nine_extension_graphs.py` で二色の31代表の軌道の大きさの和を包除と比較し、残る二色を全補完する。次数三を許し、[表の順](../../sections/nine_extension_graphs.tex)で補完数は10、1、4、1。従来の `verify_nine_colored_neighbors.py` とは許す次数と拡大条件が異なる。

## 三生成商と一次拡大

[内部証明](../../sections/regularity_inputs.tex) の次数帰納と重なりの持上げは計算に依存しない。適用例の係数比較は `python3 computations/verify_sklyanin_central_fibers.py`、`python3 computations/verify_central_pbw_boundary_family.py`、`python3 computations/verify_central_pbw_support_one_hzero_boundary_as.py` で再現する。

## 通常表示の参照スペクトル

`computations/verify_scalar_quarter_witness.py` は[スカラー例](../../sections/optimal_spectra.tex)の法97の双対・四中心商・右ソクルと標数零の点スキーム・整数格子を検算する。四次中心の自由列の順は `finite_rank_recognition.py` に従う。

`computations/verify_balanced_quarter_witness.py` は[二重二組の例](../../sections/balanced_quarter_witness.tex)の二切断、点の台、群生成元、係数共役を標数零で検算する。

`computations/verify_negative_shift_planes.py` は[負交換の二平面](../../sections/negative_shift_planes.tex)での交線・トーラス・滑らかな二次曲面の全一移動を有理関数とClifford跡で検査する。

`computations/verify_septic_nakayama.py` は[双楕円七次曲線型の中山](../../sections/septic_nakayama.tex)の全台の整数核と四例の最高係数をSymPyとpython-flintで検査する。

`computations/verify_triple_fourth.py` は[孤立文字四乗](../../sections/triple_fourth.tex)の消去、二次商、双対正規列、追加点、八根の全比較をSymPyで確認する。

`computations/verify_fourth_simple_intrinsic.py` は[四単純根](../../sections/fourth_simple_intrinsic.tex)の全台と飽和長さをSymPyとSingularで検査し、Bell変形と曲線の全係数を再現する。外部入力不要。

`computations/verify_quarter_triples.py` は[三重原始四乗根](../../sections/quarter_triples.tex)の両消去、反対切断、符号作用をSymPyで検査する。全次数証明は本文のコロンの等号による。

`computations/verify_primitive_quarter.py` は[原始四乗根行列式](../../sections/primitive_quarter.tex)の全8組の消去と二成分の接・軌道・直線を検査する。SymPyを使う。外部検証器の関数に内部の六関係を渡すので別ファイルは不要。

`computations/verify_shift_tori.py` は[一移動の成分](../../sections/shift_tori.tex)の正階数七参照を検査する。整数行列にpython-flintを使う。各行は階数、最小位数、共存候補の指数列であり、全行が実在するとは限らない。

`python3 computations/verify_terminal_spectra.py` は[七型と最小位数](../../sections/terminal_spectra.tex)の多重集合を法16で列挙する。参照表の照合範囲とハッシュは [BASELINE](../BASELINE.md) に記載。自己同型による通常同型集合の対応と全次数AS性は本文で証明する。

## 三割線と許容組

`python3 computations/verify_two_mark_unipotent.py` は[単冪積](../../sections/finite_two_mark_unit_trace.tex)の行列式、二つの一般階数、境界の14表示での小行列式を標数零で検算する。`python3 computations/verify_two_mark_unit_trace.py` は特殊点で有理数と標数101の計算を行う。

`python3 computations/verify_two_mark_one_line.py` は[共通固有方向の鉛筆](../../sections/finite_two_mark_nine.tex)の5例を有理係数多項式で検算し、既存の一辺の階数も調べる。

`python3 computations/verify_two_mark_overlap.py` は[重根の重なり](../../sections/finite_two_mark_overlap.tex)で八係数の規格化、定数項、非対角の十変数と四次元切断、対角の四行列式と核の二射影を確認する。

`python3 computations/verify_two_mark_single_edge.py` は単冪積の枝と可換対の二枝の有理入力で二段目の積と三段目の階数24,28,26を検算する。単冪積の枝では各分解に行の一自由度と倍率がある。

`python3 computations/verify_two_mark_four_trisecants.py` は[四位置の全解](../../sections/finite_two_mark_four_lines.tex)の十変数で全32式を検算する。二つの基底と明記した非零係数で局所化し、四段目の切断の五式と次数2の余分な部分を確認する。

`python3 computations/verify_trisecant_interpolation.py` は三点上の全八イデアルを有理数体上で比較する。[三割線上の補間](../../sections/finite_two_mark_triangle.tex)を参照。

## 反対核と対称軸

`python3 computations/verify_ternary_tensor_bound.py` で指数条件と三乗根体上の核を、`python3 computations/verify_maximal_tangent_ore.py` で有理例のOre条件を検査する。[純テンソルの次元](../../sections/finite_ternary_pair_dimension.tex)と[二印と対称表示の微分](../../sections/finite_two_mark_overlap.tex)を参照。

## 正次元辺と多項式窓

正次元判定の五次・六次・七次と星積から切片への参照を `python3 scripts/check_classification_dependencies.py` で検査する。両側解消と星積の証明は [多項式窓](../../sections/polynomial_window_poisson_components.tex)。

## 量子射影商

`python3 computations/verify_ore_projective_quotient.py` で面値、導手とそのノルム、曲線の交叉を検算する。正規化射と完備局所環は [Ore商](../../sections/ore_projective_quotient.tex)。

`python3 computations/verify_quantum_normal_slice.py` で無限遠の指標、`python3 computations/verify_quantum_vertex_contractions.py` で可換点の五次数の行列式を検算する。全次数への延長は [正規性節](../../sections/quantum_normal_slice.tex)。

`python3 computations/verify_quantum_square_intersection.py` で巡回和の三層と二不変式を検査する。三変数の整数係数恒等式と判別式倍の二点比較は [商交叉](../../sections/quantum_square_intersection.tex)。

## 四生成Sklyanin

`python3 computations/verify_pure_square_compact.py` で量子曲線上の Laurent 係数と判別式外の値、交代縮約、階数4点の台を確認する。有限比較の十分性は [射影商](../../sections/sklyanin_four_compact.tex)。

`python3 computations/verify_sklyanin_four_boundary.py` で位数4の全係数と四種類の半直積の共役類・中山の内訳を検算する。商の構成は [安定商](../../sections/sklyanin_four_boundary.tex)。

`python3 computations/verify_sklyanin_four_inputs.py` で独立な三係数の十二式、非退化域の十五小行列式、分母、最高テンソルと中心係数を検算する。全パラメーターでの証明は [四生成節](../../sections/sklyanin_four_inputs.tex)。

## 指定四重直線商

`python3 computations/verify_fourfold_line_cubic_recognition.py` は幅3の対照例、`python3 computations/verify_fourfold_line_period_one.py` は可換層の交換子と対称層の一移動を全係数の多項式として検算する。

## 環境とコマンドの取得

リポジトリのルートで実行する。依存の正本は [requirements-symbolic.txt](../../requirements-symbolic.txt)。Python 3、SymPy、python-flint、NumPy、厳密多面錐用のpplpyを使用する計算がある。LuaLaTeX組版にはlatexmk、LuaTeX-ja、日本語フォントも必要である。環境と権限の確認は [Cloud環境](../../docs/cloud_codex_ja.md) に従う。

```sh
python3 scripts/research_context.py commands "語句またはファイル名"
```

[commands.json](commands.json) は現在の入力に対する再現コマンドを保持する。`--output`、`--field`、`--frame`、`--fixture`、`--composition-check`等の指定は検証対象を変える。検索結果を一括実行せず、対象の証明・コードを読んで選ぶ。

既存証明書への出力を持つコマンドはそのファイルを書き換える。比較を目的とする場合は、当該スクリプトの出力オプションを確認して `build/` に生成し、元の証明書と比較する。入力・依存バージョン・対象範囲を揃え、差があれば理由を調べる。単なるファイル一致は数学的主張全体の証明ではない。

## 検査の種類

| 検査 | 確認すること | それだけでは確認しないこと |
| --- | --- | --- |
| `scripts/check_project.py` | 参照・入力・JSON・原稿構成 | 定理の正しさ、全次数AS性 |
| `scripts/check_research_structure.py` | 短い入口・台帳の参照・検索出力量・二重登録 | 数学的な全被覆・完全な証明依存 |
| 係数恒等式・単元小行列式 | 指定した母数域の式と階数 | 除外因子上の同じ結論 |
| 指定点・有限体・有理数標本 | その入力の計算結果 | 一般点や全パラメータの認証 |
| 証明書の厳密再計算 | 当該証明書が表す有限計算 | 証明書の対象外の被覆・特殊化 |
| LuaLaTeX組版 | 原稿・参照・表示の生成 | 数学的証明の独立確認 |

計算結果の適用範囲と実施状態は [validation](../validation.json) と各主張のレコードに記す。有限計算を全次数認証に接続する構造定理は、正確な仮定を別に確認する。

## 原始入力・全母数を保つ検算

### 二次錐型の単一重複量子商層

```sh
python3 computations/verify_central_pbw_ore_single_face_layer.py
```

既存の四母数Ore検算を共通入力に、三係数をゼロまで許した4つのPBW重複、256語の最高テンソル・関係縮約・反巡回性、SL極限、四面値と位置モードを全係数で検算する。全ファイバー被覆と必要十分な同型条件は原稿で引用した量子ファイバー定理に依存し、この有限計算だけでは認定しない。

### 純平方の正付値対角境界

```sh
python3 computations/verify_central_pbw_pure_square_rank_four_positive_diagonal.py
```

固定基底に関する四位置の全対角トーラスを扱う。PPLの有理極線から狭義条件を満たす極大台を列挙し、Q(u)またはQ(ζ₈)(u)で二次切断と三次交叉を計算する。全2876台の障害を再生成し、外部証明書やキャッシュには依存しない。全係数・非極大台への適用は原稿のrank6開上の特殊化証明による。任意の非対角行列への還元はこの計算の結論ではない。

### 有限残余二次式、重根、無限遠根

対象は `cubic_cone_genus_two` を含む計算と対応する残余幾何の節である。検索には `residual_roots`、`nontriangular`、`triangular`を使う。

右上成分を一にした模型の原一次・二次枠、下三角の `m=0` における完備枠、`m!=0` の必要原二次関係は検証範囲が異なる。必要な関係の部分枠を全関係と呼ばない。全射影支持の判定には原稿の低次表示・支持の議論が必要である。

重根・無限遠根の検算は、全母数の係数恒等式、指定小行列式、完全関係枠を検査する。一次・二次までの独立検算を、任意次数の共通零点の証明へ拡張しない。後者は本文の係数比較を入力とする。

一般節点母数では原始係数から恒等式・固定小行列式・分母を再構成し、一時キャッシュの存在を再現の前提にしない。尖点・固定 `r` には次の語でコマンドを選べる。

- `ramified_residual_roots`、`ramified_symmetric_roots`
- `residual_roots_rho_zero`、`residual_roots_cusp_support`
- 共通四次恒等式：`ramified_moving_quartics`

### 五切断モデルと極化証明書

共通因子の検算は、母数を残した三切断の全条件と座標変換を扱う。積曲面模型では変換の15恒等式を検査する。極化の一般母数恒等式と、指定データの全中心・全テンソル支持の証明書は別の入力である。

```sh
python3 computations/verify_cubic_cone_genus_two_joint_product_model.py
python3 computations/verify_cubic_cone_genus_two_joint_polar_lifts.py --json build/joint-polar-certificate.json
cmp computations/cubic_cone_genus_two_joint_polar_certificate.json build/joint-polar-certificate.json
python3 computations/verify_cubic_cone_genus_two_joint_polar_special.py --json build/joint-polar-special-certificate.json
cmp computations/cubic_cone_genus_two_joint_polar_special_certificate.json build/joint-polar-special-certificate.json
```

`polar_lifts`は節点・尖点各320個の一般母数恒等式と両指定データの全中心証明書、`polar_special`は特殊16指定データの全テンソル支持証明書を対象とする。幾何学的被覆や開集合への拡張は原稿の一般証明を根拠とする。

## 重い境界検算と独立な構造的証明

二変数境界では係数を有理関数体 `QQ(u,v)` の元として扱う。数値標本や補間を一般係数の厳密計算と読み替えない。`boolean_quadric_homology`の五変数厳密消去は二変数の対照計算より重い。

`trivial_extension_bitor`の `--field ci`、`--field two`、`--field eight`は同じ確認ではない。八変数の正確な最終階数は、それを必要としない基点枝の構造的排除と区別する。後者には [左右反転による非Koszul性](../../sections/partial_symmetric_as.tex) の証明がある。重い八変数計算の完了を他の作業の前提にしない。

[積型netの支配性](../../sections/product_net_boundary.tex) の小行列式 `-696/78125` はチャートの支配性を支える。AS正則性や同型類次元の判定ではない。相異なる八点の標本、四次正確性、五次障害の指定値と、全配置を覆う普遍的Tor下界も区別する。

戻り辺一回Tor、長さ七までの各切断、量子・Ore対照点のコマンドには `one_return`、`general_cut`、`cut_tor`を使う。新しい入力を比較するときは符号・左右・始点・内部次数と係数体を揃える。数学的規約は [方法上の注意](research-methods.md) と対応する主原稿の節を参照する。

## 頂点重複度の共通列挙

`computations/sectional_vertex_profiles.py` は、重複度の組・曲線所属条件・頂点profileの純粋な列挙を提供する。論文表との照合は `verify_sectional_seventeen_quartic_vertex_base_profiles.py` の責務とする。下流の検証器は共通列挙を直接使い、論文表を再読する副作用を避ける。各既存スクリプトのパス、実際の仮定・assertion・証明への参照は維持する。共通化の際には、親の論文表照合と影響する下流8本を個別に検算した（検証記録参照）。

## 計算資産の実質的重複を調べる入口

有限二・三中心の格子配置列挙は `computations/sectional_matched_vertex_profiles.py` を共通入力とし、各検証器が期待される表と固有の幾何学的条件を検査する。共通moduleは必要な数値条件の列挙を担い、候補の幾何学的実現を保証しない。既存の12検証器の入口・assertion・出力を保ち、共通入力のimportだけでは検算を起動しない。

```sh
python3 scripts/audit_research_assets.py --query cubic_cone_genus_two --limit 15
```
Python ASTが一致する関数・モジュール、TeX/JSON/コード等でのファイル名参照、静的importを読み取り専用で列挙する。全体の証明依存や意味上の同値は認定しない。同じ関数本体でもglobalの意味が異なることがあり、参照が検出されなくても削除可能とは結論しない。各統合では入力域・分母・境界・出力・assertionを保存し、影響する検証器を再実行する。出力は必要時に生成し、巨大な中間索引は追跡しない。

## 分類の証明依存を検査する

```sh
python3 scripts/classification_dependencies.py --json > /tmp/nc-p3-proof-review.json
python3 scripts/classification_dependencies.py --declared-only
python3 scripts/check_classification_dependencies.py
python3 scripts/classification_dependencies.py GLOBAL-AS-RECOGNITION --trace lem:finite-pair-direct
```

無指定では全入力の正則性、十七成分被覆、全点所属、添字保持同型、graded ファイバー、
一位置の同型、交叉の周期、閉包の八項目から始める。引数で結果 ID またはラベルを指定できる。
台帳で単一の節ファイルとラベルに一致する証明をまとめ、同じ定理内の結果間の依存も別に検査する。
通常は定理等の開始から次の開始までに入る proof 内の明示的な定理等への参照も加える。
循環があれば非零終了する。--declared-only は台帳のみ、--trace は到達する経路の一例である。

これは精査の順番を決めるための索引である。序文、無標識の議論、離れて置いた証明、
定理の文中だけに記した条件は別に照合する。主原稿経由の旧ラベルも実際の節に寄せ、
複数ラベルと節ファイル全体の指定は locations を通じて展開する。節全体の場合は
定理・補題・命題・系のラベルを拾う。--declared-only では群の展開を止める。
八項目と固定出典の比較は別々にたどる。後者の例は GRADED-FILTER-COMPARISON。
逆に証明の一段落だけを引用しても
他の段落の入力が含まれ得る。同ラベルに旧条件付き命題と直接証明が同居する場合
（SEVENTEEN-GLOBAL-COVER と SEVENTEEN-DIRECT-COVER 等）は後者の実際の仮定を読む。
scripts は文字列から拾った候補で、省略名や外部比較のコードを含む。実行リストではない。
非循環性だけから証明の完全性、外部入力の不要性、有限計算の再現成功を判定しない。

### 有限二印の次元上界の独立検査

`python3 computations/verify_unscaled_mark_minor.py` は [三段目の四式](../../sections/finite_two_mark_line_projection.tex)から [七条件](../../sections/finite_two_mark_overlap.tex)の射影上界を再検算する。固有値差と倍率を形式変数として、有理数体上の有理関数で十二行を取る。下三角性と対角の積に加え、列外の未知の Z,T が消えていることを確認する。二つのせん断が零の点を含む。積の例外条件と四段目の検算は引き続き `python3 computations/verify_two_mark_overlap.py` による。

### 一辺から反転補完

`python3 computations/reflection_edge_rank.py INPUT.json` は各関係を行優先で並べた長さ16の独立な六行のリストを読む。係数は整数または有理数文字列。`reflection` が `null` なら楕円八次被覆型内にAS補完はない。他の場合は所属と特異性の表示および四位置順のテンソルを返す。`python3 computations/verify_reflection_edge_rank.py` で基底変更と二次式の階数も検算する。

### 七次の切断と四正則性

`python3 computations/edge_shift_rank.py INPUT.json` は有限階数判定と同じ四位置順の有理数256個を受ける。`outside-X`、`non-AS`、`polynomial`、`W-or-B`、`other-AS` を区別する。`python3 computations/verify_edge_shift_rank.py` は総次数七の八通りの表示と冪零変位を含む例を検算する。[証明](../../sections/edge_saturation.tex)の曲線の消滅と平面の残余は計算に依存しない。

### 恒等四移動の全域

`python3 scripts/replay_classification.py cor:edge-twenty-specialization cor:walsh-identity-recognition` で[全域判定](../../sections/global_identity_shift.tex)の参照計画を取得する。Bellの軸は `python3 computations/verify_generic_fixed.py`、中央拡大の三次式は `python3 computations/verify_central_walsh.py` で検算する。量子の微分と可換極限の議論は[別節](../../sections/quantum_identity_shift.tex)にある。

### 二捩れ点付き楕円四次型の固定曲線

`python3 computations/verify_negative_fixed_curves.py` で反転付き重複の全28語と四つの移送比を有理関数体上で確認し、分子分母の例外を検査する。`python3 computations/verify_nodal_walsh.py` は節点の負重みの不在を全母数で、零対の二軸と閉極限のGram行列と軌道階数を有理数上で調べる。`python3 scripts/replay_classification.py thm:negative-two-lines thm:nodal-walsh` で依存計画を得る。

### 低次数被覆と節点四次

`python3 computations/verify_nodal_quartic_orbits.py` で[三母数全域](../../sections/nodal_quartic_orbits.tex)の二切断の枠と三次交叉の小行列、回転、反転、節点の三次部と孤立部分を検算する。計算体は有理数上のLaurent多項式環の分数体で、消去に使う単元と小行列の共通零点は本文に示す。`python3 scripts/replay_classification.py thm:quartic-embedded-support` で[埋込み部分](../../sections/quartic_embedded_support.tex)を含む参照計画を調べられる。

### Walsh中心上の移動と正規列

`python3 computations/verify_walsh_divisor_shifts.py` で[移動と切断数](../../sections/walsh_divisor_shifts.tex)の局所補正と量子交点を検算する。局所群は位数2,4の全指標、K3の特異点は19個以下。位相は指数を法4で計算し、四つの倍率の四乗について全五分割と全ての積を取る。三巡回と二重互換では核による巡回積の変化を調べる。作用の入力は `verify_quantum_component_intersection.py` の交代行列である。

### Walshの中心と横断型

`python3 computations/verify_walsh_transverse.py` は位数2から4の巡回群のEuler行列の核と逆Cartan行列を有理数で検算する。列格子は位数倍の格子を含み、判別形式は偶整数を法として不変なので全剰余で足りる。寄与1以下の非負非零ベクトルは単位ベクトルに限る。大域の射影分解と幾何学的一般切断については[証明](../../sections/walsh_transverse_orbits.tex)を参照する。

### 中央対合の縮小

[矢の下界と消去](../../sections/finite_middle_pairing.tex)は `python3 computations/verify_finite_middle_pairing.py` で検算する。`finite_middle_pairing.py` の `small_cut` と `middle_data` は四中心の方向を決めた後の検査。`lift_pairing` が有理数復元で不確定なら `recover` で有理数上の消去ができる。中央の方程式への再代入は `fits` による。適用には窓の仮定と中心性を別に確認する。一方向の失敗だけで非ASとは判定しない。

### 三割平面と階数十九

[随伴跡と四因子の横断性](../../sections/finite_trisecant_trace.tex)の五括弧の微分は `python3 computations/verify_finite_trisecant_trace.py` で有理数上の全基底を検算する。同じコマンドが標準中間座標で四つの中央積表示を法1009で計算する。標本の五次式は `verify_quintic_failure_divisors.py`、両向きのGram微分の下界は `verify_double_binary_transversal.py` を使う。

### 反対座標積の重複度

[六つの冪と三文字の境界](../../sections/finite_opposite_multiplicities.tex)の検算は `python3 computations/verify_finite_opposite_multiplicities.py`。交代四次行列と二元括弧の恒等式、および `verify_finite_axis_forms.py`、`verify_finite_axis_boundary.py` で用いる標本のうち一軸三例、二軸三例の両方向を検査する。階数19の実現は局所環の証明を参照。

### 八点の対合

`python3 computations/verify_finite_eight_involution.py` で[四表示](../../sections/finite_eight_involution.tex)の有理恒等式と標本の局所持上げ、特殊安定群を照合する。[反対階数8の族](../../sections/finite_eight_plane_data.tex)では記号的に四位置テンソルを作り、二つの切断の階数を定める小行列式の例外を確認する。全次数判定は可約な反対核での理論を参照。

### 単元の商と台の移送

[単元の商](../../sections/finite_multiplier_forms.tex)の検算は requirements-symbolic.txt の環境で `python3 computations/verify_finite_multiplier_forms.py`。実装は [finite_multiplier_forms.py](../../computations/finite_multiplier_forms.py) で、各元を列、四空間を20行4列で与える。被約な点環上の `compare` は冪和が両側で同じ真部分次元なら `None` を返す。この場合の[八点以上の比較](../../sections/finite_support_transport.tex)は証明中の算法を使う。標識の全列挙はこの関数に含めていない。`verify_one_slot_extension.py` は一位置からの延長の有理例を検査する。

### 二印の重み

[有限辺の跡](../../sections/finite_edge_residue.tex)では `python3 computations/verify_finite_edge_residue.py` で三重点の係数を有理数体上の多項式で照合する。二元六次式の二つの重複例では局所因子の直積上で外積と補間を独立に計算する。[乗数と分解体](../../sections/finite_unlabelled_weights.tex)の証明では例による一般化を行わない。

### 接触平面

[三標準形](../../sections/long_site_osculation.tex)では `python3 computations/verify_long_site_osculation.py` で座標、行列式、Smith標準形を照合する。`verify_long_site_orthogonal.py` が平面制限、`verify_long_site_orthogonal_ranks.py` が階数9以下の必要条件を検査する。三方向の全五標準形は `verify_long_site_three_open.py` で検査する。後三つも computations 内にあり Singular を使う。

### 四移動と長さ

[二段目の成分と交叉](../../sections/finite_long_return.tex)は `python3 computations/verify_long_site_return.py` で再現する。SymPy で三代表の係数比較、鉛筆、階数15の点を検査し、Singular で三本の場合の分解と特異集合を計算する。`verify_long_site_obstructions.py` と `verify_long_site_projections.py` の消去と主元順を共用する。

### 奇行列の低階数

[全低階数点](../../sections/finite_double_low_spectrum.tex)は `python3 computations/verify_double_site_low_spectrum.py` で両符号の標準基底とヤコビイデアルを照合する。`verify_double_site_symmetric.py` は省略行を検査し、`verify_double_site_last_edges.py` は両側の小行列式を同時に課した二つの商計算を含む。いずれも computations 内で Singular を使う。

### 三行列への射影の一般繊維

[一般繊維の証明](../../sections/finite_double_cubic_fiber.tex)は `python3 computations/verify_double_site_cubic_fiber.py` で再現する。七変数の整数係数による曲線の代入と、六変数の有理関数体での行消去を行う。次に同じ有理点で標数1009の二次小行列式の係数階数465と四次部分の階数895を確認する。旧次元評価の検査は `python3 computations/verify_double_site_projection.py` にある。

### 六次行列の一般切断

[二曲線と十点](../../sections/finite_sextic_curve.tex)では `python3 computations/verify_double_site_sextic_curve.py` で次数五の補間、低次の極小生成元と四つの横断行列を検査する。標数101で各22方向と二組の追加指定を使う。`python3 computations/verify_double_site_sextics.py` は従来の各50方向で八次の全816列を照合する。八変数の基底と極化は `verify_double_site_singular_section.py` と共通である。

### 交換子錐と八次因子

[特異集合と法錐](../../sections/finite_double_incidence.tex)では `python3 computations/verify_double_site_incidence.py` を実行する。前半は二つの対称行列の行列式を可逆化して計算し、方向が一意でない点では主元の逆行列の定数部を使う。後半は `verify_double_site_invertible.py` の列順に戻して横断二次式と対合を検証する。局所環での生成は原稿の中山の補題と積表示を併用する。

### 長さ二で四辺が階数一の場合

[二巡回と階数20の解](../../sections/finite_curvilinear_contractions.tex)は `python3 computations/verify_double_site_cycle.py` と `python3 computations/verify_double_site_four_lines.py` で検査する。後者は元の32行との比較を二つの有理枠で行い、混合型の主元を記号計算する。対角型では非零倍率を可逆化した多項式環で十五係数を照合する。平方零部分は行変更で係数を吸収し、二重次数 (1,d) の二行列の有理数上の階数差が順に3,8,10,0となることを確認する。高次消滅は原稿の生成元の証明による。

### 長さ二の共通核

[共通核の階数評価](../../sections/finite_curvilinear_contractions.tex)では `python3 computations/verify_double_site_commuting.py` で三係数と定数項の変動を交換子条件の代入前に検証する。`python3 computations/verify_double_site_blocks.py` は有理数上で両型の Schur 補元、追加の二列と二行、反対位置の共通核と固有方向を照合する。比が零の場合は逆元を使う前に分ける。階数28の一点は閉条件が真であることだけに使う。

### 長い印の特殊比

[三段目の共通行列](../../sections/long_site_square.tex)は `python3 computations/verify_long_site_square.py` で検査する。比を可逆化し、比1と−1の行列を別に作って全成分を照合する。四頂点では十行の残差と単項式表示の相互包含を確認する。

[長い印](../../sections/finite_long_site.tex)の比1と−1の検算で上記を使う場合、`python3 computations/verify_long_site_ratio.py --upper` と `python3 computations/verify_long_site_minus.py --upper` で十五変数の階数6から9の切断を省ける。頂点零で比例条件と合わせる切断は残る。四段目の証人は `python3 computations/verify_long_site_polar.py` も使う。既定の再実行は従来の全切断も含める。

### 余因子からの四辺復元

`python3 computations/finite_cofactor_pencil.py INPUT.json` には有限Frobenius三条件を通る四窓を `finite_rank_recognition.py` と同じ256個の有理数で与える。[反対余因子の節](../../sections/finite_cofactor_pencil.tex)により `four_finite` が真なら、`support` は幾何点数、`moment_parameters` は四位置の規格化に使った四整数、`edge_maps` は四辺の積を表す20行16列の有理行列である。列は隣接文字の辞書順で各右核が関係空間となる。AS性は別途検査する。

`python3 computations/verify_finite_cofactor_pencil.py` は16個の作用素の恒等式と四つの核を五入力で検査する。零入力と多項式窓は非可逆の対照例。ここで使う行列式と、[次数360の不変式](../../sections/finite_trace_divisor.tex)は異なる。

### 曲線の数値と孤立長

`python3 computations/finite_cofactor_pencil.py --curve INPUT.json` は同じ入力で[点曲線の数値](../../sections/curve_cofactor.tex)を計算する。`finite_rank_recognition.py --graph-profile INPUT.json` で `dimension` が1と分かった窓に用いる。コマンド内で前提の検査は繰り返さない。`max_rank` は余因子の最大階数、`degree` と `arithmetic_genus` は純部分の数値、`finite_defect` は `isolated_length` と `embedded_length` の和である。

`python3 computations/verify_curve_cofactor.py` は次数1、3、5、6、7を検算。次数1と3では別にアフィン開のGröbner基底で孤立部分の長さを数える。次数7の例は非被約である。

### 有限窓の三重根

`python3 computations/verify_plane_triple_coefficients.py` は[三重根の局所長](../../sections/finite_triple_length.tex)で使う二合同式の差の係数を検算する。右下成分の全16配置を巡回で六つに分け、比の逆元を添加して一次条件のイデアルを比較する。比1の因数分解、比1以外の逆変換、二次の持上げを変数とした三次係数、四辺の積の消去を有理数上で確認する。`python3 computations/verify_plane_cycle_triple.py` は補完核の22通りの上界と階数63の証人を調べる。後者の証人にAS性は仮定しない。

### 七次での動く二重接線の排除

`python3 computations/verify_edge_septic_contact.py` は[七次異中心表示](../../sections/edge_stability_equivalence.tex)の三式で縦方向を根基とする非零平方の存在を排除する。共通二座標の零非零による四層を有理数係数で調べる。縦方向への帰着と同中心の場合は原稿を参照。

### 有限四辺の幾何学的安定性

`python3 computations/finite_edge_stability.py INPUT.json` は `finite_rank_recognition.py` と同じ256項の有理数配列を受け取る。四辺有限な標準有限Frobenius窓で `stable` と共役点ごとの次数・局所長を出力する。`direction` は非安定性の証人で、長さ8未満の点は座標を復元せずに除外する。`not_four_finite` のときは有限判定の対象外である。安定な入力には別に全次数AS判定を行う。

`python3 computations/verify_finite_edge_stability.py` で[三階数と二次核](../../sections/edge_stability_test.tex)を検算する。安定な二入力、重複点を持つ三窓での基底変換、二次拡大の跡、接次元3の局所六式を含む。最後の二つは部分手順の検査である。

入力を束縛する再現には `python3 scripts/replay_classification.py prop:finite-edge-stability-code --only verify_finite_edge_stability --bind-sources --run 新規ディレクトリ` を使う。Hesse像成分の証明から参照される三つの `code/verify_moduli_*.py` は [固定as4出典](../BASELINE.md)に記録された外部入力である。再現器は既知の三つのパスを標準エラーに明記してローカル実行から区別する。外部入力を再実行済みとは数えない。

### 一辺の重みの九方向

`python3 computations/verify_edge_weight_fan.py` で[一辺の半安定性](../../sections/edge_weight_limits.tex)の整数計算を検査する。十個の二文字和の差から全ての壁を作り、二壁の交線を原始化して順序錐で絞る。各方向での極限の存在は本文の階数条件で判定する。

### 三重交叉の一移動

`python3 computations/verify_triple_shift_normal.py` で[三重交叉の分離](../../sections/triple_shift_separation.tex)のトーラス端点を検査する。係数は負・反転の閉代表から生成し、二軸の枠のまま第一切断の両核を使う。非閉軌道は切片上の特殊化、滑らかな反対曲線は点対応への作用から別に証明する。

### 有限位数表示の極限

`python3 computations/verify_primitive_shift_limits.py` で[原始三像の交叉](../../sections/finite_shift_limits.tex)の十八指標の全固定台と二つのSmith形、純平方例外点の四次式を検証する。前者は量子流入切片の辞書順を使い、後者は原始十六乗根の八乗が負となる関係で厳密に比較する。

### 通常成分の接触

`python3 computations/verify_conic_contact.py` で四乗根の全表示の重み表と階数変化を検証する。点グラフは四座標開で検査し、巡回語の短い軌道も固有値に応じて採用する。[二次曲線接点の証明](../../sections/conic_contact.tex)の局所環には別途、環状鉛筆のAS性と有限交叉の局所定理を使う。

### 周期1の像の閉路

`python3 computations/verify_period_one_cycle.py` で負交換の $z=-1$ の軸と反対行、量子端の付値、32項の剰余、24語への基底変更と全三角積を検証する。一移動には `python3 computations/verify_negative_shift_planes.py` と `python3 computations/verify_triple_one_step.py` も使う。全次数の正則性と通常像での接続は[証明](../../sections/period_one_cycle.tex)を参照。

### 全AS空間の特殊化

`python3 computations/verify_higher_incidence.py` の `topology` は[全交叉表](../../sections/higher_incidence.tex)の64点の順序と53所属集合を使う。116交叉、53指定層、九成分の全511部分和を列挙し、各除去で真の下集合の最大元または真の上集合の最小元を確認する。[連結性と基本群](../../sections/incidence_topology.tex)に使う包含と収縮の合成も照合する。判定は集合演算で、点の記号と幾何学的閉包との対応には本文の証明を使う。

### 共通中心七次と平面七点型の交叉

`python3 computations/verify_pullback_scheme.py` は有理数上で階数1の方向の張る次元と
平面七点の復元を照合する。非被約例と六点が二次曲線に載る除外例を含む。
`python3 computations/verify_sixfold_scheme.py` は三文字の六重交叉について
有理数上で十五個のPlücker式と二十個の三次式から二つのGröbbner基底を求め、
単項式イデアルの再帰で全次数のHilbert分子を比較する。
[開部分と境界の証明](../../sections/sixfold_scheme.tex) と
[固定三文字への制限](../../sections/pullback_scheme.tex)を併用する。

`python3 computations/verify_pullback_nilpotents.py` は二つの有理的な入力族で
四次単項式3060個を123個の重みに分け、素数65521で全列独立を確認する。
[三次の冪零元の証明](../../sections/pullback_nilpotents.tex) で
標数零への移行、全点での消滅、イデアルへの非所属を別々に確認する。

### 平面三次の印

`python3 computations/verify_plane_mark_count.py` は有理係数の多項式で
七点の35個の三点行列式を全母数で検査し、局所長3と4の両表示の
Jacobi式と延長の障害を照合する。[印の全長と判定](../../sections/plane_mark_count.tex)
で一辺の五次小行列式、平面七点への帰着、二印の全次数PBW条件を確認する。

### 接次元3の点の配置

`python3 computations/verify_spatial_configurations.py` で三角形の重なりと
二元三次式の全三行を有理係数多項式で検査する。出力の階数低下は
全小行列式の最大公約式で判定する。[配置と延長](../../sections/spatial_configurations.tex)
で点グラフの次元条件、九次元線型関係と一辺からの復元を確認する。

### 十七成分の一般固定長

[固定長四の開集合](../../sections/generic_fixed_lengths.tex) は
python3 computations/verify_generic_fixed.py で二つのBell表示の一般計算、
法109での二捩れ点付き楕円四次型の階数48と孤立成分の軸の位数を検算する。
[有限固定開集合の交叉](../../sections/finite_fixed_incidence.tex) の調和六直線型 a=1 も同じ検査に含めた。
二捩れ点付き楕円四次型では滑らかな曲線族上の非消滅、孤立成分では位数1,2の排除に用いる。

### 曲面の有限固定長

[平面商と整二次曲面商](../../sections/surface_fixed_lengths.tex) の非半単純例は
python3 computations/verify_surface_fixed.py で有理数体上の固定イデアルを照合する。
平面では中心文字の八乗、二次曲面では各局所座標の六乗を加える根拠は固定長の上界である。
[曲線固定長五の特殊化](../../sections/quintic_five_strata.tex) は母数上で直接証明した。

[全次元での固定長五](../../sections/fixed_five_completion.tex) では七母数で
回転差の二乗から非零一次式を復元する。曲面三類の確認には上記の固定イデアルを用い、
滑らかさは法束と形式関数から示す。

### 固定長五の軌道

[印付きの表と交換](../../sections/quintic_five_orbits.tex) に対し
python3 computations/verify_fixed_five_exchange.py で係数の恒等式、
二次式の平行移動の像とせん断の合成を検算する。母数の除外条件は長さ五の全母数定理を参照。

### 曲線での有限固定長

[長さ五の全母数](../../sections/quintic_fixed_lengths.tex) の通常座標で
python3 computations/verify_fixed_five.py を実行する。
一般の導分、平面三次と残余の式は多項式恒等式で照合する。
有理例では最高四テンソルの回転と極大イデアルの四乗までを検算し、
三乗が消えることから打切りの十分性を確認する。全次数AS性は重み付きOre基底で示す。

### 五次の固定長の増加

[二つの有限加群](../../sections/quintic_fixed_overlap.tex) の共通台を調べる。
python3 computations/verify_quintic_line_contact.py は有理四次と直線の接触を
有理数上の一変数多項式環で処理し、四因子を除いた81列と元の256列の両方を検査する。
二次と三次の接触は既存の verify_quintic_cubic_conic.py の三重点の場合を使う。

### 純曲線の固定部分

[局所平面の場合](../../sections/planar_fixed_differentials.tex) は
純性、接次元上限2の順に確認して微分の生成と残余の次数計算を用いる。
二中心の異なる七次では python3 computations/verify_planar_fixed.py で
固定超平面の係数比較、許容行列式と両端の局所式を有理数上で再現する。

### 純局所平面曲線

`python3 computations/verify_pure_planar_graphs.py` は六次の混合行列と逆転置のGram、七次の接空間と重みの全28対を照合する。六次の表示には次の二検証を使う。

### 六直線族

`python3 computations/verify_sextic_cross_ratios.py` で四単点の八行行列と特殊値、極、二つの鉛筆と最上対を検算する。`python3 computations/verify_sextic_nonreduced.py` は長さ四の非被約四分割すべてで、多項式環のまま三文字条件の帰結を照合する。

### 六次の不変直線

`python3 computations/verify_sextic_line_overlap.py` で三文字の混合項と行列恒等式を照合する。固定長の局所計算は `python3 computations/verify_planar_fixed.py` による。

### 交換二直線

`python3 computations/verify_swapped_skew_blocks.py` で二直線への全制限、二式の係数と二重被覆の符号を照合する。三次の排除は `python3 computations/verify_cubic_swapped_secants.py` で再現する。

### 九頂点の部分マッチング

`python3 computations/verify_nine_colored_neighbors.py` で四色頂点数2から9まで各色集合の多重集合を全て調べる。隣接色の伝播を満たすものは四色頂点数2で4通り、3以上で零。テンソルの実現可能性は判定しない。後半では孤立頂点と反対二色も許し、各色三辺以上、次数3なしの131候補から二つの色集合の多重集合だけが残ることを確認する。

### 反標準切断

`python3 computations/verify_reflection_anticanonical.py` で二つの節点例の枠方向十五列、商の行列の階数と交叉の一次微分を有理数上で検査する。

### 平面上の交叉判定

`python3 computations/verify_planar_incident_lines.py` で有理数・有理関数上の第二外積、重複留数、三重合流、例外の旗と零留数因子の外の点を検査する。一般の入力への適用手順は [本文](../../sections/planar_incident_lines.tex) にある。

### 一次係数関係と二成分

`python3 computations/edge_linear_centers.py INPUT.json` は `rows` に行優先の長さ16の独立な六関係を取り、核次元と `S(2,3)`、`C65` の所属を返す。整数と有理数文字列に対応する。入力がAS辺であることは別途認証する。`python3 computations/verify_edge_linear_centers.py` で四つの核次元と二枠の独立な変更を検算する。

### 二次因子の特殊化と通常表示

`python3 computations/verify_quadric_divisor_order.py` で11個の三階数の順序と13個の被覆関係を検算する。各族の小行列式の最大公約因子が単項式であることを有理係数で検査する。`python3 computations/verify_quadric_graph_shifts.py` は特異な二種で256語の巡回と倍率、単冪行列を含む例、24乗までの類数を検算する。全整数での類数は[固定点計算](../../sections/quadric_graph_shifts.tex)による。

### 全域の十二次式

`python3 computations/verify_edge_surface_twelve.py` は平面二例、対称階数1から4、交代階数2と4、四点制限、補正係数とその逆符号、外枠の等号・違反などを有理数上で検算する。[外枠商の証明](../../sections/edge_twelve_quotient.tex)は標本によらない。

### 四点の十二次式

`python3 computations/verify_edge_klein_determinant.py` で有理数上の五例を固定種で検算する。相補小行列式、六成分の張る空間、鉛筆の線型復元、行列式の変換と三点制限を比較する。[全パラメーターの証明](../../sections/edge_klein_determinant.tex)は標本抽出に依存しない。

### 有理な固定印からの復元

`python3 computations/marked_edge_completion.py INPUT.json` は `rows` に長さ16の独立な六行、`point` に第一点四成分を取る。いずれも整数または有理数文字列。`marked_tensor` は位置12に与えた辺を持つ0123順の四テンソルで、`null` は指定印での不成立。`--finite-support` では印不要で、非有限なら `null`、有限なら被約台の多項式と四座標を昇冪順で返す。`python3 computations/verify_marked_edge_completion.py` で二印比較と重複も検算する。[一般の降下と探索](../../sections/edge_mark_algebra.tex)は証明による。

### 全域での一辺の認識

[固定スキームと主束](../../sections/universal_edge_extension.tex) の順に左右の評価、
二つの縮約像、補完行列の階数下界を検査する。階数47の点対がなければ棄却し、
あれば任意の一つの核直線で補完し、標準有限Frobenius条件と全次数判定を実施する。
`python3 computations/verify_universal_edge.py` は量子直線上で
有理数体上のLaurent多項式の単元だけを消去し固定イデアルを照合する。

### 全通常表示と計算の再現

通常表示の有限還元は `sections/graded_fiber_torsion.tex` を参照する。
位数8の全支持の検査は `python3 computations/verify_shift_fourth_order.py` で行う。
最終候補は交換倍率の証明で排除する。七直線の例の全安定群は本文で計算する。
反復可能性と最短距離は `sections/ordinary_twist_graph.tex` を参照する。
`python3 computations/verify_septic_twist_classes.py` は SymPy の整数 Smith 分解を用いて
七次の全256支持のうち許容点を持つ192支持を抽出し、13実例と交換型の単項式条件を検査する。
`l` は λ、濃度欄の数値 0 は無限を表す。個別点には Δ の非消滅と出力された全単項式が
1である条件を適用する。後者は交換型の有無だけに使う。

```sh
python3 scripts/replay_classification.py
python3 scripts/replay_classification.py --only verify_shift_fourth_order --run /tmp/nc-p3-shift
```

無指定では八項目から重複を除いたコマンド表だけを出す。引数の結果IDは依存先も含む。
`--only` は表のキーで選択し、複数回指定できる。`--run` には未作成の保存先を渡す。
全体の再検証時は依存環境を有効化し、表を点検してから
`python3 scripts/replay_classification.py --workers 3 --run /tmp/nc-p3-review` を使う。
各キーのログと終了コード列を分けて出力する。四次障害は同じ実行内で再生成した
19基底の証明書を使い、対合は二入力、印付き補完は追加二検査を含む。
quartic_plane_test は呼出元を実行する。Bell の固定出典入力はこの計画には含めない。
終了コードだけでは各計算の数学的範囲、外部プログラムの出力や全称性は確定しない。

### 関連する記述と再実行の照合

`python3 scripts/classification_dependencies.py --context` は定理文中の参照、証明からの節参照と
文献キー、証明環境の外にある計算を抽出する。直接参照と台帳により得た証明の集合を基準とする。
定理文は定義の借用や後続節の予告も含むため、追加の論理的依存とは数えない。
`--extended` は数式や列挙を含め定理文の末尾まで参照を取り、新しい起点がなくなるまで反復する。
既定の八項目では通常表示の反復、非有限残余、例外切断、打切り判定、点グラフ、共通中心七次、引戻し交叉も起点に加える
（`scripts/replay_classification.py` の SUPPLEMENTS）。
四辺有限の直接証明やWalsh交叉に使わない四接平面の整合、一辺の一般安定群、
スカラー自己同型での一意性も、独立した検算の起点とする。
このうち前二者を起点として、対合を保つ辺の鉛筆、八点の共通接平面、正次元安定群と正則性、高次の局所式と半回転の四群を保つ。
八起点の本文・台帳からの計画は469群471コマンド、補助起点を含む拡張計画は673群675コマンド。
到達したブロックの計算と
証明から節番号を引用した先のファイル内の計算を含む。節番号だけから兄弟定理全てを
論理的な前提と見なさない。
ライブラリーは呼出元によって検査する。節全体の参照や明記されない前提の監査は別に行う。

```sh
python3 scripts/replay_classification.py --extended --bind-sources --workers 3 --run /tmp/nc-p3-expanded
python3 scripts/check_classification_replay.py --extended --bind-sources /tmp/nc-p3-expanded
```

四辺有限の被覆とWalsh交叉に関する選択検算だけを再現する場合は、[検証台帳](../validation.json)の
`current_plan.selected_execution` を使う。`current_checks` の二つの検算一覧と追加指定の和から
拡張計画にある群を選ぶ。未作成の保存先なら実行し、既存なら記録だけを照合する。
43群43コマンド、入力2,446ファイルが対象で、上の全群の検査とは範囲が異なる。
各ログは実行終了時の値と照合する。最後の行は元の検証台帳と今回のログ等の一致を示す。
異なる場合は環境・出力の差を調べる。計算の適用範囲は別に証明と照合する。

```sh
PYTHONPATH=scripts python3 -P - /tmp/nc-p3-four-steps <<'PY'
import json, subprocess, sys
from pathlib import Path
from check_classification_replay import check, digest
from replay_classification import ROOT, ROOTS, review_plan
import replay_inputs
v = json.loads((ROOT / 'research/validation.json').read_text())
sel = v['current_plan']['selected_execution']
groups = set(sel['additional_groups'])
for entry in v['current_checks']:
    groups.update('verify_' + name for name in entry.get('names', []))
full = review_plan(ROOTS, extended=True)
plan = {k: full[k] for k in sorted(groups & full.keys())}
assert digest(plan) == sel['plan_sha256']
out = Path(sys.argv[1])
if not out.exists():
    subprocess.run([sys.executable, 'scripts/replay_classification.py',
                    '--extended', '--bind-sources', '--workers', '2', '--run', str(out),
                    *[a for k in plan for a in ('--only', k)]], check=True)
result = check(plan, [out])
bound = replay_inputs.compare(ROOT, [out])
assert all(result[k] == sel[k] for k in ('groups', 'commands', 'plan_sha256'))
assert all(bound[k] == sel['binding'][k] for k in ('files', 'inputs_sha256'))
print(result['groups'], result['commands'], bound['files'])
print('same record:', bound['records_sha256'] == sel['binding']['records_sha256'])
PY
```

数学版2406では[固定接平面の三次式](fixed-cubics.md)から重みの検査が加わり、拡張計画は632群634命令になった。追加の一群は `--extended --only verify_edge_weight_fan --bind-sources --workers 1` で実行し、以前の全記録と合わせて入力・出力を再照合した。主計画は502群504命令である。

数学版2400では[二次元の第二補完](proof-links.md)を追加して631群633命令を照合した。追加前の数学版2392の照合対象は入力2,426ファイル、630群632命令。上の一括手順と同じ計画を、8、16、32、84、180、310群に分け、各群を `--only` で選び `--workers 4` を使った。最初の8群のうち `verify_rank_fifteen_cubic_pencils` はプロセスの途中終了で失敗し、その直後にこの一群だけ同じ入力で新規出力先へ再実行した。照合器へは先頭の8群、単独再実行、残り五組の順で渡した。成功記録と置換された失敗の双方を `research/validation.json` の `classification_replay.current_bound_review` に記録した。出力ハッシュには実行固有のログが含まれるので、新しい実行ではその実行の記録と照合する。

複数の再現先を渡す場合は修正分を後ろに置く。照合器は現行のコマンド表を作り直し、
全コマンドと終了状態、空ログ、診断行を検査し、以前の失敗と再検算を区別して返す。
両コマンドで --bind-sources を指定すると、computations と scripts 以下のキャッシュを除くファイル、
二つの requirements ファイルについて、実行前後と照合時の SHA-256 を比較する。
照合時にはコマンド表・各ログ・終了記録も完了時のハッシュと比較する。
実行ごとに inputs.json と completed.json が必要になるため、同一のローカル入力群で再現する。
旧記録を含めてコマンドとログだけを照合する場合はこの指定を省く。
実行中の一時的な書換えや外部ソフトの版・数学的な証明範囲は別に確認する。八項目だけなら両方で `--extended` を省く。
同じ保存先を再利用しない。巨大な実行ログはリポジトリに収録しない。

`python3 computations/verify_walsh_symmetric_windows.py` は階数14の $H^2=4$ において
素体上の代表を固定する。文字0の自由変数には (1,1,0), (0,1,1) を用いる。
別の座標で同じ定数を使うと商次元が変わり得る。全軌道には同型を使う。
`python3 computations/verify_finite_rank_recognition.py` では三十五方向の評価と従来の
七十方向の評価、両対称を含む各枝の有理数入力を検算する。
`python3 computations/verify_mixed_bell_shifts.py` は調和六直線型の係数表、例外二点の置換、
共役作用と中山の線型化を記号的に照合する。
`python3 computations/verify_middle_cut.py` は中央二次数を貼る長さ3と7の短縮判定を
有理数上で二周期平方と量子四乗に適用し、変数が残る例の棄却も確認する。
中央一次数を使う長さ2と6も同時に照合する。
追加の有理Walsh例は `python3 computations/verify_middle_cut.py --walsh both` で両方式を実行する。
四始点とも長さ7の階数1599、長さ6の階数1935を確認し、復元後は全行を有理数で照合する。
この追加検算は既定の再実行に含めない。
`python3 computations/verify_one_slot_extension.py` は指定した可逆な第一行列から
隣接二辺の核を取り、最後の位置を復元して四テンソル全体を比較する。
この検算は第一行列自体を探索しない。
`python3 computations/verify_two_edge_determinants.py` は有理数と整数上で
36次と[24次](../../sections/edge_twenty_four.tex)の行列式の変換則、分離例、微分階数45を検査する。交代例とWalsh例で
階数20の条件の微分と巡回商を独立に計算し、交代例で二次障害の正負両方を検査する。
固定した乱数種は例の選択専用であり、62組の探索や全点証明には使わない。

[矢の部分空間による縮小](middle-arrows.md)は長さ6の別手順で、補助探索と線型系の大きさを分けている。通常の判定器の四次中心を使う枝では、長さ12で打ち切り、商の右矢作用を並べて最上次数より下の共通核の消滅を判定する。
検算時には量子多項式環の非中心四乗と変数が残る商、一つの列が消える対照例と、Walsh標本での長さ14までの独立な持ち上げも使う。
`python3 computations/verify_twenty_point_companion.py` は二周期の四平方商で
左矢行列を用い、独立に短い複体の階数も確認する。
定理名を明記した証明は、間に他の補題を挟んでも指定定理からたどれる。


### 引用された節にある他の結論まで含めた点検

節番号を引用した先の全ての補題・定理・命題・系を検査の追加起点として反復する。数学版2406では20節から39節に増え、2,711項目で止まる。引用の周辺まで含むため、各項目が主証明に必要という意味ではない。

[八次の欠損](../../sections/finite_octic_defect.tex)が使うのは [四平方の共通表示](../../sections/finite_four_square_intersection.tex)の隣接平方の規格化である。同節の `cor:opposite-square-component-test` は追加の固定入力を使う別の系なので、この系だけを追加起点から外す場合も比較する。残る2,377項目では明記された台帳外の入力は `StacksCompletionExcellent` で、文献引用は別途確認する。なお呼び出しを通して使う四モジュールは単独実行に含めない。内部で追加実行する83群は `--refresh` とは別の集合であり、外部入力を要する追加の34検証器と固定as4の3本は実行対象に含めない。

新規の出力先で次を実行する。再照合だけを行う場合は `subprocess.run` の一行を省く。先の632群の照合結果も別に必要である。旧84群を再照合する場合だけ、下の追加集合に `verify_klein_two_doublets` の一群を core から戻す。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
import json
from classification_dependencies import index
from replay_classification import ROOT, ROOTS, SUPPLEMENTS, jobs, trace
from pathlib import Path
import subprocess, sys
from check_classification_replay import check
import replay_inputs
d=Path('/tmp/ncp3-context-extra')
files=index(ROOT)[5]
seeds=set(ROOTS+SUPPLEMENTS)
totals=[]
while True:
    report,_,_=trace(ROOT,sorted(seeds),include_statements=True)
    assert not report['summary']['cycle']
    sections={files[k] for k in report['context']['section_refs']}
    new={k for k,v in files.items() if v in sections and k.startswith(('thm:','prop:','lem:','cor:'))}
    totals.append((report['summary']['nodes'],len(sections)))
    if new<=seeds:break
    seeds.update(new)
def commands(r):
    r['script_mentions']=sorted(set(r['script_mentions'])|set(r['context']['block_scripts'])|set(r['context']['section_scripts']))
    return jobs(r)
plan=commands(report)
core=json.loads(subprocess.check_output([sys.executable,'scripts/replay_classification.py','--extended']))
additional={k:v for k,v in plan.items() if k not in core and k.startswith('verify_') and not k.startswith('verify_external_')}
narrow,_,_=trace(ROOT,sorted(seeds-{'cor:opposite-square-component-test'}),include_statements=True)
internal=commands(narrow)
libraries=set(internal)-set(core)-set(additional)
assert libraries=={'rank_fourteen_dual','rank_fifteen_octic_integral','rank_fifteen_octic_modular','rank_fifteen_octic_field'}
for name in libraries:
    assert any('from '+name+' import' in Path(v[0][0]).read_text() for k,v in internal.items() if k not in libraries)
assert all((core|additional).get(k)==v for k,v in internal.items() if k not in libraries)
print(totals,report['summary'],narrow['summary'],narrow['other_inputs'])
print(len(core),len(additional),len(internal)-len(libraries))
subprocess.run([sys.executable,'scripts/replay_classification.py',*sorted(seeds),'--extended','--workers','3','--bind-sources','--run',str(d)]+[a for k in sorted(additional) for a in ('--only',k)],check=True)
# 成功文中の数学用語 socle exception だけを全文一致で別に検査する。
from check_classification_replay import ERROR,check,digest
from pathlib import Path
import replay_inputs,json
def combined_check(groups,folders):
    binding=replay_inputs.compare(Path.cwd(),folders)
    name='verify_planar_four_pencils'
    line=b'PASS: planar length-four ideals, isotropic directions, socle exception, and re-marking bounds\n'
    assert line.strip() in Path('computations/'+name+'.py').read_bytes()
    core=[]
    seen={}
    for p in folders:
        batch=json.loads((p/'plan.json').read_text())
        if name not in batch:
            core.append(p)
            continue
        assert not seen
        for k,c in batch.items():
            assert c==groups[k]
            assert json.loads((p/(k+'.json')).read_text())==[0]*len(c)
            data=(p/(k+'.log')).read_bytes()
            if k==name: assert data==line
            else: assert data.strip() and not ERROR.search(data)
            seen[k]=c
    assert name in seen
    rest=check({k:c for k,c in groups.items() if k not in seen},core) if core else {}
    assert len(seen)+rest.get('groups',0)==len(groups)
    return dict(groups=len(groups),commands=sum(map(len,groups.values())),plan_sha256=digest(groups),
                binding=binding,exact_positive_log=name,other_batches=rest)
print(combined_check(additional,[d]))
print(replay_inputs.compare(ROOT,[d]))
PY
```

上の関数は入力・出力を原記録で照合する。通常の検査器が exception に反応した一件は、ソースの成功文との完全一致を要求する。その他の追加全件に同じ診断語検査を行う。全体では各節の計画を保持し、`combined_check(core | additional | text_plan | rank_plan, folders)` とする。後二集合は次項の13群と [階数十五](rank-fifteen-check.md) の20群、folders は各実行先の Path の列である。旧84群との合算時には重なる一件を別実行したディレクトリを外す。計748群750コマンド、計画の SHA-256 は `8625dbe9e54d09f6b3c817a596eb2e513ab3ff026ca4cb66a341fb5dd7998162`。初回のプロセス障害一件は再試行成功と区別して保存した。局所の入力2426ファイルと出力を照合した範囲であり、外部依存、全数学的証明の検証とは別である。

### 個別ラベルのない定理から先の参照

さらに節番号の引用先では証明環境の外も調べる。前項の `plan=commands(report)` までを実行した後、同じPythonプロセスで次を実行する。52ファイルには個別ラベルのない定理・系などが27件あり、引用先の本文に含まれる計算からさらに13群が加わる。これは探索範囲を広げる操作であり、追加の全てが主定理に必須という意味ではない。新しい実行先で逐次実行する。再照合時は `directory.mkdir()` から `replay_inputs.finish` までを省く。

```python
import os,re,time
from classification_dependencies import index,strip_tex_comment,SCRIPT
from replay_classification import ROOT,ROOTS,SUPPLEMENTS,jobs
_,_,members,meta,cites,files,tests,_,exp,ctx=index(ROOT)
base=report
queue=list(base['nodes'])+list(base['context']['section_refs'])
seen=set();paths=set();total=set();nolabel=[]
while queue:
 v=queue.pop()
 if v in seen:continue
 seen.add(v)
 queue.extend(meta[v]|cites[v]|exp[v])
 total.update(tests[v])
 if v not in files:continue
 z=ctx[v]
 queue.extend(z['section_refs']+z['statement_refs'])
 total.update(z['block_scripts'])
 if v.startswith('sec:') and files[v] not in paths:
  p=files[v];paths.add(p)
  t='\n'.join(strip_tex_comment(l) for l in (ROOT/p).read_text().splitlines())
  queue.extend(re.findall(r'\\(?:ref|eqref)\{((?:thm|lem|prop|cor|sec):[^}]+)\}',t))
  queue.extend(re.findall(r'\\label\{((?:thm|lem|prop|cor):[^}]+)\}',t))
  total.update(SCRIPT.findall(t.replace(r'\_', '_')))
  for k,q in re.findall(r'\\begin\{(lemma|proposition|corollary|theorem)\}(.*?)\\end\{\1\}',t,re.S):
   if '\\label{' not in q:nolabel.append((p,k))
print(len(paths),len(nolabel),len(seen),len(total))
keys=sorted(set(jobs(dict(script_mentions=sorted(total))))-set(plan))
assert len(keys)==13 and all(k.startswith('verify_rank_fifteen_') for k in keys)
directory=Path('/tmp/ncp3-context-text')
plan={k:[['computations/'+k+'.py']] for k in keys}
directory.mkdir()
before=replay_inputs.begin(ROOT,directory)
(directory/'plan.json').write_text(json.dumps(plan,sort_keys=True,indent=2)+'\n')
for k,commands in plan.items():
    t=time.monotonic()
    with (directory/(k+'.log')).open('wb') as log:
        code=subprocess.run([sys.executable,*commands[0]],cwd=ROOT,env=dict(os.environ,PYTHONHASHSEED='0'),stdout=log,stderr=subprocess.STDOUT).returncode
    (directory/(k+'.json')).write_text(json.dumps([code])+'\n')
    print(k,code,round(time.monotonic()-t,2),flush=True)
replay_inputs.finish(ROOT,directory,plan,before)
print(check(plan,[directory]))
print(replay_inputs.compare(ROOT,[directory]))
```

## Walsh全体での点の四移動と中心

[横断切片](../../sections/walsh_shift_rigidity.tex) の同変変形と
[中心の印](../../sections/walsh_all_centers.tex) は論証による。
幾何学的一般切断は特殊な一枚で代用しない。有限辺での四次判定に使う三十五方向は
30節点四次三様体型への所属が分かる場合には正次元でも使える。判定に通ったことだけから所属は推定しない。

## 一隅の四行列恒等式とノルム

[正次元を含む証明](../../sections/positive_pi_four.tex) で再利用する整数不等式は
`python3 computations/verify_generic_corner_small_simples.py` と
`python3 computations/verify_opposite_four_matrix_corners.py` で確認する。
四対二の空間の上界を直線の次数で回復してから適用する。
長さ16の中心元と商の長さ30による別判定は数学的手順であり、実装済みの四次判定と区別する。

## 楕円五次の正則性と通常表示

[四次中心商](../../sections/elliptic_quintic_socle.tex) は
`python3 computations/verify_elliptic_quintic_socle.py` で再現する。
両巡回、正規四元による商の次数12までの右矢、第五円分多項式による固有点の非消滅を調べる。残した四次式の平方は同じ右作用表で長さ8の第二座標が 2−2i となる。
verify_elliptic_quintic_as の有理数上の行簡約などを使い、標数181の計算は呼ばない。

## 整五次の三次鉛筆と楕円五次の二移動

[余法束による排除](../../sections/quintic_conormal_pencil.tex) は幾何学的証明。
[楕円五次の行列式](../../sections/elliptic_quintic_determinants.tex) の個別入力は
`python3 computations/verify_quintic_determinants.py` で有理数体に虚数単位を添加して検算する。
二移動の範囲を捩れ点に制限しない。全域での完備性は差への順像の証明による。
従来の補間法は同じ台を独立に検算する。全次数の実現の比較用に
verify_elliptic_quintic_as と verify_elliptic_quintic_koszul を使う。

## 六次の標準平面四次の排除

[三位置の検査](../../sections/sextic_canonical_test.tex) は
`python3 computations/verify_cyclic_sextic.py` で複比を変数とする有理数係数一変数多項式環上で再現する。
分岐点の衝突を除くため変数自身と1を引いた式だけを単元にし、他の根は全て残す。

## 四辺有限の二元障害の判定

[二次曲線による判定](../../sections/binary_conic_descent.tex) は
`python3 computations/verify_binary_conic.py` で有理数上の8例について
核次元、基底復元、正則表現、二次式による四次小行列式の割切りを照合する。
`python3 computations/verify_finite_rank_recognition.py` で全体の判定と比較する。
一般の二元判定では二つの向きをそれぞれ試す。

## 四辺有限の二十点と二印の検算

python3 computations/verify_vertical_cubics.py は[固定積の平面三次式](../../sections/reflection_vertical_cubics.tex)について二重二次曲線上の四鉛筆と全分岐点を有理数に四乗根を加えた体で検算し、三直線での安定群24元と五共役類、一次中山の三種の特性多項式を確認する。任意の曲線での三次式の適用条件と全分割の復元は本文を参照する。

python3 computations/verify_reflection_integral_lines.py は[整な反対曲線](../../sections/reflection_integral_lines.tex)の二面体型の全共役、分岐と節点での局所式、および[環状境界](../../sections/reflection_reduced_lines.tex)の四点判定と三捩れの両端を検算する。係数は整数、有理数、四乗根・六乗根の体を用いる。支配分割の尽性、最高直線の倍率と垂直分割は本文の証明による。

python3 computations/verify_reflection_product_degree.py は[楕円八次被覆型の積超曲面](../../sections/reflection_product_hypersurface.tex)の次数、一般有限性・有限被約性を有理対称行列の十一組について三通りの基底で確認し、重複度10の局所計算を終結式で検算する。degree_profile は二二次式完全交叉を仮定する。一般の証明と全鉛筆の判定は本文にある。

python3 computations/verify_finite_ternary_twists.py は[二列の捩れ](../../sections/finite_ternary_pair_dimension.tex)の二次行列式、射影写像の二乗、階数二の両切断の符号と消去、二次曲線への制限を有理係数多項式環で検算する。型の尽性と階数の前提は本文で証明する。

python3 computations/verify_two_ext_pairs.py は[二組の四端](../../sections/finite_two_ext_pairs.tex)で倍率1,2,−1の六式と両軸を有理数で検査する。交叉例では最高テンソルを √2 倍して記号化し、組分けの八置換と二列の符号で全係数を比較する。各共役軌道と四乗の特性多項式は整数で検査する。

python3 computations/verify_three_ext_pairs.py は[三組の二例](../../sections/finite_two_mark_single_block.tex)を有理数体で検査する。無限遠の六点は本文の相補添字で求め、アフィン十四点は三または四つの二次式の商と平方自由な行列式から確認する。周期2の例は中心モーメントを全置換で比較する。check_products は両表示を反対展開と比較し、C=±δ や成分和の例外、三類の例の二つの判別式と非重複を検算する。一般の係数での証明は本文の階数と交代式を用いる。

python3 computations/verify_two_mark_cross_ext.py は五平方の例の六式を有理数上で復元し、
[拡大次元と三割線](../../sections/finite_two_mark_single_block.tex)の二十通りの順序対と各六組の逆像、非零の六印の両平面を検査する。

隣接二位置の残余では verify_two_mark_neighbor_triangle.py が元の交換子から24主元を取り、残る八行の消滅を検算する。
[四位置の重なり](../../sections/finite_two_mark_overlap.tex)では
`python3 computations/verify_two_mark_overlap.py` が七条件、積の例外、射影核を記号検算する。
主証明に用いる七条件は本文の消去順で直接追える。22主元と四段目の精密計算は拡張検査に含める。

```sh
set -e
for f in computations/verify_two_mark_*.py
do
    python3 "$f"
done
python3 computations/verify_walsh_full_component.py
python3 computations/verify_reversible_component.py
python3 computations/verify_twenty_conormal_identities.py
python3 computations/verify_elliptic_reversible_pencil.py
```

数学版2248で二印43本と末尾4本。assert を無効にしない。
新しい群の計算だけなら `python3 computations/verify_two_mark_monodromy.py` を使う。
必要な素数、行列、点を固定してあり、探索を含まない。python-flint と Python 整数で
全81交換子を評価し、二元十六次式の補間と因数分解、二式の鉛筆、
四次小行列式と乗法特性多項式を検査する。
三つの点の座標は核基底の選択に依存しないよう最後の四係数で指定する。
算術群から幾何群への移行と恒等式の次数上界は
[二印の証明](../../sections/two_mark_monodromy.tex)を参照。
[楕円曲線による別証明](../../sections/elliptic_mark_groups.tex)はこの検算を使わない。
一般点の標識群と、個々の点の射影自己同型群は異なる。

### 四移動の固定長

`python3 computations/verify_four_shift_fixed_length.py` を SymPy と assert が有効な環境で実行する。
整数係数の比較写像、有理数係数の積イデアル三例と非巡回加群一例、三乗根体での最高テンソルの回転と関係空間、八点の有理Jacobi行列を照合する。
局所例は AS 窓での実現を保証しない。全域での長さ比較と曲面の冪零構造の評価は
`sections/four_shift_fixed_length.tex` の証明を用いる。局所型と節点の符号は python3 computations/verify_fixed_local_types.py で検査する。
有理数上で積イデアル商と二行四列の小行列式商のソクル、正規化の三型の引戻し行列を確認する。
これらの局所模型のAS点での実現は仮定しない。曲面側は次でも再検査できる。

```bash
set -e
for part in plane_graph_ore plane_quotient_jordan quadric_cone_middle quadric_cone_quotients smooth_quadric_quotients smooth_quadric_graphs
do
  python3 computations/verify_${part}.py
done
```

### 七次点グラフと正次元判定

`python3 computations/verify_septic_syzygy.py` は交叉類、積の恒等式、行列式を厳密に検算し、個別例で階数を照合する。全係数での必要十分性と全次数性は `sections/septic_linear_syzygy.tex`、全成分への逆包含と軌道の特殊化は `sections/septic_complete_chart.tex` による。関連する再現コマンドは computations/ で次の各ファイルを python3 で実行する。

```
verify_cubic_swapped_secants.py
verify_elliptic_quartic_rotations.py
verify_additive_quartics.py
verify_fixed_node_digon.py
verify_nodal_quartic_component.py
verify_quartic_polygon_period.py
verify_quartic_digon.py
verify_quintic_septic_connection.py
verify_quintic_cubic_conic.py
verify_singular_quartic_inversion.py
verify_tacnode_length_two.py
verify_integral_septic_boundary.py
verify_polynomial_ore.py
verify_plane_graph_ore.py
verify_septic_bielliptic_forms.py
verify_septic_component.py
verify_septic_point_curves.py
verify_binary_sextic_exclusion.py
verify_elliptic_quintic_as.py
verify_elliptic_quintic_overlaps.py
verify_elliptic_quintic_trisecants.py
verify_integral_sextic_exclusion.py
verify_elliptic_quintic_koszul.py
verify_smooth_sextic_exclusion.py
verify_positive_rank_recognition.py
verify_six_secant_component.py
```

### 有限窓の失敗集合

`python3 computations/verify_trisecant_growth.py` は[指数増大](../../sections/trisecant_growth.tex)に用いる九従属性の独立性、全三平面のための十五二次式、五中心商の上界違反を有理数上で検査する。四中心商の第一方向が失敗した場合、判定器は五中心商を長さ8まで調べ、上界違反があれば残る34方向の計算を省く。

`python3 computations/verify_quintic_failure_divisors.py` は[四因子](../../sections/quintic_failure_divisors.tex)について法1009で接次元76、偏導条件がある位置と微分の独立数を調べる。標準中間座標、(6,10)、(8,8)、(6,8) の順で位置集合は {3}, {3}, {0,2}, {0,2,3}。有理標本と全点での所属証明が還元の正当化に必要である。`python3 computations/verify_trisecant_common_quadric_locus.py` で同標本の被約性を検算する。非AS窓での余因子曲線の次数21は平面切断と共通二次因子の入射から導く。

`python3 computations/verify_finite_axis_boundary.py` で[両向きの階数対](../../sections/finite_axis_boundary.tex)を有理数上で二次錐と比較する。
`python3 computations/verify_trisecant_middle_simple_obstruction.py` は単純表現の検算、
`python3 computations/verify_trisecant_walsh_divisor.py` は同じ標本での[所属と次元](../../sections/trisecant_walsh_divisor.tex)の検算である。後者は法17で二印の単純性、開条件、接写像の階数を調べる。標数零への移行と全許容値への拡張は本文による。

### 有限一軸の判定

`python3 computations/verify_finite_axis_forms.py` で[二つの交代形式](../../sections/finite_axis_forms.tex)の階数対 (6,10), (6,8), (10,10) を有理数上で再現する。位置と基底を変えて認識を繰り返す。二元商の圧縮核は階数6の像の第二支持の零化空間。無軸の場合は従来の中心検査を使う。

`python3 computations/verify_axis_quartic_pencil.py` で[第四の階数対](../../sections/axis_quartic_pencil.tex) (8,8) と七次鉛筆の復元を検算する。

### 一辺の階数と点グラフの数値

`python3 computations/verify_unconditional_edge_finiteness.py` で[六式二行列判定](../../sections/unconditional_edge_finiteness.tex)を七式検査と照合する。第一射影側だけでは見落とす直線、両側五次まで同値の対角直線、有限例、四窓の両対辺を含む。
`finite_rank_recognition.py` の通常実行と `--as-only` は対辺で分岐し、有限なら別に全次数検査を行う。

`python3 computations/finite_rank_recognition.py --graph-profile INPUT.json`
でも二つの隣接階数6の後に対辺で分岐する。正次元なら四辺の第一の点の評価で三次小行列式の階数20を確認する。
[三次交差の復元](../../sections/graph_cubic_automatic.tex)によりグラフ条件の下で64行48列の階数44が必要なのは有限の一組だけである。正次元では交差を計算しない。検算器では多項式環と基底変更後の量子窓で四組の三次交差と全四次交差も直接計算し、本体の交差検査が零回であることを確認する。グラフ条件失敗時には窓の内外を直接法で区別する。verify_positive_rank_recognition.py は六平方の超過、有限の正例と負例、多項式環で直接法と照合する。
[両側への含意](../../sections/one_sided_cubic_test.tex)を用い、
[一辺の最大小行列式](../../sections/maximal_minor_profile.tex)の六次で有限性、
最大公約式で曲面以上を判定し、曲線なら八次で次数・種数・有限余長を求める。入力は
[有限側の再現手順](../../sections/finite_rank_recognition.tex) の256項。
`python3 computations/verify_edge_syzygy_ranks.py` で六次の相補小行列式と
一次係数関係を検算し、有限性を独立な七式法と乗法余核で比較する。曲線の数値も乗法余核二個で照合する。
一辺だけの例は四窓への延長の証明には使わない。
全入力判定の再検算には同じディレクトリの
`verify_finite_rank_recognition.py` と `verify_positive_rank_recognition.py` を使う。

## 曲線状一点支持と位数4

`python3 computations/verify_curvilinear_order_four.py` は [局所式](../../sections/local_curvilinear_symmetry.tex) の全64語の重複、五式の次数16までの再帰、四場合の有理式代入と終結式の最大公約数を有理数体上で検算する。出力は順に 1、D²、y²(y−1)²、(y+1)⁶ で、除外値の扱いは本文にある。この補足検算は十七成分の被覆に必要な計算群とは別である。
