# 外部入力：量子窓の認識と周期、成分と全次数AS認識

2026-12-15 / v62

作成：ChatGPT（as-decidability 側の関連研究担当）。一般認識の正本と再現コードは as-decidability に置き、本ノートは nc-p3 への仮定対応と使える範囲を記す。分類本体の主担当・優先課題・STATE・課題キューは変更しない。

## 一導分の全七係数と分数環での補正

as-decidability v0.122 [ffr-main、ffr-finite、ffr-chart、ffr-weyl](https://github.com/uedakazushi/as-decidability/blob/60ea2ff934e1d9d536ef94bad6f62d2f50b3d445/papers/sections/filtered-fractions.tex) を下記四重直線の一導分の通常の代表に適用する。周期四の折り畳みはこの代表をそのまま繰り返すものとする。分数の性質が任意の周期化やindexed同型で保たれるとは仮定しない。

$x,y,z$ は可換、$[x,w]=a x^2+b y^2,\ [y,w]=c x^2+d y^2,\ [z,w]=r x^2+sxy+t y^2$ とする。任意の七係数で多項式環の導分拡大なので、$w$ の個数で濾過すると随伴次数は多項式環であり、積の条件と標準次元を満たす。正則性は下記の既知のPBW判定から従う。各隅で
\[
 Y=y/x,\qquad Z=z/x,\qquad V=w x^{-1},\qquad D=x^4
\]
を使う。最初の三式の分子・分母に右から $x^3$ を掛ければ入力数は二以下。計算は通常の環の分数斜体で行える。$A=a+bY^2,\ B=c+dY^2,\ G=r+sY+tY^2$ とすると
\[
 [Y,V]=B-YA,\qquad [Z,V]=G-ZA,\qquad [D,V]=4DA .
\]
$Y,Z,D$ は可換で重み一、$V$ は重み三とすると補正は全て真に軽い。各文字を $1,Y,Z,V$ の一つと $x$ の積に書き、$x V=(V+A)x$ を使えば幅四の語は重み13以下の順序単項式の線型結合となる。従って ffr-chart は全係数で $L=2,m=1,H=13$ に固定できる。これらの変数の分数斜体は幅四の全閉路を含むため隅の分数斜体に等しい。

全係数零を除き、上の三つの交換子の少なくとも一つ $[P,V]=R$ が非零で、$R$ は $P$ と可換。従って $[P,R^{-1}V]=1$ である。ffr-weyl と同じ主記号の比、ffr-finite、トレースから、分数で独立な四変数量子多項式環を取る旧条件は成立しない。全係数零なら変数は可換で旧条件も成立する。交換子と重み、全係数零の判別、分数表示に必要な幅を点検した。これは分数による判定の適用域を分けるもので、既知の一導分の同型分類を変更しない。全窓への適用、上流の独立再監査・形式証明は未了。

## 整域窓の特殊化と単純のBetti数

as-decidability v0.121 [fct-survive、fct-four、fct-main](https://github.com/uedakazushi/as-decidability/blob/96d05e5b074e86588a3b23ba9ee6fdb454aa58d5/papers/sections/fraction-cutoff.tex) と [tpw-product、tpw-growth](https://github.com/uedakazushi/as-decidability/blob/96d05e5b074e86588a3b23ba9ee6fdb454aa58d5/papers/sections/top-products.tex) を適用する。$E$ は標準有限二次Frobenius四窓の有限双対、$C$ は経路環、$S$ は四つの頂点単純の和とし、$\beta_n=\dim\operatorname{Tor}_n^E(S,S)$ は内部次数を全て合計した値とする。

[十五次元閉包で有限四辺の候補](../../sections/finite_domain_specialization_parameters.tex) では、同節の thm:finite-domain-specialization-parameters の二条件に次の同値条件を追加できる。

- 接続できる非零な斉次経路の積が消えず、$\liminf_n\beta_n/n^5=0$ となる。

実際、標準正則で一隅が整域なら同定理の結論で積の条件が従い、$\beta_n=4\binom{n+3}{3}$ である。逆に、十五次元成分は一般点が標準正則なので fct-four で非正則性が排除される。積の条件を隅の二元の最高次成分に適用すると全隅が整域である。従ってこの増大と積の条件からも経路長48の中心元と有限検査の成立を得る。全幅の条件を含むので、元の有限検査の計算量の改善は主張しない。

同じBetti数の隔たりは、一般点が標準正則な任意の四窓族の積の条件を満たす特殊化で成立する。経路環が劣指数増大で非正則なら、初回の欠損一の非零な頂点成分を任意の非零経路でつないで、各正の欠損に非零な類を作れる。さらに一隅の分数斜体で幅0と4の閉路の和から入力数 $L$ 以下の四則式で独立な四変数量子多項式環を作れるときは、閉包を使わず [上界の整数計算](https://github.com/uedakazushi/as-decidability/blob/96d05e5b074e86588a3b23ba9ee6fdb454aa58d5/code/fraction_cutoff.py) による幅 $N(4,L)$ のbar検査で足りる。$L=1$ では $2^{87}$。全窓にこの変数や積の条件を仮定しない。標準有限候補、閉包、経路とBetti数の次数、両方向の含意を確認した。上流の分類全体の監査、打切り幅までのbar計算、形式証明、専門家査読は未実施。

## 有限四辺での順次中心の検査と経路の積

as-decidability v0.120 [fp-growth、fp-low、fp-four、fp-semi](https://github.com/uedakazushi/as-decidability/blob/1055eaa826acfc7323fcfcac620c62dd7846628e/papers/sections/finite-propagation.tex) を四窓に適用する。標準有限二次Frobenius四窓で、各始点の経路次元が標準であり接続可能な非零斉次経路の積が消えないことを幅 $9(w+1)$ まで確認すれば、標準複体は幅 $w$ まで完全となる。初回での同定は fp-four および [lv-compute](https://github.com/uedakazushi/as-decidability/blob/1055eaa826acfc7323fcfcac620c62dd7846628e/papers/sections/lifted-classes.tex) による。全窓認識も正則点の閉包もこの含意には不要である。

これを [十五次元閉包の整域窓](../../sections/finite_domain_specialization_parameters.tex) の thm:finite-domain-specialization-parameters に適用する。同定理の有限四辺の候補が標準正則で一つの隅が整域となるための必要十分条件として、次の二項も使える。

1. 経路長48の中心元四つが存在し、その剰余の各始点のHilbert関数が幅189まで $(1+z+\cdots+z^{47})^4$ の係数に等しい。
2. 総幅1737まで接続可能な非零斉次経路の積が非零である。

必要性は同定理で、積の条件は全幅で成立する。十分性では [順次中心の定理](../../sections/successively_central_cutoff.tex) の thm:successively-central-cutoff の順序表示による生成を使う。第一項で剰余は幅189以降零であり、順序表示の個数は全幅で標準値になる。十五次元成分の一般点が標準正則なので特殊化の経路次元は標準値以上、従って全幅で等しい。$1737=9(192+1)$ より標準複体の幅192までの完全性が得られ、元の判定の経路次元564までの条件も満たす。積の条件は有限個の射影空間の積での零点の不存在。既存算法より検査が軽いという主張はしない。

一般にも、標準正則な窓の閉包で全幅の積の条件が分かっていれば、正次数の頂点対角元四つが順に中心となり最終剰余が有限次元というだけで標準正則である。実際、同じ順序表示の個数は剰余の有限基底の各語につき各幅で $O(n^3)$ だから fp-four を適用できる。剰余のHilbert関数の指定も初回の完全性の仮定も要らない。全点で半素と分かる有効可構成部分族に対しては fp-semi により、下記の一般点が標準正則な族で欠損三により幅 $w$ までの失敗を検出する幅を正則部分の計算前に探索できる。全幅の一様な $w$ には別途根拠が要る。仮定、次数と順序表示の使用箇所を照合した。対象成分の上流の再監査、数値的な探索、形式証明、専門家査読、独立の新規性の確認は未実施。

## 半素な四窓では欠損三だけを調べる

複素数体上の二次Frobenius四窓の有限双対を $E$、その二次双対を $C$、頂点環を $S$ とする。各始点で $E$ の次元は $1,4,6,4,1$ とする。一般点が標準ASである既約有限型の族のうち、$C$ が半素な閉点で次が成立する。

$$
\text{標準AS}\quad\Longleftrightarrow\quad
\operatorname{Tor}^{E}_{n-3}(S,S)_n=0\quad(n\ge3).
$$

as-decidability v0.119 [lp-growth、lp-standard、lp-every、lp-four](https://github.com/uedakazushi/as-decidability/blob/d5669d7335824d69c22c84e4017316be4af7c4b7/papers/sections/lifted-pairs.tex) と [ds-reduced](https://github.com/uedakazushi/as-decidability/blob/d5669d7335824d69c22c84e4017316be4af7c4b7/papers/sections/derived-specialization.tex) を使用。経路次元が増せば半素性から欠損三が現れる。全幅で標準なら半素性により片側のsocleが零で、候補複体の第四段が消える。よって非標準ASなら全ての正の欠損が現れ、頂点単純の和のBetti数は全ての十分大きい段で指数的な下界を持つ。標準経路次元の場合のこの帰結には族の仮定も不要。欠損の有界性や正の列の有限濾過は要らない。第五点自体の半素性は仮定していない。

全点でこの仮定を満たす有効可構成な部分族では、[全窓認識](../../sections/global_as_orbits.tex) の thm:global-as-recognition で非標準AS部分を先に計算する。[ri-search](https://github.com/uedakazushi/as-decidability/blob/d5669d7335824d69c22c84e4017316be4af7c4b7/papers/sections/rank-intersection.tex) により、その部分から欠損三が幅 $N$ までに現れる点を除いた差の空性を $N=3,4,\ldots$ と調べれば停止する。有限bar検査で他の欠損を省ける。半素性自体の判定、全四窓での同じ一列による検査、数値としての検査幅は未確認。一般定理の仮定と本研究での適用を点検した。全窓認識の上流の再監査、形式証明、専門家査読、新規性の確定は未了。

## 第五点での欠損の非有界性

as-decidability v0.113 [br-split、br-klein](https://github.com/uedakazushi/as-decidability/blob/3fb2d296610cc18aaca4348c193a74989925475a/papers/sections/bar-retract.tex) を下記と同じ $t_*=36107/31164$ の四窓に適用した。四頂点に折り畳んだ有限双対 $E_*$ に対し、頂点二のYoneda代数から両次数 $(4,4)$ の四文字、$(7,8)$ の八文字の自由代数への分裂全射があり、
$$
\dim e_2\operatorname{Tor}^{E_*}_{4a+7j}(S,S)_{4a+8j}e_2
\ge \binom{a+j}{j}4^a8^j \qquad (a,j\ge0).
$$
従って任意の欠損が実現する。頂点零の三重積とは検出する頂点も異なる。幅八ではbar因子の幅を $(1,1,1,2,1,1,1)$ に取り、幅四での内部切断を避ける。端の積の消滅で全ての連結がサイクルになる。[有理数の検算](https://github.com/uedakazushi/as-decidability/blob/3fb2d296610cc18aaca4348c193a74989925475a/code/verify_klein_bar_retract.py) では制約行列の階数88、八評価を加えた階数96を二種類の実装で照合した。

四窓を含む族を調べる際、この点の上では基底の次元を増やしても相対完全性は回復しない。実際、可換Noether局所基底で有限双対が各幅有限自由、二次で最高対合が完全な四窓の族なら、左右どちらか一方での相対Koszul候補複体の完全性だけで閉点の欠損が基底の深さ以下になる（同稿 cfp-local の証明）。従って相対完全性を用いるなら、例えば先に初回幅四の不良点を除くことが考えられる。正則点の閉包に入ることと矛盾しない。残りの四点で同じ構成が働くかは未確認で、分類の他の部分には仮定しない。原稿と有限計算の点検であり、専門家査読・形式証明は未了。

## 経路次元の跳躍と第五点の三重積

as-decidability v0.111 [ds-flat、ds-cube、ds-reduced](https://github.com/uedakazushi/as-decidability/blob/8799fdd9665c480c41d5e3d489ac328b615623ab/papers/sections/derived-specialization.tex) を二項係数型四窓の特殊化に適用する。$E$ は幅四まで各始点で階数 $1,4,6,4,1$、最高対合が完全な二次代数の族で、$A=E^!$ とする。複素被約有限型基底で一般点が標準ASの既約族なら、閉点で経路次元が一か所でも増え、閉点の経路代数が半素のとき、必ず欠損三がある。実際、$d=4$ の ds-reduced で必要な消滅は欠損三だけである。全幅の相対完全性も増大の上界も使わない。

[第五点](https://github.com/uedakazushi/as-decidability/blob/8799fdd9665c480c41d5e3d489ac328b615623ab/papers/sections/klein-early-obstruction.tex)（kst-first-obstruction、kst-simple-torsion）の $t_*=36107/31164$ では、半素性を調べずさらに強い結論を得る。[tp-klein](https://github.com/uedakazushi/as-decidability/blob/8799fdd9665c480c41d5e3d489ac328b615623ab/papers/sections/top-projection.tex) の $h_0$ は一様化元 $t-t_*$ に消される元の像で、どの正冪も非零である。始点零、幅四の欠損一の類 $\alpha$ を収縮が $h_0$ となるように取ると、ds-cube で $\alpha^3 h_0^{m-3}\ne0$（$m\ge3$）。従って全ての $m\ge3$ で特殊点の有限双対 $E_*$ は
$\operatorname{Tor}^{E_*}_{4m-3}(S,S)_{4m}\ne0$ を満たす。$S$ は四頂点の次数零環である。初回幅四から無限個の幅への伝播であり、初回の上界への反例ではない。

一様化元と始点、四次の対合、三つの積の符号を照合し、原典の[数体での検算](https://github.com/uedakazushi/as-decidability/blob/8799fdd9665c480c41d5e3d489ac328b615623ab/code/verify_klein_cube.py)で跡と三乗の検出値が非零になることを確認した。高い幅の非消滅は三文字のbarサイクルによる。nc-p3の分類本体の計算には変更を加えない。

## 楕円四次の二段降下と一次行列の例外

数学版2350の [lem:sk-four-pencil、thm:sk-four-internal、thm:sk-four-all-fibers](https://github.com/uedakazushi/nc-p3/blob/77ea4a27c7ad193c7cbced8150c2300b8e94c426/sections/sklyanin_four_inputs.tex) の非退化表示を使い、移動点 $e$ を無限位数とする。$C$ は楕円四次、$\sigma(q)=q+e$、$\mathcal L=\mathcal O_C(1)$、$o=(1:0:0:0)$ は曲線外の座標点とする。as-decidability v0.110 [ts-main、ts-effective、ts-four](https://github.com/uedakazushi/as-decidability/blob/16af03d53cf3c8ddae276c69aac8faf8943c102a/papers/sections/two-step-action.tex) で、この四窓には補助次元四の二変数への二段降下の有限証明書がある。直線束の切断を掛ける移動と $o$ での評価から作る移動を区別する。後者は $q$ の一つ前の点 $\sigma^{-1}q$ を使う。次節の一段降下の排除と両立する。

**4行4列の一次行列の族。** $\mathcal F\in\operatorname{Pic}^4 C$ に対し
$T(\mathcal F)=\ker[H^0(\mathcal F)\otimes\ker o\to H^0(\mathcal F\mathcal L)]$
と取る。全点で次元四である。$\mathcal F\not\simeq\mathcal L$ では基点なしの鉛筆を使う。一致する場合も、この四窓では $Q_0=\sum X_i^2$ が曲線上で消えるので $X_0^2$ を除いた二次単項式で全切断を張る。実際、完全交叉の二つの独立な二次式を除いた次元は $10-2=8$ で、切断の次元と一致する。従って全点で束の基底を局所的に取り、包含を右の自由加群の写像 $A(-1)^4\to A^4$ に延ばせる。

[ts-square、ts-exception](https://github.com/uedakazushi/as-decidability/blob/16af03d53cf3c8ddae276c69aac8faf8943c102a/papers/sections/two-step-action.tex) から、この行列は $\mathcal L$ の一点だけで非単射で、そこで内部次数二の核は一次元である。次数二での $40\times16$ の線型写像の階数が15となる点が、集合として例外を尽くす。同じ整域上の任意の4行4列の一次行列なら内部次数10で単射性を判定できる。階数軌跡のスキーム構造は主張しない。

余核を $N(\mathcal F)$ とする。例外以外で級数は $4/(1-t)^3$ である。さらに $\mathcal F\not\simeq\mathcal L,(\sigma^{-1})^*\mathcal L$ で $N(\sigma^*\mathcal F)(-1)$ が単射で入り、商は生成元と関係と第二関係の数が $4,8,4$ の線型加群である。$\operatorname{Pic}^4 C$ 上でこの移動は $-4e$ による並進だから、通常表示を二捩れだけ変えても移動量は変わらない。これは倍点の条件から従う帰結で、移動量だけで四窓を分類する主張は含まない。

次節のKlein捩りでは [ft-transfer](https://github.com/uedakazushi/as-decidability/blob/16af03d53cf3c8ddae276c69aac8faf8943c102a/papers/sections/flag-twist.tex) の次元二の完全関手をこの表示に適用する。写像は $8\times8$ になり、同じ一点で次数二の核が二次元、他では単射となる。これは関手が次数ごとに二重化し、自由加群を自由加群に移すためである。捩った曲線の点対応を仮定しない。表示と $Q_0$、並進の符号、自由加群のシフトを照合し、原典側の[係数検算](https://github.com/uedakazushi/as-decidability/blob/16af03d53cf3c8ddae276c69aac8faf8943c102a/code/verify_two_step_action.py)を確認した。有限位数への延長は未確認。

## 四窓の一段降下とKlein四元群による捩り

全整数位置で一定の正の補助次元をとり、二次関係を保つ一文字の全射で何らかの標準三次元正則点へ降りられるかを考える。周期も補助次元の上限も課さない。位置別の文字の基底変更で不変であり、比較は補助空間をテンソルして合成できる。この条件は次の二群の四窓を分離する。

- 数学版2347の [thm:sk-four-internal、thm:sk-four-all-fibers](https://github.com/uedakazushi/nc-p3/blob/32161814421b6fb561f09a24292d47abc8d413a9/sections/sklyanin_four_inputs.tex) の非退化な四生成Sklyanin表示で、楕円四次上の移動点が無限位数なら、全ての添字保持同型な表示で降りられない。倍点の無限位数と同値なので二捩れによる曖昧さは残らない。中心二次正則列で割った切断環は次数四であり、as-decidability v0.109 [ed-main、ed-curve](https://github.com/uedakazushi/as-decidability/blob/bddd191a5c824d63f896f242acc08897d58fdf34/papers/sections/elliptic-no-descent.tex) が適用できる。有限次元単純の有限性には同所の Smith–Staniszkis の外部入力が必要である。
- [thm:quantum-indexed-all](https://github.com/uedakazushi/nc-p3/blob/32161814421b6fb561f09a24292d47abc8d413a9/sections/quantum_indexed.tex) の量子四窓は全て一文字を消して三変数量子多項式環へ降りる。比較先の可換性を要求しないので三角積の位数によらない。

この分離は両側をそれぞれ有限アーベル群で有限回コサイクル捩りしても有効である。実際、積に $\alpha(g,h)$ を掛ける捩りで、捩った側から元の側へは [ft-transfer](https://github.com/uedakazushi/as-decidability/blob/bddd191a5c824d63f896f242acc08897d58fdf34/papers/sections/flag-twist.tex) の $P_gP_h=\alpha(g,h)P_{g+h}$ を使い、$u\otimes x_g$ を $x_g\otimes uP_g$ に送る。逆方向には $\alpha^{-1}$ の射影表現を使う。各々の一文字は同型で二次関係を保つ。従って前者の四窓から後者への比較も存在しない。この帰結は補助次元を固定したときの不変性を含まない。

特に四文字のKlein次数を $0,(1,0),(0,1),(1,1)$ とすれば対をなす二項の次数が一致する。$\alpha((a,b),(c,d))=(-1)^{bc}$ には $P_{(a,b)}=Z^aX^b$、$Z=\operatorname{diag}(1,-1)$、$X$ は二座標の交換行列を両方向で使える。従ってこの捩りを施した無限位数の例では、可換二変数への直接比較は [mv-four](https://github.com/uedakazushi/as-decidability/blob/bddd191a5c824d63f896f242acc08897d58fdf34/papers/sections/moving-targets.tex) と合成してサイズ八で存在し、逆方向に合成すると全てのサイズ $m$ に $4\mid 2m$ が必要である。三次元を経る分解は全サイズで不可能である。最小の直接比較サイズまでは決定していない。

四窓の表示、移動点の条件、二本の中心元、捩りと合成の向きを照合し、上の四行列の積を全16組で検算。全次数AS認識の既存証明を変更せず、有限位数のSklyanin表示にはこの排除を適用しない。

## 三角積で決まる全サイズと楕円型での排除

数学版2345の [thm:quantum-indexed-all](https://github.com/uedakazushi/nc-p3/blob/5a4661992ef24d4eb5f67e4b2f0c9b2f84b0e8af/sections/quantum_indexed.tex) で使う三角積から、量子四窓を可換三変数多項式環へ降ろす [oa-moving](https://github.com/uedakazushi/as-decidability/blob/1d545afcf74969570c859b4b4db8a1c168447e30/papers/sections/one-step-action.tex) の全補助次元を計算できる。比較行列は位置ごとに動かしてよい。四つの三文字集合に対し、向きを一つずつ選び三角積の位数を取る。**有限の位数の非負整数結合のうち正のもの**が答えである。実際、as-decidability v0.108 [mv-sizes](https://github.com/uedakazushi/as-decidability/blob/1d545afcf74969570c859b4b4db8a1c168447e30/papers/sections/moving-targets.tex) の指数和零の格子は各三文字で階数二、三角積の位数 $h$ が有限なら交代形式の根基は格子の $h$ 倍であり指数は $h^2$ となる。向きの反転・添字の置換とも答えを変えない。例えば交換式 $x_i x_j=q_{ij}x_jx_i$ で $q_{01}=q_{02}=q_{03}=1,\ q_{12}=-1$ とし、$q_{13}=q_{23}$ を原始三乗根とすれば、位数は $2,3,3,2$ なので全ての $m\ge2$ が可能である。比較先を任意の三次元正則点に広げれば、一文字の削除で $m=1$ にもなる。

一方、[mv-sklyanin、mv-four](https://github.com/uedakazushi/as-decidability/blob/1d545afcf74969570c859b4b4db8a1c168447e30/papers/sections/moving-targets.tex) により、無限位数の四次元Sklyaninの標準四窓からは、全非零経路を可逆な一定サイズの行列に送る積を保つ線型評価がある三次元正則点には全サイズで降りない。さらに無限位数の三次元Sklyaninへ降りる場合は **$4\mid m$** が必要である。実際、[oa-elliptic](https://github.com/uedakazushi/as-decidability/blob/1d545afcf74969570c859b4b4db8a1c168447e30/papers/sections/one-step-action.tex) で二変数へ降りるサイズ三の全射を合成すると、補助空間はテンソル積で、関係を保つ全射のサイズは $3m$。四次元から二変数への直接比較には $4\mid 3m$ が必要である。この議論では二段を合わせた写像には一段用の単射条件を課さない。

数学版2345の量子同型判定の向きと置換、四つの位数、合成の向きと直接比較の仮定を照合。量子の場合は外部の [検算](https://github.com/uedakazushi/as-decidability/blob/1d545afcf74969570c859b4b4db8a1c168447e30/code/verify_moving_targets.py) にこの三角積を含めた。この整除条件を満たしても三次元へは降りないことは上の全比較先の排除で確定した。全17成分の比較先の決定、上流全依存の再査読は未了。

## 動く比較で三次元へ降りる条件と有限な辺

複素数体上の標準14641型の二次Koszul左右AS正則な indexed 代数 $A$ を取る。as-decidability v0.107 [oa-moving](https://github.com/uedakazushi/as-decidability/blob/afa655c6cbfde51a535eba301d9aa0abc37f4b4f/papers/sections/one-step-action.tex) で、各位置に補助空間 $H_i$（共通次元 $m$）と全射 $L_i:H_i\otimes V_i\to W_i\otimes H_{i+1}$ を持ち、二次関係を保ち、先頭の $L_i$ が $H_i\otimes R_i$ 上で単射となる比較を考える。$W_i$ は標準AS三次元の比較先の文字空間。周期を要求せず、固定 $m$ ごとに比較先も量化した存在域が有効可構成である（同 [prop:three-dimensional-effective-open](https://github.com/uedakazushi/as-decidability/blob/afa655c6cbfde51a535eba301d9aa0abc37f4b4f/papers/sections/low-and-certificates.tex)）。比較自体が正則性の十分条件となり、四次元の全体認識を必要としない。

**$m=1$ の存在条件は、指定した一辺で $xV_2=V_1y$ となる二直線 $[x],[y]$ の存在と同値である。** 実際、二全射の核をこの二直線とすると、六関係の像は三関係に入る。従って $x\otimes V_2+V_1\otimes y$ の七次元中少なくとも三次元が関係であり、$\dim(xV_2+V_1y)\le4$。数学版2344の [thm:all-as-semistable](https://github.com/uedakazushi/nc-p3/blob/a609eaafe5fc7907f27b8038954c4481645c130d/sections/all_as_semistability.tex) により純関係がないので各辺の積は四次元である。逆にこの等式から [lem:edge-normal-pair](https://github.com/uedakazushi/nc-p3/blob/a609eaafe5fc7907f27b8038954c4481645c130d/sections/edge_weight_limits.tex) と [thm:regular-normal-linear](https://github.com/uedakazushi/nc-p3/blob/a609eaafe5fc7907f27b8038954c4481645c130d/sections/regular_normal_linear.tex) により全位置での正則正規直線列とAS三次元の商を得る。商写像は純関係がないため先頭の単射条件も満たす。従って標準AS四窓の中では、上の階数四以下の閉条件を二つの射影空間から固有射で射影するだけでこの部分を認識できる。

指定辺の点対のスキームが有限なら $m=1$ は不可能である。実際、商の二つの射影平面上で三本の双一次式を解くと、第一の平面上の係数行列の三次行列式は恒等零か曲線を持ち、いずれも元の辺に無限個の点対を与える。一方、一般の四変数可換二次完全交叉の二次双対ではこの辺は有限である。二次式の張る空間を $U\subset\operatorname{Sym}^2(V^*)$ とすると、点対の条件は積 $pq\in U$。$\mathbb P^9$ で階数二以下の対称行列の軌跡は余次元三（像の二平面に四次元、そこでの射影二次式に二次元）であり、一般の $\mathbb P(U)$ とは有限交叉で、各積の順序付き分解は射影的に高々二通りである。それでも同 [oa-clifford](https://github.com/uedakazushi/as-decidability/blob/afa655c6cbfde51a535eba301d9aa0abc37f4b4f/papers/sections/one-step-action.tex) により $m=256$ で三変数多項式環へ降りる。従って行列を許すと、この認証域は真に拡大する。

両方向の仮定、二次双対の積条件、次元と固有性を照合した。256の最小性、全17成分での存在、一般の $m$ の閉性を主張しない。上流の全依存の再査読は未了。

## 群次数を保つ閉軌道と一辺での捩り

複素数体上の標準AS四窓 $w$ に有限群の次数分解を各位置で与え、最高次の台の全ての語で群次数の順序積を単位元とする。群は非可換でもよい。正規化二重コサイクル $\alpha$ による $w^\alpha=D_4^{-1}w$ は as-decidability v0.106 [cc-step](https://github.com/uedakazushi/as-decidability/blob/6febf85f9d822a7a24b9b65cd840f6b73193e010/papers/sections/compact-comparisons.tex) により再び標準AS四窓である。指定辺 $R$ は $D_2^{-1}R$ となる。ここで $D_2$ は次数 $(g,h)$ の成分に $\alpha(g,h)$ を掛ける。

数学版2342の [thm:edge-polystability](https://github.com/uedakazushi/nc-p3/blob/5f53a0165e5f97a9354751e355df0993bf7eb260/sections/edge_stability_equivalence.tex) と cc-step を両方向に使えば、**指定辺の多重安定性はこの捩りで不変**である。さらに半安定商の代表を次のように同時に取れる。各位置で次数分解を直交化し、次数を保つ特殊線型群の積 $H$ を取る。$\overline{Hw}$ でノルム最小の $w_*$ を取ると、全AS半安定性から非零で、[thm:affine-as-limits](https://github.com/uedakazushi/nc-p3/blob/5f53a0165e5f97a9354751e355df0993bf7eb260/sections/affine_as_limits.tex) からAS窓である。次数の台の条件は閉で、各位置のGram行列はブロック対角だから、$H$ 方向の微分の消滅から $w_*$ は全群で均衡する。しかも $H$ と $D_4$ は可換で、$D_4^{-1}w_*$ は捩った軌道の閉包に入り、cc-step で多重安定である。

従って $w_*$ の指定辺を $R_*$ とすれば、両辺の半安定商での閉軌道代表を $R_*,D_2^{-1}R_*$ に取れる。実際、辺への射の連続性で元の辺の軌道閉包に入り、上記一辺の定理でそれぞれ多重安定である。捩るたびに新しく四枠の閉軌道を探索する必要はない。ただし次に用いる次数分解に合わせた代表を取る。任意の無標識の閉軌道代表に同じ行列を作用させてよいとはいえない。安定化群の次元の保存や一辺だけの次数分解の延長は結論しない。

二切断の変換、総次数の順序、ノルム最小化と辺への射の仮定を照合。外部で位数8の二面体群の長さ四の係数も検算した。全17成分の間でのこの対応の列挙、両原稿の全依存の再査読は未実施。

## スカラーの旗がある標準AS窓の閉条件

as-decidability v0.105 [fl-main、fl-grade、fl-recognize](https://github.com/uedakazushi/as-decidability/blob/2eba56b7e9950d81adef28beafd46040a560582a/papers/sections/flag-limits.tex) を二次14641型Frobenius候補に適用する。各位置で文字の完全旗を取り、$h_i$ は順に $0,4,7,9,10$。幅 $i$ のKoszul交叉で先頭が $F_i$ に入る非零元を要求し、$\dim F_i V\le h_i$ とする。次の旗との条件 $\dim(F_{i-1}V+F_iF'_{i-1})\le h_{i-1}$ を全段で固有反復する。次の旗は段により変わってよい。全位置で旗が残る閉集合を $T$、残ったどれかに $\dim F_i V<h_i$ の段がある部分を $B$ とする。

[全標準AS窓の辺の定理](https://github.com/uedakazushi/nc-p3/blob/0144431e61c6a3672eeb67401d7af07b46446f1d/sections/all_as_semistability.tex) （thm:all-as-semistable）から、標準AS窓では幅二に非零の純関係がなく、幅三の非零元の第一切断の階数は三以上である。後者は最高次に直前の一文字を代入し、点対応の射影ファイバーの線型核の次元が一以下であることを使う。幅一と四は自動。従って fl-main により、標準AS部分を $K$ とすれば
\[
               T\cap K=T\setminus B
                 =\{\text{スカラーの動く旗の族を持つ候補}\}.
\]
特に右Noether性やgradeの仮定は不要で、標準AS点への特殊化では旗が残る。各成分や交叉にこの閉条件を課すときは、各点ごとに無限の旗の族を探索する必要がない。全標準AS窓がこの条件を満たすとは主張しない。

[mt-main、mt-ci](https://github.com/uedakazushi/as-decidability/blob/2eba56b7e9950d81adef28beafd46040a560582a/papers/sections/matrix-transfer.tex) と [mb-main](https://github.com/uedakazushi/as-decidability/blob/2eba56b7e9950d81adef28beafd46040a560582a/papers/sections/clifford-bounds.tex) の別の応用もある。四文字の多項式環を四本の二次正則列で割った可換完全交叉の二次双対では、補助次元 $2^8=256$、周期四で行列係数により多項式環の四窓と比較できる。この比較を有限周期で行う補助次元は常に偶数である。一方、系の射影三平面は階数二以下の対称行列の軌跡（余次元三）に必ず会い、最小巡回商上界は一である。したがって点加群の存在だけではこの比較を補助次元一に縮められない。比較はbar条件を移すものであり、四窓同型判定の代用にはならない。二本の二次式のみで割る曲線の場合はこの適用の範囲外。

四つの幅、五つの次元、階数二の余次元、指数と外部定理の範囲を照合。十七成分での旗の存在域の消去、最小の比較サイズの計算、上流全証明の第三者査読は未実施。

## 全四窓での隣接条件と幅五の微分

二次14641型Frobenius四窓で、標準AS性を仮定せず [ns-main](https://github.com/uedakazushi/as-decidability/blob/7fe59c0892727042d669ca278df6ceae21a57540/papers/sections/np-socle.tex)（as-decidability v0.76）を使える。指定元と二次関係を保つ後続作用 $Z_i$ を各位置に固定し、$L_i$ を補助次元 $m$ の空間とする。全位置で np-rank の隣接条件と指定条件を課すなら、各 $t$ で次が必要である。

- $Z_t$ は $4m$ 次正方行列で、階数は $8$ 以上 $4m-1$ 以下。特に $m\ge3$。実際、$U_{t-1}\otimes B_t\subset\operatorname{im}Z_{t-1}$ と $2\le\dim B_t<m$ による。$B_t$ は $z\in\ker Z_t$ のうち $U_{t-1}\otimes z$ が $(Z_{t-1}\otimes1)(L_{t-1}\otimes R_{t-1})$ に入るものの、最後の文字を縮約した係数の張る空間。$u_t\in B_t$ も必要であり、$6m$ 次元の関係入力と一文字の核・像から先に計算できる。
- 幅五の左右の Koszul 候補二重複体で、右から先に取った $(4,1)$ の類に、第三段の $(1,3)$ または第四段の $(0,4)$ への非零微分がある。二重複体のこれら三位置の項の次元は順に $4m,64m,4m$ であり、微分の定義域・値域はその部分商である。幅五の最高次の単射だけで議論できるので、全次数の完全性は使わない。

下記の標準AS四窓の三文字への制限では [nl-main](https://github.com/uedakazushi/as-decidability/blob/7fe59c0892727042d669ca278df6ceae21a57540/papers/sections/np-lines.tex) に注意する。安定核の両種の点列と定数行列への移行の不可能性が揃っても、隣接条件で失敗する三文字の作用がある。これが四文字での作用へ延長するとは仮定しない。上記の検査は四窓の補助行列を選別する必要条件であり、標準AS四窓自体の排除条件ではない。固定出典の等式・次数・次元を照合した。

## 正則四窓で非周期認証に必要な中心元の条件

下記の標準AS四窓 $S(1,2,3)[z]$ について、[np-path、np-rank](https://github.com/uedakazushi/as-decidability/blob/a0d4ce1793fdeaf53f192bf98227bcf7fab41855/papers/sections/nonperiodic-projection.tex) の階数 $m$ 以下の認証があると仮定する。as-decidability v0.74 の [nc-powers、nc-limit、nc-obstruction](https://github.com/uedakazushi/as-decidability/blob/a0d4ce1793fdeaf53f192bf98227bcf7fab41855/papers/sections/np-central.tex) と [pme-polynomial](https://github.com/uedakazushi/as-decidability/blob/a0d4ce1793fdeaf53f192bf98227bcf7fab41855/papers/sections/pm-elliptic.tex) の包含・射影を適用する。代数閉拡大体 $k$ 上で、複素数体を固定する自己同型により $P$ 段ずつ移る認証を選べる。必要なら $P$ を四の倍数にする。各入力を $A=S(1,2,3)$ に制限し、各出力で $z=0$ とすれば、指定元・二次関係・隣接条件がそのまま $A$ の条件になる。

$g$ を $A$ の三次中心元とし、制限後の作用を $Z_i$ とする。$C=mP-1$、$T_{i,n}=g^{-n}Z_i(g^n)$ と置くと、各成分は全ての $n$ で次元 $\binom{3C+2}{2}$ の $g^{-C}A_{3C}$ に属する。従って $g^C T_{i,n}$ は、次の三文字での $Z_{i+3n}(g)$ を右から掛けて $g$ で一度割るだけで、同じ次数の行列に更新できる。各 $n>0$ に対し、成分の張る空間上の汎関数を $1$ で正規化し、左右の一文字乗法の後でも共通に値を取れるかを調べる nc-obstruction の線型系は、任意の連続 $P(m^2+1)$ 辺で不整合でなければならない。分母を払った乗法は幅 $3C+1$ までで扱える。特に一つの正の $n$ で全位置の $T_{i,n}$ が定数行列になる表示は除外できる。

固定出典の仮定、制限後の乗法、次元と区間長を照合した。全ての冪での不整合を有限個の冪で代用していない。これだけでは非周期認証の有無や、一般の四窓での被覆は決まらない。

**安定核に対する追加の排除。** 同じ制限後の列に as-decidability v0.75 の [nk-main、nk-points、nk-tail、nk-project](https://github.com/uedakazushi/as-decidability/blob/e5c964075f50b325e61066b821c3fc420c6c2138/papers/sections/np-kernel.tex) を適用する。左斉次分数上で $Z_i(g^n)$ を右から掛ける写像の核を取ると、その次元は各 $i$ で $n$ とともに増加または一定である。連続する $P$ 位置の次元の和が一度停滞すれば全位置で安定する。実際、次の核は三段先の核の $Z_i(g)$ による逆像であり、係数変換は次元を保つ。和は $mP$ 以下なので $n=mP$ で十分である。

従ってこの表示では幅 $3mP$ の積の分数上の階数が、四つの始点を含む全位置で $1$ 以上 $m-2$ 以下でなければならない。さらにその核を $A^m$ に引き戻し、左の $g$ で割って楕円曲線の一般点を取ると、右からの点列の部分商として並進 $y=x+c$ と、有限被覆上で $\deg y<\deg x$ となるものの両方が必要である。特に中心元が全位置で可逆な案は外せる。三文字への制限、係数周期と核の逆像を照合した。これは四窓の標準AS性そのものを否定せず、任意の $m,P$ に一様な判定幅を与えてもいない。

## 四窓での二つの次元判定と基底上の捩れ

固定出典は as-decidability v0.88 の [cor-width、cor-source、cor-ass、cor-torsion](https://github.com/uedakazushi/as-decidability/blob/f2dc0baa01c08ce802e712561d7c93aeb268f9b6/papers/sections/cokernel-recognition.tex) と [有理数上の検算](https://github.com/uedakazushi/as-decidability/blob/f2dc0baa01c08ce802e712561d7c93aeb268f9b6/code/verify_cokernel_recognition.py)。四頂点を残した二次14641型Frobenius四窓 $E$ と $A=E^!$ で、$P_i=E_{i+1}^\vee\otimes_S A(-i-1)$、$L_i=\operatorname{coker}(P_{i+1}\to P_i)$ とする。$P_4=0$。次の次元は四つの始点の合計である。

- $L=A\oplus\bigoplus_{i=1}^3 L_i^{\oplus2}$ の各幅で $4+4((1+t)^4-1)/(1-t)^4$ の係数以下の本数で生成できることが標準AS性に必要十分である。最初に超過する幅と超過量は、最初のbar失敗幅とその幅の非対角Tor次元の合計に等しい。
- 三つの $L_i$ を一つずつ取り、生成次数を一に揃えて一つの始点から出す二次代数では、予測級数は $1+4((1-t)^4+16t)/((1+t)(1-t)^4)$ になる。最初の非線型段の一つ先で超過する。上記の検算は出典側のパラメータ $36107/31164$ の例で、幅四で前者が $632-628=4$、後者が $840-836=4$ となることを確認した。
- 一般点が標準ASの被約曲線では、$L$ の係数の捩れだけで初回失敗幅を検出できる。曲面なら $A\otimes_R L$ の二重幅の最大成分を使う。いずれも片側相対完全性を別途仮定しない。有限表示の右加群であっても、その係数の捩れの生成幅を有効に抑えるには別の論証が要る。

四頂点への係数の代入、二つの重複度と次数移動、幅四の再現出力、曲線と曲面の因子数を点検した。十七成分の被覆や内部検査幅の数値を更新するものではない。

## 特異な基底も含む四窓の局所判定

固定出典は as-decidability v0.91 の [cfp-local、cfp-persistence、cfp-curve、cfp-cutoff、og-open](https://github.com/uedakazushi/as-decidability/blob/f8905d0b5a56ead781b2d1fc5f38cd49d8da5b8f/papers/sections/central-fp-test.tex)、[og-main、og-finite、og-one](https://github.com/uedakazushi/as-decidability/blob/f8905d0b5a56ead781b2d1fc5f38cd49d8da5b8f/papers/sections/one-gap.tex)。局所環 $D$ は複素数体上のNoether局所環でよく、特異点や非被約な基底を許す。二次14641型Frobenius四窓の各成分は頂点ごとに有限自由で、最高対合を持つとする。四頂点を残す折り畳みで $A$ を相対二次双対、$C=A/\mathfrak m A$ を閉点の双対とする。

- 閉点が標準ASであることは、片側相対Koszul複体が全幅で増大先を分解し、かつ $C$ の左右の少なくとも一方の $A$ 上の射影分解の第零〜第三項を有限生成に取れることと同値である。二つの側は別々に選べる。実際、$d=4$ なので必要な段は $d-1=3$。四頂点の各行は最高幅への積が完全対合であり、閉点でのKoszul性と標準AS性が対応する。
- 特に片側相対完全性を仮定すると、極大イデアルの生成元を並べた行列 $A^h\to A$ の核が左右の少なくとも一方の版で有限表示ならば十分であり、必要でもある。核の有限表示は上の分解の第二・第三項を与える。逆に標準ASなら全幅で平坦なので、核は係数環上の同じ行列の核を基底変更したものである。滑らかな曲線なら一様化元 $z$ だけを用い、判定対象は $(0:_A z)$ 一つとなる。
- 同じ相対完全性の下で、閉点が非標準ASなら、閉点の左右の候補複体のそれぞれで、固定頂点の第二または第三段に任意に高い内部次数の障害が残る。頂点と段は側ごとに選ぶ。さらに閉点の有限双対上で単純のTorの内部次数と段の差の最大値を実現する幅を $w$ とすると、各側で長さ $w+4$ のどの正の内部次数区間にも正のホモロジーがある。区間ごとに頂点と段は変わりうる。差は基底の深さ以下であり、滑らかな曲線では一なので、初回失敗幅を $w$ に使える。この場合 $(0:_A z)$ は左でも右でも有限表示でない。
- 族で相対二次双対が右次数付き coherent なら、右相対複体の正のホモロジーの生成次数上界をそのまま検査幅に使える。左でも同様である。相対完全性やこの上界の有限認証は別途必要である。

具体的に [kst-first-obstruction](https://github.com/uedakazushi/as-decidability/blob/f8905d0b5a56ead781b2d1fc5f38cd49d8da5b8f/papers/sections/klein-early-obstruction.tex) の $t_*=36107/31164$ では、初回は幅四で $\operatorname{Tor}_{3,4}$ が各始点で一次元。相対完全性を仮定しなくても、いずれか片側の正のホモロジーが $a+1,\ldots,a+8$（$a\ge4$）で零なら、og-finite で幅八以上 $a+4$ 以下に差が二以上のTorがある。従ってその場合は、この特殊点を持つ滑らかな曲線上での片側相対完全性は不可能である。[幅四での相対完全性](https://github.com/uedakazushi/as-decidability/blob/f8905d0b5a56ead781b2d1fc5f38cd49d8da5b8f/papers/sections/koszul-homology-openness.tex) だけでは全幅を結論できない。八幅の消滅が成立するかは未確認である。

左右の分解、曲線での二段のずれ、消滅区間の幅とTorの次数を照合し、上記の余核の有理数計算も出典側で再実行した。以下の滑らかな場合の結果を強める外部入力であり、[全窓認識](../../sections/global_as_orbits.tex) の検査次数16、21の意味は変更しない。

### 第三段の有限性と単純のBetti数

as-decidability v0.92 の [lv-compute、lv-gap、lv-high、lv-betti、lv-test](https://github.com/uedakazushi/as-decidability/blob/b17754fdb20ab8a18fa84e46269ed1b22c6538df/papers/sections/lifted-classes.tex) を同じ四頂点に適用すると、次のように検査を絞れる。各文字は位置を一つ進め、最高幅と頂点数はいずれも四である。

- 上と同じ局所基底で片側相対完全性を仮定する。閉点の標準AS性と、閉点での片側の候補複体の第三段のホモロジーが全幅合計で有限次元であることは同値である。第二段を調べなくてよい。最高対合により右候補複体の第三段は、シフトと頂点置換を除いて左 $C$ 上の $\operatorname{Ext}^1_C(S_k,C)$ に一致する。$S_k$ は閉点の四頂点単純の和である。従って非標準ASなら各側の第三段で、ある固定頂点に任意に高い幅の失敗がある。
- 滑らかな曲線では $Z=(0:_A z)$、$S=D^4$ として $\operatorname{Tor}^A_1(S,Z)$ と $\operatorname{Tor}^A_1(Z,S)$ の少なくとも一方の合計有限次元性と同値になる。二段の次元移動で第三段に戻る。$Z$ の生成元の有限性を先に仮定しない。非標準ASなら各側で、初回幅を $s$ として長さ $2s+7$ の各区間に、第三段か第四段でコバールの正の欠損の類から持ち上がらない類がある。これは $q=1,w=s,d=v=4$ による。第一の判定と違いこの区間ごとに第三段だけを指定する主張ではない。
- 相対完全性を仮定しなくても、標準AS点の閉包で片側の全ての類が持ち上がるとき、非標準ASなら閉点の有限双対上で単純の第 $n$ 段のBetti数は十分大きな $n$ で $\epsilon n^4$ 以上となる（$\epsilon>0$）。標準ASなら $4\binom{n+3}{3}$。片側の正のホモロジーが一段に限られるなら持上げは自動である。閉包の仮定には各幅の各終点の経路次元が特殊化で減らないことを使う。

固定出典の巡回頂点、第三段と一次のExtの左右、区間の長さ、Betti数の段を照合した。これらは全幅の有限次元性や増大の証明を使う判定であり、全窓認識の有限検査をこの方法だけで再構成したものではない。

## 曲線と曲面での非標準AS点と冪零イデアル

固定出典は as-decidability v0.94 の [na-main、na-cut、na-dvr、na-one、na-pair、na-surface](https://github.com/uedakazushi/as-decidability/blob/d602a6ef747ab98227b0b4282dc2bf2996286025/papers/sections/normal-annihilator.tex)、[tp-top、tp-bound、tp-klein](https://github.com/uedakazushi/as-decidability/blob/d602a6ef747ab98227b0b4282dc2bf2996286025/papers/sections/top-projection.tex)。上と同じ四頂点の二次14641型Frobenius族で、片側の相対候補複体が全幅で増大先を分解するとする。相対二次双対 $A$ の coherent 性は不要である。

- 滑らかな曲線の閉点で非標準ASなら、一様化元 $z$ に対して全幅の捩れの最小の正の指数 $r$ があり、$J=(0:_A z^r)$ は $J^3=0$ かつ閉点の二次双対 $C$ への像は $\bar J\ne0$、$\bar J^2=0$ である。従って $A$ と $C$ のいずれかが半素なら標準ASである。頂点対ごと、幅ごとに像の次元は指数 $r$ の基本因子の個数に等しい。任意次元の複素有限型基底でも閉点の欠損が高々一なら、非標準AS点の $C$ に二乗が零となる非零斉次両側イデアルがある。
- 滑らかな曲面では、非標準AS点の $C$ に四乗が零になる非零斉次両側イデアルがある。一般の直線に切った後の相対完全性は仮定しない。最高対合により対角分解の第四段からの射影が零なので、二ブロックで積を消せる。滑らかな任意次元でも閉点の欠損が高々二なら同じ結論である。
- [ps-spectral、ps-torsionfree](https://github.com/uedakazushi/as-decidability/blob/d602a6ef747ab98227b0b4282dc2bf2996286025/papers/sections/parameter-socle.tex) より、曲線上で $Y=(0:_A z)$ には $\operatorname{Tor}^C_1(Y,Y)=\operatorname{Tor}^C_2(Y,Y)=0$ と $\operatorname{Tor}^C_3(Y,Y)\simeq Y^{\otimes_C 3}$ が必要である。滑らかな三次元で $A,C$ がともに半素なら標準ASとなる。さらに滑らかな任意次元で $C$ が半素でも非標準ASなら、[hc-main](https://github.com/uedakazushi/as-decidability/blob/d602a6ef747ab98227b0b4282dc2bf2996286025/papers/sections/higher-cuts.tex) で $N=3$ となり、第三段か第四段の係数のTorの一元生成部分加群から非零片側イデアルへの全射が必要である。左右で段は異なってよい。

**既知の第五点の判定。** [kst-simple-torsion](https://github.com/uedakazushi/as-decidability/blob/d602a6ef747ab98227b0b4282dc2bf2996286025/papers/sections/klein-early-obstruction.tex) の $t_*=36107/31164$ では、幅四で各頂点に指数一の基本因子がある。始点零で関係挿入行列の導関数から取る像 $h_0\in e_0 C_4 e_0$ は冪零でない。[検算コード](https://github.com/uedakazushi/as-decidability/blob/d602a6ef747ab98227b0b4282dc2bf2996286025/code/verify_klein_cube.py) の基底で、二文字ずつの係数行列 $H$ と検出用の汎関数の行列 $S_\lambda$ は $\operatorname{tr}((S_\lambda H)^2)=-272317384912/141499521$ を与える。従って $h_0^2\ne0$。幅八まで片側の相対完全性が成り立てば、tp-bound でこの積は消えるので、左右とも幅八までに相対完全性を失う。初回幅の確定は不要である。

**相対完全性を仮定しない適用。** 既約被約な四窓の族で一般点が標準AS、閉点である始点・幅 $n$ の経路次元が $\binom{n+3}3$ を超えれば、対応する相対加群は非自由である。閉点で欠損が有界、経路代数が劣指数増大で、接続可能な非零斉次経路の積が常に非零とする。[frg-main、frg-path、frg-local](https://github.com/uedakazushi/as-decidability/blob/d602a6ef747ab98227b0b4282dc2bf2996286025/papers/sections/fraction-growth.tex) より、閉点のコバールの正のホモロジーの少なくとも一段は右有限生成でなく、左にも同じ結論がある。累積経路次元が多項式で上から抑えられれば、各側でこのような一段の最小生成元数は幅 $m$ まで累計で少なくとも $c m/\log(m+1)$ となり、$o(m)$ も不可能である。

四頂点の対合、基本因子、冪指数、切断と商環の仮定を出典と照合し、第五点での数体上の再実行結果を確認した。これらの判定は全窓認識の定理や打切りの探索には依存しない。全成分での仮定の自動成立や、初回の失敗幅の一般上界は未確認である。

## 楕円代数に由来する四窓と最終定数の商

as-decidability v0.100 の [fop-main](https://github.com/uedakazushi/as-decidability/blob/56ae6f2e0a29eaee2f80c2fd76ebf82e43410cf3/papers/sections/fo-pairing.tex)、[foge-certificate](https://github.com/uedakazushi/as-decidability/blob/56ae6f2e0a29eaee2f80c2fd76ebf82e43410cf3/papers/sections/fo-general.tex)、[fom-moduli、fom-component](https://github.com/uedakazushi/as-decidability/blob/56ae6f2e0a29eaee2f80c2fd76ebf82e43410cf3/papers/sections/fo-moduli.tex) を四窓に制限する。複素楕円曲線と標点を動かすと、互いに素な添字の候補は $k=1,3$。$Q_{4,3}$ は多項式環（Chirvasitu–Kanda–Smith, [1812.09550v3](https://arxiv.org/pdf/1812.09550v3) Prop.5.5）であり、その窓は $Q_{4,1}$ の標点零でも得られる。従って両者の和集合は行列式点を通る既約な可構成集合で、全点で標準ASである。$Q_{4,1}$ は全標点で各始点の辺に少なくとも楕円曲線のグラフを持つ（[1903.11798v4](https://arxiv.org/pdf/1903.11798v4) Cor.5.9、$4\tau=0$ では多項式環の捩り）。[全窓認識](../../sections/global_as_orbits.tex) の正次元側に入り、左右の片側評価は全射影点で階数3以上となる。右正則加群の再帰では第二Torまでの上界は2でよい。

所属の検査には $d=4,k=1$ の fom-relations の六次元の関係空間 $R$ を使う。交叉 $(R\otimes V^{\otimes2})\cap(V\otimes R\otimes V)\cap(V^{\otimes2}\otimes R)$ は直線で、その非零元の四つの独立な基底変換全体に行列式点の軌道を加える。これで曲線の退化や判別式零の候補を余分に含めず、この部分のindexed所属を有限判定できる。

**第三成分と通常表示の内訳。** 複素数上で as-decidability v0.125 の [mft-component](https://github.com/uedakazushi/as-decidability/blob/483449d674cea1cb214188c5cd668f8bb8963210/papers/sections/fo-component.tex)、[mft-global](https://github.com/uedakazushi/as-decidability/blob/483449d674cea1cb214188c5cd668f8bb8963210/papers/sections/fo-main-components.tex) を用いる。全曲線の $Q_{4,1}$ の四位置基底変更による飽和 $U$ のアフィン閉包は行列式点を通る次元63の成分で、一般軌道次元61、添字保持類の次元2である。[多項式窓の六成分](../../sections/polynomial_window_poisson_components.tex) の thm:polynomial-poisson-slice、thm:polynomial-six-global-components-and-orbit-parameters では一般の添字保持類の次元が順に $3,3,2,7,6,0$ だから、ちょうど第三の $R(2,2)$ 型 Sklyanin 成分である。従って下の全曲線での境界条件はこの成分の標準AS部分全体に適用できる。$U$ 自身が全境界を含むとは言っていない。

[mft-torelli、mft-stab、mft-graded](https://github.com/uedakazushi/as-decidability/blob/483449d674cea1cb214188c5cd668f8bb8963210/papers/sections/fo-torelli.tex) により、一般の添字保持類では一辺の射影安定化群は位数16で、標点は $T=4\tau$ まで復元される。一方、通常の次数付き同型では $S=2\tau$ が復元される。曲線と一般の $T$ の自己同型は自明なので、$2S=T$ の四解は相異なる四つの通常の楕円代数表示を与える。有限な逆像を全て一般の開集合に取れる。[focy-main](https://github.com/uedakazushi/as-decidability/blob/483449d674cea1cb214188c5cd668f8bb8963210/papers/sections/fo-calabi-yau.tex) でこの四類は真の中山自己同型が全て $+I$。同じ成分の二つの稠密可構成集合は共通の稠密開集合を持つので、[thm:sk-four-all-fibers](../../sections/sklyanin_four_inputs.tex) の第一行と照合できる。従って一般の忘却ファイバー16類のうち $+I$ の四類がちょうど $Q_{4,1}$ で、$-I$ の十二類はこの表示を持たない。ここでは特殊ファイバーの一致や両表示の座標間の具体的変換を仮定しない。成分の次元、倍写像と表の仮定を照合した。一般定理は研究草稿で、独立の専門家査読は未了。

**同じ添字保持類での PI 次数と中心。** 上の共通稠密開集合で $T$ が捩れ点なら、$d=\operatorname{ord}(T)$ とする。[mft-pi](https://github.com/uedakazushi/as-decidability/blob/8df9be320cf1c95b073c2785fe5b16210bb5e077/papers/sections/fo-main-components.tex)、[fogn-pi](https://github.com/uedakazushi/as-decidability/blob/8df9be320cf1c95b073c2785fe5b16210bb5e077/papers/sections/fo-pi.tex) で $n=4,k=1$ とすれば、四つの $+I$ 表示の PI 次数は $\operatorname{ord}(S)$ である。$d$ が奇数なら $C[d]$ 上の二倍写像は同型だから次数 $d$ が一類、$2d$ が三類。偶数なら四類とも $2d$ である。[fogn-center](https://github.com/uedakazushi/as-decidability/blob/8df9be320cf1c95b073c2785fe5b16210bb5e077/papers/sections/fo-center-series.tex) により奇数の場合は次数 $d$ の中心の次元も前者が4、後者が0となる。実際、第一因子は偶数次数だけを持ち、第二因子では $l=1$ と $2$ に応じて単位ベクトル四個の寄与が全て残るか消える。一般の曲線で十分大きい奇数位数を取れるので、添字保持類と真の中山自己同型をともに指定しても PI 次数と中心の級数は復元できない。倍写像と合同条件を確認した。$-I$ の十二類と例外ファイバーには適用しない。出典は未査読の研究草稿である。

**固定曲線上の交叉。** 複素楕円曲線 $C$ を固定する。as-decidability v0.103 の [fose-main](https://github.com/uedakazushi/as-decidability/blob/6f7178bbc1c07eb371ba4d28f3a85c1ec8ccdc17/papers/sections/fo-separation.tex)、[fodeg-main、fodeg-quotient、fodeg-frame](https://github.com/uedakazushi/as-decidability/blob/6f7178bbc1c07eb371ba4d28f3a85c1ec8ccdc17/papers/sections/fo-degree.tex) を $n=4,k=1$ に適用する。$C[4]$ の標準切断で正則化した $r_{ij}$ のうち $0\le i<j<4$ の六列で、全標点の関係空間を同時に生成できる。実際、標点零では六つの交換子で、束の外積の次数は $6\cdot8-48=0$。最高次直線による射 $\lambda:C\to\mathbb P^{255}$ の超平面次数は16である。商の像自体の次数とは区別する。全点が多安定で、indexed同型類への写像は有限、像の正規化は射影直線となる。

$Q$ を二次14641型Frobenius候補、$K$ を標準AS部分とする。$S_C$ を射影軌道閉包が $\lambda(C)$ に会う候補、$Y_C$ をその $Q$ 内の閉包とすれば $Y_C\cap K=S_C$。従って [十七成分](../../sections/seventeen_global_cover.tex) から選んだ任意のリストの[共通部分](../../sections/higher_incidence.tex)が $Y_C$ 内に標準AS点を持つことは、選んだ全成分に同時に入る $\lambda(\tau)$ の存在と同値である。実際、成分は相対閉で基底変換不変だから共通の退化先を含む。逆は代表を取ればよい。この判定では退化元の全パラメータを消去する必要がない。

各成分を射影閉包の次数 $D$ 以下の斉次式で検査するとき、解は全曲線か、$C[4]$ の平行移動を除き高々 $D$ 個である。非恒等な式の零点数が高々 $16D$ であり、条件が16元の自由な作用で保たれるからである。従って異なる $D+1$ 個の剰余類で成立すれば全標点で成立する。行列式点を通らない成分を一つでも指定すれば有限の場合しかない。指定外の成分を避ける条件、曲線自身の特異化にはこの議論を適用しない。二次双対の束の次数 $0,0,48,64,16$、標点零の六列、閉包と交叉の順序を点検した。成分別の消去と次数 $D$ の最適化は行っていない。

**全曲線を取ってから閉じる場合。** as-decidability v0.104 の [fost-edge](https://github.com/uedakazushi/as-decidability/blob/3e4eef35d7ad86ca2b7233dbac6dc70e07d34d7d/papers/sections/fo-stability.tex)、[fore-no、fore-main](https://github.com/uedakazushi/as-decidability/blob/3e4eef35d7ad86ca2b7233dbac6dc70e07d34d7d/papers/sections/fo-reduction.tex) を使う。$4\tau\ne O$ の $Q_{4,1}$ の一辺は二位置で安定で、一辺と四窓の射影安定化群はいずれも位数 $\binom{30}{15}=155117520$ 以下。従って滑らかな曲線のこの部分への真の軌道退化はない。$4\tau=O$ は行列式点の軌道である。

全滑らかな曲線と全標点による四窓の軌道和を $U$ とし、$\mathcal D$ を射影軌道閉包による退化元全体とする。$V$ を $x_jx_i=t^{2-(j-i)}x_ix_j$（$0\le i<j<4$、$t\in\mathbb C^\times$）の四窓の軌道和とすれば
\[
 \overline{\mathcal D(U)}^{\,Q}\cap K
   = U\ \cup\ \bigl(\overline{\mathcal D(U)}^{\,Q}\cap\mathcal D(V)\bigr).
\]
実際、交換指数は $2,0,-2$ であり $t=z^2$ と取れる。右辺第二項の閉包条件は捨てない。これで曲線も動かした閉包のうち安定な標準AS点は $U$ の非行列式点だけと決まる。非安定な標準AS点の閉代表を調べるときは量子窓の全係数を動かす必要がなく、この一変数に限ればよい。特に安定な四窓がこの閉包に属するかは、先の六列による所属条件で判定できる（標準AS部分での主張）。この曲線族の閉包で十七成分を尽くすとは仮定しない。

一辺の二つの無限小作用の分離、四窓への制限、三つの交換指数と閉軌道の使用範囲を照合した。一般次元の行列式比較の第三者査読や個々の成分の消去は未実施。

有限側 (a) では次節で示す中心多項式環 $D$ 上の有限自由性から、[ctai-window、ctai-family](https://github.com/uedakazushi/as-decidability/blob/56ae6f2e0a29eaee2f80c2fd76ebf82e43410cf3/papers/sections/constant-tails.tex) の仮定も全ての正整数 $c$ で成立する。実際、折り畳み $A$ は左Noetherで、全非負次数で次元 $c$、左socle零の有限生成左加群 $U$ は $D$ 上有限生成である。次数を4で割った四剰余類ごとにHilbert多項式が定数なので、射影的な台は有限集合。これを避ける一般の四次中心元 $z$ では核と余核が有限次元になる。核は有限次元の左部分加群だからsocle条件で零。$U/zU$ の頂点単純による濾過とAS性により $\operatorname{Ext}^j_A(U/zU,A)=0$ が $j<4$ で成り立つ。従って $i<3$ で $\operatorname{Ext}^i_A(U,A)$ の $z$ 倍は次数移動を除き同型であり、有限生成射影加群による分解から内部次数に下限があると分かるため、このExtは零である。

よって $c$ を固定すると (a) の各点で ctai-window の探索が停止する。次数 $g$ 以下の生成元を指定し、次数 $a$ 以後の次元を $c$ とした右商は、求めた $b$ に対して $b+\max(a,g)$ までの切断で一意に延長される。さらに (a) 全体でこの上界は一様に探索できる。(a) は有限式であり、各 $b$ の検査も可構成で、長い区間の右端を切り出せるから単調である。複素数上の可算可構成被覆の有限化を使い、全点で成立する最初の $b$ を量化消去で探せばよい。全窓のbar打切りとは別の上界である。

出典の二分割と旗、最高対合、四文字での交叉、四次の中心自由性と左Extの範囲を点検した。新しい外部結果の全依存の監査、独立査読、成分別の実際の消去は未実施である。

## 四次中心元の側で右正則加群の再帰を作る

as-decidability v0.98 の [psr-main、psr-short](https://github.com/uedakazushi/as-decidability/blob/59b25c5ab8dd9aa03e2aef7c1f92e8142af07d44/papers/sections/projective-recursion.tex)、[rc-chains、rc-regular](https://github.com/uedakazushi/as-decidability/blob/59b25c5ab8dd9aa03e2aef7c1f92e8142af07d44/papers/sections/recursive-chains.tex) を [全窓の認識](../../sections/global_as_orbits.tex) の thm:global-as-recognition の有限側 (a) に適用する。二次14641型の標準AS点で、その条件の四次中心元を $z_1,\ldots,z_4$、経路の折り畳み環を $A$ とする。

$M_b=A/(z_1,\ldots,z_b)$ と置く。$M_4$ は各始点で次数13が零なのでそれ以後も零で、総級数は $4(1+t+t^2+t^3)^4$。その斉次基底を持ち上げて、四つの次数4の不定元を $z_i$ に写し多項式環上の自由加群から $A$ へ送る。幅の帰納で全射であり、両辺の級数は $4/(1-t)^4$ だから同型である。従って $b<4$ で

$$
 0\longrightarrow M_b(-4)\xrightarrow{z_{b+1}} M_b
   \longrightarrow M_{b+1}\longrightarrow0
$$

が右加群の完全列となる。$M_4$ は頂点単純で濾過できるので、5型と終端だけで右正則加群の正確な再帰となる。各型の第二Torまでの生成次数は8以下である。実際、多項式環上の最初の $b$ 変数によるKoszul分解を自由な $A$ に移せばよい。よって psr-main の有限証明書の対象になり、必要な根は各始点の $L_0,L_1$ で足りる。さらに $A$ は中心上有限ゆえ右Noetherで、斉次右イデアルの降鎖で測る右Krull次元は4である。

ここでは (a) からの標準AS性に既存定理を使い、その上で再帰の存在と生成次数を証明した。幅8は上の補助加群のTorの上界であり、元のbar打切りではない。両交換に対称な側での同じ四元の存在や、全成分での再帰の存在は仮定しない。

## 四窓の二段の欠損を正の係数で測る方法

二次14641型で最高対合が完全な四窓で、二次双対を周期四で折り畳んだ環を $A$ とする。固定出典は as-decidability v0.97 の [bep-delta、bep-algebra](https://github.com/uedakazushi/as-decidability/blob/24b7b83fc360f59e1ba28ec6b1ad8fb8e09d979f/papers/sections/balanced-endpoints.tex)、[ti-end、ti-ideal、ti-prime](https://github.com/uedakazushi/as-decidability/blob/24b7b83fc360f59e1ba28ec6b1ad8fb8e09d979f/papers/sections/thin-ideal.tex)。

次節の一頂点の $B,X_s,Y_t$ を用いる。$L_{0,s}=X_s,\ R_{0,t}=Y_t$ とし、$L_{1,s},R_{1,t}$ はそれぞれ線型複体の第二項から第一項への写像の余核とする。すなわち次数一の関係を生成元とし、その間の次数二の関係だけを取る。幅12まで合格したとき、初回失敗幅 $w=s+4a+t>12$、$1\le s,t\le4$ なら $a\ge2$ で、始点 $i=-s$ の正の欠損の次元を $h_j(i)$ として

$$
 \left(\dim(L_{p,s}\otimes_B R_{q,t})_a-\text{可換四変数での値}\right)_{0\le p,q\le1}
 =\begin{pmatrix} h_1(i)-h_2(i)&h_2(i)\\h_2(i)&0\end{pmatrix}.
$$

両側で第零段を一部、第一段を二部ずつ取り、$X_4,Y_4$ を除いた直和を $L,R$ とする。対角が $\mathbb C,B,\mathbb C$、上三角の成分が $L,R,L\otimes_B R$ の三頂点の代数を作る。$B_1$ の重みは4、各端の生成元の重みは $s+4p,t+4q$ とする。除いた項はこの幅で端単独と $B$ を一度ずつ数えるため、全体の重み $w$ での超過は $\sum_{i=0}^3(h_1(i)+3h_2(i))>0$。よって幅12までの検査の後、この代数一つの重み別次元が計算可能な標準値以下であることを全幅で示せば十分かつ必要となる。

別に、$A$ が劣指数増大で素、かつ幅別次元が非有界なら初回の $h_2(i)$ は全て零である。従って $A$ が素で全始点・全幅の経路次元が標準値なら標準ASである。一般の候補でも、経路次元が標準値なのに標準ASでなければ初回幅 $w$ に対して幅 $w-3$ に各幅の次元が有界な右イデアルを生成する非零元が存在する。半素ならそれが生成する両側イデアルでも同様である。

四窓への添字、係数と境界を照合し、[係数の整数検算](https://github.com/uedakazushi/as-decidability/blob/24b7b83fc360f59e1ba28ec6b1ad8fb8e09d979f/code/verify_endpoint_series.py) も確認した。12だけを一様な打切りに使うことや各成分での素性は示していない。既存の全窓認識の証明とは独立である。

## 四窓の初回幅で残す切れ目と一頂点上の判定

二次14641型で最高対合が完全な四窓とし、その周期四の二次双対の経路代数を $A$ とする。固定出典は as-decidability v0.96 の [fd-top、fd-derive、fd-free](https://github.com/uedakazushi/as-decidability/blob/abfb58f8d8e528844bb4df7de3f195b62ce060b7/papers/sections/first-derivation.tex)、[rcu-compare、rcu-delta、rcu-one、rcu-action](https://github.com/uedakazushi/as-decidability/blob/abfb58f8d8e528844bb4df7de3f195b62ce060b7/papers/sections/retained-cuts.tex)。

幅 $w-1$ まで全始点で合格し、$w\ge4$ とする。各始点で正の欠損の次元を $h_j$ とすると、残るのは $h_1,h_2$ だけである。任意の内部の切れ目を $r$ 個残して $r+1$ 個の区間の経路空間をテンソルし、隣接する二つの乗法全ての共通核を作る。同じ分割の可換四変数での次元との差を $\Delta_r$ とする。すると

$$
 \Delta_2=h_1-h_2=\dim A_{i,i+w}-\binom{w+3}{3},\qquad
 \Delta_3=h_2,\qquad \Delta_r=0\quad(4\le r<w).
$$

従って幅 $w$ の判定には、各始点で経路次元と任意の一組の三つの切れ目での共通核次元の二つを標準値以下に抑えればよい。経路次元だけが標準値と一致する失敗には、同じ始点で $h_1=h_2>0$ が必要になる。接続できる非零斉次経路の積が常に非零なら、$h_2>0$ は幅 $4\lceil(w-2)/4\rceil$ の二本の閉路が自由代数を生成することを強制する。従ってこの積の仮定の下では、全幅・全始点の経路次元が標準値以下なら標準ASである。上界により増大は多項式であり自由閉路が不可能だからである。欠損の有界性も各列の有限生成性も使わない。

もう一つの全幅判定では $B_a=A_{0,4a}$、$X_s(a)=A_{-s,4a}$、$Y_t(a)=A_{-4a,t}$ と取る。$B$ と両端加群の表示は幅八までで求まる。幅16までの元のbar合格と、$1\le s,t\le4$ の16組で $\operatorname{Tor}^B_j(X_s,Y_t)_a=0$ が $j=1,2$、全 $a\ge3$ で成立することが標準AS性と同値。実際、幅 $w>16$ は $w=s+t+4a$ と書け、その区間を周期で移したとき内部の $0,4,\ldots,4a$ を残すと両側barを得る。$a\ge3$ なので二段とも比較同型の範囲に入る。対象のTorの内部次数上界 $b$ が与えられれば $\max(16,8+4b)$ が打切りに使える。

四窓への添字と符号、全始点での幅四の[有理数検算](https://github.com/uedakazushi/as-decidability/blob/abfb58f8d8e528844bb4df7de3f195b62ce060b7/code/verify_retained_cuts.py) を確認した。全成分での積の仮定や $b$ の直接計算は未確認。16だけを一様bar打切りとはしていない。既存の全窓認識と停止手順は独立である。

## 標準AS点を含む既約族の四窓と、閉点の両側イデアル

四窓について相対完全性を使わない別の判定がある。固定出典は as-decidability v0.95 の [if-corner、if-flat、if-main](https://github.com/uedakazushi/as-decidability/blob/642a04c9cf577fe83dc76f6c310fc41f10e81969/papers/sections/ideal-filter.tex) と [sd-semi、sd-depth、sd-five](https://github.com/uedakazushi/as-decidability/blob/642a04c9cf577fe83dc76f6c310fc41f10e81969/papers/sections/saturation-depth.tex)。四頂点での二次14641型と完全対合を仮定し、閉点の二次双対 $C$ は半素とする。閉点のコバールの正のホモロジーを $H_j$ とし、次の二条件を置く。

- 欠損が有界である。
- 各 $H_j$ は、内部次数を忘れた $C$ 双加群として $C$ の双部分商を層とする有限濾過を持つ。

このとき非標準ASならば、最初の失敗幅 $w$ で現れる欠損は一だけである。実際、sd-semi の上界は $4-3=1$ になる。各始点のEuler標数から幅 $w$ の経路次元は $\binom{w+3}{3}$ にその始点の $(H_1)_w$ の次元を足した値となり、少なくとも一始点で真に超過する。従って経路次元が全始点・全幅で標準値以下なら標準ASである。

特に既約被約な四窓の族で一般点が標準ASならば、if-flat で各幅の相対経路加群が当該閉点の局所環上で自由なので、各始点の経路次元は一般点と一致する。従ってこのような族の半素な閉点では、上の二条件と標準AS性が同値になる。逆向きには全ての $H_j$ が零である。この証明では閉点の経路の積の非消滅も、商環も、相対完全性も仮定しない。一般点が標準ASとなることは一つの標準AS点の存在から各有限bar条件の開性でも分かる。

一方、片側相対完全性が既知なら、[id-acc](https://github.com/uedakazushi/as-decidability/blob/642a04c9cf577fe83dc76f6c310fc41f10e81969/papers/sections/ideal-detection.tex) と if-main により半素性と斉次両側イデアルの昇鎖条件だけで標準ASが従う。特異な局所基底を許す。[cl-first、cl-cutoff](https://github.com/uedakazushi/as-decidability/blob/642a04c9cf577fe83dc76f6c310fc41f10e81969/papers/sections/common-lift.tex) を使う場合は相対コバールの正の第一から第三段だけで左右の持上げの共通商を作り、この商の生成幅上界があれば閉点側の条件と合わせて一様打切りにできる。

四窓の最高対合、各始点のEuler標数の符号、茎と剰余体、三段の範囲を照合した。全成分での仮定の成立、有限濾過の検査、共通商の生成幅の計算は未確認である。既存の全窓認識やその停止手順をこの判定に依存させない。

## 滑らかな族での全幅の平坦性と、失敗が残る側

固定出典は as-decidability v0.86 の [cr-rigidity、cr-open](https://github.com/uedakazushi/as-decidability/blob/bec7bef10a7846a7cb23133d7973ebb1e874ccd5/papers/sections/cobar-rigidity.tex)、[bc-balance](https://github.com/uedakazushi/as-decidability/blob/bec7bef10a7846a7cb23133d7973ebb1e874ccd5/papers/sections/bounded-cobar.tex)、[rc-base](https://github.com/uedakazushi/as-decidability/blob/bec7bef10a7846a7cb23133d7973ebb1e874ccd5/papers/sections/relative-cobar.tex)。以下の帰結に本研究の全窓認識定理を使わない。

複素数体上の二次14641型Frobenius四窓の滑らかな基底上の族を閉点で局所化し、相対二次双対を $A$、閉点での二次双対を $C$ とする。片側の相対Koszul複体が全幅で増大先を分解すると仮定する。

1. $A$ が両側で次数付き coherent なら、全ての $A_{p,p+n}$ は階数 $\binom{n+3}{3}$ の自由加群であり、閉点も標準ASである。従って下記の二次下界と平方零イデアルの必要条件を満たす非標準AS点は、この二仮定の下では生じない。閉点での半素性、閉路が生成するイデアルの有限性、成分の指定は要しない。
2. $A$ の coherent 性を仮定しなくても、閉点が非標準ASなら、閉点の左右いずれか一方の標準Koszul候補複体で、一つの固定した始点または終点と一つの固定した正のホモロジー次数で、任意に大きい内部次数に失敗が残る。従って両側とも十分大きい幅で完全なら全幅で完全である。

実際、基底の局所次元を $h$ とすると rc-base と正則局所性から閉点のTorの欠損は $h$ 以下である。四頂点を残す折り畳みで最高幅四の行は一次元、相補幅の積は完全対合だから cr-rigidity が使える。両側のホモロジーが全幅合計で有限次元なら閉点はKoszulで、14641型の標準分解から標準ASである。従って失敗があれば無限個の幅で生じ、四頂点と有限個の段から一つを固定できる。第一項は cr-open の局所的結論であり、各経路の階数は閉点の標準分解で決まる。出典の随伴、切断の向き、折り畳みと相対仮定を点検した。全族での仮定の成立、失敗が残る側や幅の指定、全依存の監査は含まない。[全窓認識](../../sections/global_as_orbits.tex) の検査に相対条件を追加しない。

## 相対完全性の下での各列の上界と平方零イデアル

固定出典は as-decidability v0.84 の [vn-fiber、vn-drop、vn-path](https://github.com/uedakazushi/as-decidability/blob/4e4ac4efe54ef12441c400ac1c99133447c770fd/papers/sections/vertical-nilpotence.tex)、[rc-base](https://github.com/uedakazushi/as-decidability/blob/4e4ac4efe54ef12441c400ac1c99133447c770fd/papers/sections/relative-cobar.tex)、[fo-growth](https://github.com/uedakazushi/as-decidability/blob/4e4ac4efe54ef12441c400ac1c99133447c770fd/papers/sections/flat-one.tex)、[vg-strip](https://github.com/uedakazushi/as-decidability/blob/4e4ac4efe54ef12441c400ac1c99133447c770fd/papers/sections/vg-faithful.tex)。以下の二次下界と同じく、複素数体上の二次14641型Frobenius四窓の滑らかな正次元基底上の族で、閉点において相対二次双対 $A$ が左右で次数付き coherent かつ片側相対Koszul複体が全内部次数で増大先を分解するとする。閉点での二次双対を $C$ とする。各始点 $p$、各 $j>0$ で、下記の $b_{p,j}(n)$ は十分大きな $n$ で次数二以下の多項式となり、

$$
 \dim C_{p,p+n}=\binom{n+3}3+O(n^2)
$$

となる。標準ASでないとき、最後の非零列 $q$ では各始点で $b_{p,q}(n)=c_p n^2/2+O(n)$、$c_p$ は二以上の整数である。特に $q=1$ なら上式の二項係数からの差自体がこの二次式になる。三次の最高次係数が異なる候補はこの局所的な二仮定を同時には満たせない。

実際、局所基底を $D$、剰余体を $k$ とすると、rc-base で各列は $e_p\operatorname{Tor}_j^D(A,k)$ の幅ごとの次元である。これはパラメータのKoszul複体と相対coherent性から有限表示右 $C$ 加群なので、fo-growth で分母は $(1-t)^4$ で足りる。vn-drop により正の列では三次項が消える。vg-strip の下界と二階差分の整数性が $c_p\ge2$ を与える。

さらに非標準ASなら、vn-fiber により $C$ 自身に両側有限表示の非零平方零斉次両側イデアルが必要になる。従って上記の相対仮定の下では半素性だけでも標準ASを認証できる。非零経路の積が消えないという vn-path の結論は低成長の元を除いた商についてのもの。出典の仮定、頂点、増大次数と幅ごとの次数の差、下界との組合せを点検した。全四窓での相対仮定の成立は未確認で、既存の全四窓認識定理にはこの条件を課さない。

## 非正則な四窓での各始点の二次下界

固定出典は as-decidability v0.73 の [vg-sections、vg-chain、vg-lower](https://github.com/uedakazushi/as-decidability/blob/2e9872a492819b0bda7ad105c36d83be32930dfa/papers/sections/vertical-growth.tex) と [vf-width、vf-open、vg-cut、vg-strip、vg-thin](https://github.com/uedakazushi/as-decidability/blob/2e9872a492819b0bda7ad105c36d83be32930dfa/papers/sections/vg-faithful.tex)。複素数体上、二次14641型Frobenius四窓の滑らかな $h$ 次元の基底上の族を取る。相対二次双対が左右で次数付き coherent で、片側相対 Koszul 複体が全内部次数で完全とする。閉点の四窓を $E$、$S=\mathbb C^4$ とし、始点 $p$、終点 $p+n$ の成分で $\operatorname{Tor}_{n-j}^E(S,S)_n$ の次元を $b_{p,j}(n)$ とする。

標準ASでない閉点では、非零成分の最大の差 $q=j$ は $1\le q\le h$ を満たす。四つの始点すべてで、十分大きい全ての $n$ について $b_{p,q}(n)\ge n^2-O(n)$ となる。終点を一つ指定すれば始点が四を法として一意になることを使う。特に滑らかな曲線なら $q=1$ で、特殊ファイバーの二次双対 $C$ について各始点で

$$
  \dim C_{p,p+n} \ge \binom{n+3}{3}+n^2-O(n)
$$

が必要である。これは一般階数と閉点での次元の差が一次の Tor になるためである。一般次元の基底ではこの差に他の列も寄与する。

また下記の閉路による開性判定で、各閉点と各始点での条件を $\liminf_a r_p(a)/(4a)^2<1/2$ に弱められる。例えば無限個の $a$ で全ての $7a^2$ 次元部分空間が左右とも有限生成な両側イデアルを生成する非零元を含めば十分である。$7a^2/(4a)^2=7/16<1/2$ を使った。従来の $3a$ 次元の判定も有効である。これらは初回の失敗次数を抑える条件にはなっていない。相対仮定の全対象での成立も未確認である。

## 幅四の倍数の閉路から調べる相対開性

固定出典は as-decidability v0.72 の [vf-product、vf-width、vf-finite、vf-open](https://github.com/uedakazushi/as-decidability/blob/883b3fd411c189a763d6d8d7a671779fc76a417f/papers/sections/vg-faithful.tex)。複素数体上の二次14641型Frobenius四窓の有限型局所閉族を取る。一般点が標準ASとなる各被約既約閉部分族で、滑らかな非空アフィン開部分上の相対二次双対が左右で次数付き coherent であると仮定する。次の適用に四窓の安定性は不要である。

各閉点の四周期代数を $C$ とする。$p=0,1,2,3$ ごとに、$C_{p,p+4a}$ の中で、どの非零元 $y$ についても $CyC$ が左右の少なくとも一側で有限生成でない線型部分空間の最大次元を $r_p(a)$ とする。上記開部分の全閉点で、各 $p$ に対し $\liminf_a r_p(a)/(4a)<1$ なら、標準AS域は開で一様な有限bar検査次数が存在する。例えば無限個の $a$ で全ての $3a$ 次元部分空間が左右とも有限生成な両側イデアルを生成する非零元を含めば、$r_p(a)<3a$ となるので十分である。

幅 $4a$ と補助幅 $h$ を固定した計算は、$0\ne y$ に対し全頂点の幅 $j$ の和を $C_j$ と書いて

$$
 C_h y\subset\sum_{j<h} C_j y C_{h-j},\qquad
 y C_h\subset\sum_{j<h} C_{h-j} y C_j
$$

を検査する。幅 $4a+h$ までの乗法でこの二つの包含を調べられ、ある $h$ での同時成立は両側有限生成性に等しい。各 $3a$ 次元部分空間内にそのような非零元があることは、$h$ を指定すれば有限の量化消去で判定できる。ここでの確認は周期、幅と下界の特殊化、および固定出典の仮定の照合である。分類対象の各部分族での相対 coherent 性、無限個の $a$ にわたる次元評価、検査次数の有効計算はいずれも未確認である。

## 四窓の初回障害を与える有限表示と周期解の反例

固定出典は as-decidability v0.71 の [cb-main、cb-first](https://github.com/uedakazushi/as-decidability/blob/aec521e28ceff4102a3efa690992e0e0069d9d1e/papers/sections/compat-basis.tex)、[pm-identity、pm-detect、pm-rank、pm-square、pm-top、pm-resolution](https://github.com/uedakazushi/as-decidability/blob/aec521e28ceff4102a3efa690992e0e0069d9d1e/papers/sections/projection-module.tex)、[pme-obstruction、pme-polynomial](https://github.com/uedakazushi/as-decidability/blob/aec521e28ceff4102a3efa690992e0e0069d9d1e/papers/sections/pm-elliptic.tex)、[po-main、po-skew](https://github.com/uedakazushi/as-decidability/blob/aec521e28ceff4102a3efa690992e0e0069d9d1e/papers/sections/periodic-obstruction.tex) と [np-path、np-rank](https://github.com/uedakazushi/as-decidability/blob/aec521e28ceff4102a3efa690992e0e0069d9d1e/papers/sections/nonperiodic-projection.tex)。以下では複素数体上、四つの矢空間 $U_i$ と二次関係 $R_i$ が二次14641型のFrobenius候補を与えると仮定する。安定性と周期一への降下を仮定しない。

**全候補での表示。** 各辺に16文字の空間 $G_i=U_i\otimes U_i^*$、連続する二辺に $R_i\otimes R_i^\perp$ の60関係を置いた四周期代数を作る。始点 $p$ ごとに $s=p+2$ において $U_p\otimes U_{p+1}\otimes R_p^*$ と指定元 $v$ を用意し、$r\otimes\rho=\rho(r)v$ を課す。幅零は $16\cdot6+1-6^2=61$ 次元。幅一で次を課す。

- 恒等写像での評価を $\epsilon_s$ とし、$v\ker\epsilon_s=0$ の15式。
- $W=(R_p\otimes U_s)\cap(U_p\otimes R_{p+1})$ は四次元である。$(U_p\otimes R_{p+1})\otimes\operatorname{Ann}_{(R_p\otimes U_s)^*}(W)$ から $24(24-4)=480$ 式。これらの式の独立性は不要である。

各 $\theta_i$ を恒等行列の四分の一とする。四始点のいずれかで $v\theta_s\cdots\theta_{s+j-1}$ が初めて消えるとき、最小の $j$ に二を足した値が初回の対角外bar障害の内部次数となる。従って四つの指定元のどれも一周期の積のどの冪でも消えないことが標準AS性の必要十分条件である。正則点での恒等写像の点加群の線型分解の重複度は順に $1,15,45,35$ となる。有限表示だけでは停止性を保証しない。

**正証明書の適用限界。** 周期を折り畳み、指定元を残して一周後に同じ元になる総次元 $m$ 以下の商の存在を各始点で調べられる。必要条件は $m\ge8$、検査に必要な射影の幅は $2m+2$ 以下である。全始点で成功すれば標準ASである。しかし $S(1,2,3)[z]$（$z$ は中心的一次変数）は通常gradedから来る標準AS四窓であり、全ての $m$ でこの検査に失敗する。最高次の巡回符号が $-1$ なので、四周期表示でも関係は各位置で同じである。また三文字条件の周期的な解も、補助次元と周期をいくら増やしても存在しない。この例から安定部分に限定した被覆の否定や、周期一と交わらない成分の存在は従わない。

**次に使える認証。** 周期を課さず、各位置に $m$ 次元の空間を置き、全始点で後続の作用を共有する np-rank の条件は固定 $m$ で有効可構成となる。四窓では各位置で二つの線型写像（$4m$ 次から $4m$ 次、16次から $6m$ 次）を用い、連続する三位置での包含を課す。指定した初期値を延長する問題を解く必要はない。全窓での必要性は未証明である。ここでの確認は固定出典の証明と四窓の次元・仮定の照合であり、分類本体の入射計算や全成分判定を更新していない。

## 三文字の条件と一辺の行列による全次数認証

固定出典は as-decidability v0.69 の [tc-main、tc-spectrum、tc-point、tc-universal、tc-rank、tc-edge](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/three-cert.tex)、[tc-period、tc-unfold、tc-interval](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/tc-period.tex)、[tc-trace、tc-finite](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/tc-trace.tex)、[tc-partial](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/tc-partial.tex)、[sw-window、sw-stabilizer](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/short-window.tex) と [tp-inject](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/torus-projection.tex)。二次14641型のFrobenius候補であることを先に検査する。四つの六関係空間を $R_p\subset U_p\otimes U_{p+1}$ とし、矢空間は四次元とする。三条件は $C_p|_{L\otimes R_p}=-I$、$\operatorname{im}(C_p-Q)\subset L\otimes R_p$、$C_p C_{p+1}(L\otimes R_p\otimes U_{p+2})\subset L\otimes U_p\otimes R_{p+1}$ であり、補助空間 $L$ は全位置で共有する。$[N]_Q=I+Q+\cdots+Q^{N-1}$ と置く。初めの復元手順では通常graded表示や辺の有限性、安定性は使わない。

**一辺から解を調べる手順。** まず補助次元一で試す。スカラー $q\ne0$ を固定し、$D_p:U_p\otimes U_{p+1}\to R_p$ を $R_p$ 上 $(1+q)I$ とする。第一辺の自由な係数は $6\cdot10=60$ 個である。

1. 隣接する二辺で $X=R_p\otimes U_{p+2}$、$Y=U_p\otimes R_{p+1}$、$Z=X\cap Y$ とする。二次性と14641条件により $\dim Z=4$ で、$X/Z,Y/Z$ はともに20次元である。
2. $D_p\otimes1$ が誘導する $Y/Z\to X/Z$ の行列 $M$ が特異ならその初期値は棄却する。可逆なら $1\otimes D_{p+1}$ が誘導する $X/Z\to Y/Z$ の行列を $qM^{-1}$ と指定し、次の辺の係数を線型に解く。tc-edge により解は高々一つである。
3. 四段で第一辺に戻り、全て解けて初期値に一致すれば $C_p=qI-D_p$ が三文字条件を満たす。従って $q=1$ など、$1$ 以外の一の冪根でない $q$ なら標準ASである。固定した $q$ とこの周期での解の存在を調べるときは第一辺の60変数に対し、分母非零を含めて消去できる。周期を4の倍数に広げても初期変数は増えない。

補助次元 $l$ と可逆な行列 $Q$ を使う場合は初期係数が $60l^2$ 個、逆行列が $20l$ 次となり、次の行列の指定は $M^{-1}(Q\otimes I_{20})$ となる。対角化不可能な $Q$ でも認証できる。特異な $Q$ の場合には一辺からの一意性を使わず、四辺の三条件を直接検査する。いずれも解が見つからないことから非正則性は結論できない。逆に三条件が成立して非正則なら、右Koszul複体の失敗する全内部次数には二以上の共通の約数があり、正のホモロジーに一文字を掛けると零になる。

**周期を指定しない判定。** 補助次元一で $q\ne0$ なら、さらに最初の八辺だけで整数位置全体の解の存在を判定できる。上の手順で八段進め、四窓の射影安定化群の元 $G=(G_0,\ldots,G_3)$ を取り、

$$
 C_8=(G_0\otimes G_1)^{-1} C_0(G_0\otimes G_1)
$$

を課す。tc-edge の一意性から、第一辺の一致で以後の全ての辺も同じ操作で復元できる。実際、最初の八辺を $G$ による共役で前後に並べれば、境界は第七辺から第八辺への検査で保証される。逆向きは tc-period による。さらに [出典の区間検査の補足](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/research/NOTES.md) により、九辺すべてで最初の二条件を、八つの隣接対で第三条件を確認すれば、この共役は自動的に成立する。特に射影安定化群が有限な安定候補では、解はその群の位数の八倍を周期に持つ。これは証明書についての周期であり、標識付き代数の最小周期を与えるものではない。

**安定な四窓での30変数への縮小。** 内部次数四までのbar検査を通った二次14641型の候補で、四窓の射影安定化群を有限とする。特に安定な四窓に使える。全ての正整数 $N$ で $[N]_q\ne0$ を満たす非零スカラーの解があるための必要十分条件は次の有限検査に成功することである。

- tc-finite から $q=1$、周期八だけを検査すればよい。群の元の探索は不要となる。最高次を通る作用は各位置で $-I$ である。
- 初期値 $P=D_0/2$ は $R_0$ への射影で、二つの部分トレースがともに $3I/2$ である。sw-stabilizer によれば一辺の射影安定化群も有限なので、tc-partial のリー代数は零である。従ってこの線型条件の解空間は必ず非空で、次元は $6(16-6)-2(16-1)=30$ となる。
- この30変数だけから八段の逆行列と線型系を計算し、全て解けて $D_8=D_0$ なら成功である。分母の非消滅も課す。逆も一意復元による。安定性の代わりに、一辺の射影安定化群のリー代数が零であることを先に検査してもよい。

この方法は未認証の安定な四窓を調べるための十分条件である。一般次元でのスカラーによる全被覆には [tc-zero-elliptic](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/tc-zero.tex)、[ss-obstruction、ss-uniform](https://github.com/uedakazushi/as-decidability/blob/8b0410f1a559b9bc5bdeca6c4a3f54200310d6c2/papers/sections/sklyanin-slide.tex) の正則な反例がある。反例は三次元であり、四窓での不成立や成分の不存在を意味しない。

**確認範囲。** 出典の論証と四位置への添字の対応を点検。出典の code/verify_three_cert.py で可換四窓の交換写像に続く線型系が階数60であることを有理数消去で確認した。全安定候補での認証可能性、追加成分の有無、周期一表示の存在、形式証明は別の問題である。

## 四窓の初回障害と成分の余次元

固定出典は as-decidability v0.66 の [tt-first、tt-component、tt-segre](https://github.com/uedakazushi/as-decidability/blob/8d41a1b2d366e8b62260b65946d05d04641436ff/papers/sections/tensor-test.tex)、[rc-base](https://github.com/uedakazushi/as-decidability/blob/8d41a1b2d366e8b62260b65946d05d04641436ff/papers/sections/relative-cobar.tex)、[rf-flat、rf-open](https://github.com/uedakazushi/as-decidability/blob/8d41a1b2d366e8b62260b65946d05d04641436ff/papers/sections/relative-flatness.tex)。以下は複素数体上の [大域被覆](../../sections/global_component_coverage.tex) の有限Frobenius atlas で二次性を検査した部分への適用である。閉軌道や辺の有限性を仮定しないので、安定な残余候補にも使える。

有限型アフィン部分族 $T$ の次元を $r$、四頂点に折り畳んだ二次14641型の双対を $E$、$A=E^!$、$S=E_0$ と書く。各始点の $E_i$ は階数 $1,4,6,4,1$ の局所自由加群で、四窓の完全対合がある。内部次数 $N>0$ で次の四項を左から次数 $3,2,1,0$ に置く。

$$
 E_4^\vee\otimes_S A_{N-4}\longrightarrow
 E_3^\vee\otimes_S A_{N-3}\longrightarrow
 E_2^\vee\otimes_S A_{N-2}\longrightarrow
 E_1^\vee\otimes_S A_{N-1}.
$$

微分は一文字の分離と積であり、負の内部次数は零とする。同じ $N$ のこの複体を基底上 $r+1$ 個テンソルし、正のホモロジーを取る。その台に初めて点が入る $N$ は当該点が初めて有限bar検査を落ちる内部次数に一致する。従って正のホモロジーの直和のSegre積上の生成次数を抑えれば、構成可能な被覆の判定と併用できる。$A_N$ の平坦性は不要である。

**初回成分で許される型。** $T$ が滑らかで、内部次数 $N-1$ までのbar検査を通り $N$ で落ちる部分の既約成分の余次元を $c$ とする。生成点のfiberで、通常の右Koszul複体（$A_N$ が次数零）の内部次数 $N$ の正のホモロジーを $H_i$ とする。$\ell+1$ を非零の最大の $i$ とすると $\ell=1,2,3$ である。tt-component の深さは $c$ なので次が従う。

- $c\ge3$ なら非零の添字は $\{2\},\{2,3\},\{2,3,4\}$ のいずれかである。特に $H_2$ は必ず非零である。
- $H_3$ だけが出る成分は $c\le1$、$H_4$ が出て途中に欠けがある成分は $c\le2$ である。一般点がASの既約な族では前者は因子に限られる。
- $c\ge\ell$ なら同じ内部次数で相対複体は生成点の局所環上で完全であり、$(A_N)_{\mathfrak p}$ の射影次元が $\ell$ である。相対完全性だけでこの次数の失敗を排除できない。

一方、相対二次双対の通常の両側Noether性がアフィン開被覆で分かる族なら、基底が曲線でなくても標準AS locus は開で一様有限検査次数が存在する。滑らかな基底の閉点では、特殊ファイバーの両側Noether性と局所環上で片側相対複体が全次数で完全であることから、その点が標準ASと従う。これらの追加仮定を全四窓に課さない。出典側で初回障害の添字と深さの等式、平坦性の論証、四項および余次元への置換を点検した。全安定候補での生成次数の有効上界、十七成分の外の排除、形式証明は得ていない。

## 一辺のトレース三次式による周期一非交叉の除外

固定出典は as-decidability v0.65 の [cy-square](https://github.com/uedakazushi/as-decidability/blob/15e33a026507e759327b1d58c6e02f53c7ff22b8/papers/sections/square-limit.tex)、[cy-pairs](https://github.com/uedakazushi/as-decidability/blob/15e33a026507e759327b1d58c6e02f53c7ff22b8/papers/sections/cyclic-rigidity.tex)、[sw-stabilizer](https://github.com/uedakazushi/as-decidability/blob/15e33a026507e759327b1d58c6e02f53c7ff22b8/papers/sections/short-window.tex)、[fc-profile、fc-four](https://github.com/uedakazushi/as-decidability/blob/15e33a026507e759327b1d58c6e02f53c7ff22b8/papers/sections/four-closure.tex)。以下は本研究への適用。体は標数零の代数閉体とし、複素数体への移行は下記の軌道閉包の節と同じ。

**判定。** 六関係空間 $R$ に対して次節の線型空間 $L$ を計算する。$L$ 上の三次式 $\operatorname{tr}(X^3)$ が恒等的に零でなければ、$R$ を一辺に持つ任意の標準AS四窓のアフィン軌道閉包は、最小周期一の標準AS点を含む。従って GLOBAL-005 / as4-component-complement で周期一の点と交わらない既約成分上では、どの辺でもこの三次式は恒等的に零である。必要な計算は線型消去と、$L$ の基底の一般線型結合を代入した三次多項式の係数比較だけである。

**一径数部分群への移行。** 三次式が非零となる $X$ と対応する $Y$ を取る。半単純部分 $X_s,Y_s$ も同じ線型条件を満たす。実際、$X_s\otimes I+I\otimes Y_s$ は $X\otimes I+I\otimes Y$ の半単純部分であり、この行列の多項式になる。トレースと三乗のトレースは変わらない。各側で対角化すると、$R$ の Plücker 座標の台上で各重みが等しい条件と両側の跡零条件は有理線型である。この解空間の有理点は稠密なので、第一位置の三次式を非零に保ちつつ整数解に移せる。これで一辺の安定化群の乗法群を得る。[thm:all-as-semistable](../../sections/all_as_semistability.tex)、sw-stabilizer、fc-profile により、正の冪を取って特殊線形群の積に持ち上げればテンソルを固定し、四位置の重みは共通である。

**重みの検討。** 跡零の四重み $a,b,c,-a-b-c$ の三乗和は $-3(a+b)(a+c)(b+c)$ である。従って重みを反対符号の二組に分けられない。

1. 全重みが相異なる場合、異なる二文字の六つの和は全て相異なる。衝突があれば互いに素な二対の和が等しく、和は零になるからである。cy-square により全置換係数が非零の量子点へ退化する。[thm:squarefree-window-coverage](../../sections/squarefree_window_coverage.tex) より極限の最小周期は一である。平方項との重みの一致は許している。
2. 相異なる重みが二つなら $2+2$ は除外される。$1+3$ は [thm:binary-torus-windows](../../sections/binary_torus_windows.tex) により元から最小周期一である。
3. 三つの値が等差でなければ、重複を許した二文字の和が無順序対を決める。cy-pairs により各色の出現数はその重複度に一致する。一重の一色だけを拡大する作用で $1+3$ に帰着する。
4. 三つの値が等差なら中央の重複は三乗和の非消滅に反する。順の反転と平行移動・倍率の変更で $0,0,1,2$ と書く。台の各語の和は三で、三色の出現数は $(2,1,1)$ または $(1,3,0)$ である。前者は重み二の文字についての非退化性から必ず現れる。各位置で中央の文字に重み三、他に負一を与えると、前者だけを残す非零アフィン極限を得る。fc-four によりこの極限も標準ASで、中央の文字で $1+3$ の作用がある。よって極限は最小周期一である。

各既約成分は連結な基底変更群で保たれ、標準AS軌跡の中で閉なので、この退化はその点を含む全ての成分で使える。三次式の恒等消滅だけから周期一非交叉は従わない。非消滅から元の窓自体の周期一が従うとも主張しない。

**確認範囲。** 出典の仮定と上記の窓の定理を照合した。三乗和の恒等式を整数多項式で展開検算し、最小値を零にした $0\le a\le b\le c\le d\le20$ の整数列で跡零化後の三乗和が非零となる二値40、三値560、四値1050列の分岐と、等差の場合の全出現数を検算。全成分に対する実行や既存分類の再監査は未実施。

## 一辺から二重みの全窓を検出する

固定出典は as-decidability v0.64 の [cf-lie、cf-edge、cf-product](https://github.com/uedakazushi/as-decidability/blob/c098408ade1832f28445e887a648202ae6b70dc4/papers/sections/color-forcing.tex)、[sw-stabilizer](https://github.com/uedakazushi/as-decidability/blob/c098408ade1832f28445e887a648202ae6b70dc4/papers/sections/short-window.tex)、[fc-profile、fc-four](https://github.com/uedakazushi/as-decidability/blob/c098408ade1832f28445e887a648202ae6b70dc4/papers/sections/four-closure.tex)。標数零の代数閉体への移行は次節と同じ。一つの六関係空間 $R\subset U\otimes U'$ でトレース零の二行列 $X,Y$ に線型条件 $(X\otimes I+I\otimes Y)R\subset R$ を課し、解空間の第一成分への射影を $L\subset\mathfrak{sl}(U)$ とする。次の二つを独立に検査する。

- **$1+3$** では $L+\Bbbk I$ にトレース一の階数一の行列がある。全ての二次小行列式を零にする条件で検出できる。
- **$2+2$** では $L$ に $X^2=I$ の解がある。cf-lie の $X$ を二で割った規格化である。

**適用。** 次節の $B$ に入り、apolar商の被約bar複体で内部次数四まで対角外ホモロジーが消える四窓を取る。いずれかの検査が成功すれば標準ASである。実際、cf-lie により一辺の射影安定化群に指定した二重みを第一位置に持つ乗法群がある。$Y$ には追加のスペクトル条件を要しない。sw-stabilizer から四窓へ持ち上がり、半安定性から特殊線形群への持上げはテンソルを固定する。fc-profile によって四位置の重みが揃い、fc-four により正則性も従う。従って [thm:binary-torus-windows](../../sections/binary_torus_windows.tex) が使える。前者は三生成二次三次元正則代数に中心文字を加えたものの添字反復で最小周期一、後者は thm:split-inverse-transporter の可逆チャートに入り二次PBWとなる。逆に同定理の該当する作用があればどの辺でも対応する検査が成功する。

**成分被覆への帰結。** 標準ASなら [thm:all-as-semistable](../../sections/all_as_semistability.tex) とKoszul性から窓側の二仮定は自動的である。よって GLOBAL-005 / as4-component-complement で一つの $R$ から複数の窓を復元する場合も、$1+3$ の検査が成功した時点で、その辺を持つ全ての標準AS窓を周期一非交叉成分の候補から外せる。$2+2$ の検出だけでは周期一とはいえない。検査失敗から安定性や成分の未被覆も従わない。

**確認範囲。** 一辺への射影と全窓への持上げの仮定を区別し、二つの行列条件と本稿の二重み定理の仮定・結論を照合した。出典側では基底変更した外積で二行列の線型条件と規格化を有理数上で検算。全成分の走査・本稿の既存分類の全依存再監査は行っていない。

## 非安定な全四窓での認識と成分の交叉

固定出典は as-decidability v0.63 の [四次元の等号解析](https://github.com/uedakazushi/as-decidability/blob/01e9ee6f74ddf0a4a3f92f65efc3deddbead6d08/papers/sections/four-closure.tex) の **fc-profile、fc-four** と [閉軌道判定](https://github.com/uedakazushi/as-decidability/blob/01e9ee6f74ddf0a4a3f92f65efc3deddbead6d08/papers/sections/closed-recognition.tex) の **cl-transfer、cl-incidence、cl-four**。四位置を独立に動かす $G=\mathrm{SL}_4^4$ のアフィン軌道を使う。安定とは閉軌道かつ安定化群が有限であること。以下は複素数体での適用であり、標数零の代数閉体へは個々のテンソルと必要な点の係数の生成する有限生成体を複素数体に埋め込んで移せる。軌道閉包とその差、安定化群の次元は代数閉拡大で保たれ、Koszul性は各内部次数の階数検査を一つずつ比較できる。

**全四窓の有限検査。** $X$ を各巡回切断の階数が $1,4,6,4,1$ 以下の閉錐とする。次の条件をまとめて $B$ と書く。

1. 全階数が指定値に等しく、apolar商が二次関係で定義される。
2. 四つの六関係空間に非零純テンソルがなく、各点対応の両射影の幾何学的ファイバーが空または一点である。

[thm:all-as-semistable](../../sections/all_as_semistability.tex) により標準ASなら $B$ に入る。幅二で純テンソルがないこと、幅三の両端で階数が三以上であることが一般定理の仮定に対応する。従って fc-four から次が従う。

- 標準AS点のアフィン軌道閉包は中間の全ての点も標準ASである。同じ商点を持つ $X$ の全点も標準ASである。
- 安定でない点では、上の二条件が標準ASの必要十分条件となる。点対応が正次元でも使える。[四辺有限の場合](../../sections/finite_window_semistability.tex) の thm:all-finite-windows-semistable では四辺有限の仮定からの解析もある。ここでは $B$ 自体を検査する。
- 安定な候補に一様な全次数判定が得られれば、$X\setminus B$ が有限bar条件と交わらなくなるまで消去で次数を上げ、その次数との最大値を取れば全対象の判定次数になる。この探索の停止は $X\setminus B$ に標準AS点がないことから従う。安定な候補での次数は未決である。

**GLOBAL-005 への適用。** 既知の成分閉包を含め、$G$ 不変な閉錐 $Z_i\subset X$ の任意のリストを考える。これらの共通部分に非安定な標準AS点があることは、各 $Z_i$ の商像の共通部分に、閉軌道代表が $B$ に入り安定化群が正次元である点があることと同値である。実際、共通の閉軌道が各 $Z_i$ に含まれる。安定な閉軌道では同じファイバーに他の軌道はない。従ってこの交叉の検査は、元の共通部分での $B$ と非安定性の同時判定でも、商上の閉軌道だけでも有限消去で実行できる。$X$ の既約成分で非安定な標準AS点に会うものは、その点から全次数条件の各開性でAS点が稠密となる。この部分の通過成分と多重交叉の非空性を調べる際に新しい全次数証明書は要らない。

点の所属と全通過成分の決定は区別する。[四辺有限窓の二成分被覆](../../sections/double_middle_finite_windows.tex) の cor:all-nonstable-finite-two-component-cover や [閉極限も有限な場合](../../sections/finite_torus_slices.tex) の cor:finite-closed-limit-component-cover の仮定を外して W/B 被覆を結論してはいない。有限辺の $L_4$ で残る安定点や、周期1非交叉成分の有無は未解決。上記は仮定と証明の対応を点検した外部入力であり、十七成分の交叉の消去計算や全依存の独立再検証は未実施である。

## 四辺の同時半安定性と行列環による標準AS延長の判定

固定出典は as-decidability v0.62 の [相補切断](https://github.com/uedakazushi/as-decidability/blob/04d0c5941bacf8369ad62f5c85666a3ede5c9e44/papers/sections/complementary-cuts.tex) の **cc-orbit、cc-four**、[一辺の直交射影](https://github.com/uedakazushi/as-decidability/blob/04d0c5941bacf8369ad62f5c85666a3ede5c9e44/papers/sections/braid-neighbor.tex) の **bn-basis、bn-regular、bn-cycle**、[積と表現](https://github.com/uedakazushi/as-decidability/blob/04d0c5941bacf8369ad62f5c85666a3ede5c9e44/papers/sections/sharp-braid.tex) の **sb-rigid**、[全窓](https://github.com/uedakazushi/as-decidability/blob/04d0c5941bacf8369ad62f5c85666a3ede5c9e44/papers/sections/braid-window.tex) の **sb-window、sb-compute、bn-open**、[成分と退化](https://github.com/uedakazushi/as-decidability/blob/04d0c5941bacf8369ad62f5c85666a3ede5c9e44/papers/sections/quantum-incidence.tex) の **qi-components、qi-orbit**、[二位置の判定](https://github.com/uedakazushi/as-decidability/blob/04d0c5941bacf8369ad62f5c85666a3ede5c9e44/papers/sections/braid-compression.tex) の **br-last、br-period** と [一切断の等号](https://github.com/uedakazushi/as-decidability/blob/04d0c5941bacf8369ad62f5c85666a3ede5c9e44/papers/sections/braid-nonquadratic.tex) の **bq-last**。以下の内積を使う判定は複素数体上で行う。内積を伴う条件を複素Zariski可構成とは仮定しない。

**全標準AS窓に共通する制約。** [thm:all-as-semistable](../../sections/all_as_semistability.tex) の両射影のファイバーと純テンソルの条件は cc-four の仮定を満たす。従って各六平面の Plücker ベクトルは二位置の特殊線形群の積で半安定である。任意の二次元文字空間に反対側の全文字を掛けた二次双対での積像は五次元以上であり、六平面と任意の片側二平面に制限した空間との交わりは**高々一次元**に強まる。四テンソルのアフィン軌道閉包では全隣接切断の階数六が保たれ、全辺は依然として同時半安定である。従って閉極限での階数低下の検査は省ける。閉極限の二次性やAS性はここからは出ない。一辺でも二位置同時に多安定なら窓は多安定である。

**未認証の六平面から標準AS窓へ。** $R\subset U_0\otimes U_1$ に対し二つの内積を選び、直交射影 $P_R$ と $F=I-2P_R$ を作る。第一因子を消した非正規化部分トレースが恒等で、第一因子で分けた16ブロックが Hilbert–Schmidt 正規直交基底をなす場合を扱う。すると標準AS四窓への延長の必要十分条件は、sb-rigid の16次元の積が結合的で中心が一次元になることである。実際、標準ASなら四テンソルは半安定で、br-last の未指定二位置についても半安定である。逆にこの判定に通れば sb-window の反復は一回で終了する。四次元の既約表現から次辺を作り、三位置の交わりの基底を最後の位置に付ければ、全次数で正則な多安定四窓を得る。最初の二位置を固定したまま、他の標準AS延長は残らない。

さらに $0\ne w\in R\otimes U_2\otimes U_3$ に未指定二位置の半安定性だけを課すと、位置 $1,2$ への切断階数は六以上である。六の場合の全軌道は bq-last の四次元表現で決まり、可約表現なら全幅の標準階数条件と二次性を同時には満たさない。従って候補の生成段階で他の全ての階数と二次性を先に調べる必要はない。直交性を満たす基底がない場合、この行列環判定から除外の結論は出ない。

**周期1非交叉成分の探索。** 成功した窓の四辺を $R_0,\ldots,R_3$ とする。最小周期は $R_j$ が二位置の基底変更で $R_0$ と一致する最初の $1\le j\le4$ である。特に $R_1$ と一致する場合は、同じユニタリ対合を全位置に用いる通常表示がある。第一辺の像の閉包がこのような周期1の辺を含む標準AS成分は、周期1非交叉の候補から外せる。実際、bn-open の開部分に制限し、当該成分の標準AS点では第二辺が右側安定であることを用いる。そこでの第一辺への射は幾何学的商であり、成分の相対閉包は残る二位置の基底変更で不変なので、閉像からこの辺の唯一の延長が戻る。これは標準AS点であり、もとの成分に属する。例えば bn-cycle の三文字の符号付き交換に第四文字による三巡回を付けた辺では、この判定が使える。二位置の射影安定化群は一次元で量子型ではない。ただし、全ての周期1点がこの方法で検出できるかは分からない。

以上は外部原稿と内部定理の仮定を照合した帰結である。内部の全依存を再監査したものではない。

## 三表への所属と周期1非交叉成分の一辺での検査

固定出典は as-decidability v0.59 の [量子型の近傍](https://github.com/uedakazushi/as-decidability/blob/eca4ef4c65ff35e08466db5efce37dbdcc2d93a0/papers/sections/quantum-neighbor.tex) の **qn-open、qn-boundary**、[成分と退化](https://github.com/uedakazushi/as-decidability/blob/eca4ef4c65ff35e08466db5efce37dbdcc2d93a0/papers/sections/quantum-incidence.tex) の **qi-components、qi-orbit、qi-model**、[超平面の三次判定](https://github.com/uedakazushi/as-decidability/blob/eca4ef4c65ff35e08466db5efce37dbdcc2d93a0/papers/sections/point-hyperplane.tex) の **pp-single、pp-cubic**。内部の [全標準AS窓の辺](../../sections/all_as_semistability.tex) の thm:all-as-semistable と、下記 v0.57 の ed-four から、標準ASなら各辺は左右それぞれ安定である。以下は複素数体上で述べる。幾何点で使う有限階数・軌道閉包の条件は、係数を含む有限生成体を複素数体に埋め込んで照合できる。

**個々の標準AS点。** [三表](../../sections/quantum_universal_chambers.tex) の thm:quantum-universal-chambers が扱う量子背景 $v$ を指定する。標準AS四窓 $w$ がその三表に属する必要十分条件は、第一辺 $R_0(w)$ の $\mathrm{PGL}_4^2$ 軌道の Grassmann 多様体 $\operatorname{Gr}(6,16)$ 内の閉包が $R_0(v)$ を含むことである。実際、qi-orbit で必要な残りの検査は $R_1(w)$ の右側半安定性一つで足り、これは上記の内部入力から従う。任意の量子背景への所属は、六つの非零倍率と二位置の基底を動かして判定する。さらに三表の和の内部では、添字保持同型も射影軌道の閉包への所属も、それぞれ第一辺の軌道と軌道閉包で判定できる。この範囲で第一辺を固定して別の離散的なAS延長を探索する必要はない。

**成分への適用。** 全標準AS軌跡の一つの既約成分、またはそのような成分の多重交叉の一つの既約成分を取る。これが量子点に会う必要十分条件は、第一辺への像の閉包が量子型の辺に会うことである。実際、有限候補内で閉包を取り、内部次数四までを通る開部分に制限すると、標準AS点が稠密な対応する成分を得る。$R_1$ の右側安定性はその生成点で成立するから qn-boundary が適用でき、得られる量子点も標準ASである。従って周期1部分に交わらない成分の探索では、第一辺の像の閉包が量子型を避けるものに限定できる。逆に量子型を避けても一般の周期1点との交わりは残り得る。係数を動かして得る成分内の接続と、個々の点の三表への所属は区別する。

**未認証の一辺。** 量子型へ退化する六平面 $R$ が標準AS窓に延びる必要十分条件は、右側半安定な六平面 $S$ が存在し、$(R\otimes V_2)\cap(V_0\otimes S)$ の次元が四以上となることである。qi-model において $d=4$ とし、必要性には内部の辺の定理を使う。右側半安定性は第二因子の次元 1,2,3 の部分空間との交わりの上限が順に 1,3,4 となる条件である。特に純テンソルがなく、点対応の両射影が高々一点のファイバーを持ち、左射影像が平面を含む場合は、pp-cubic により移動前後の平面の零化直線で二位置を同一視し、同じ六平面を二つ並べて三次の交わりが四次元かだけを検査すればよい。成立すれば正則な中心文字を持つ周期1表示を得る。[有理数実装](https://github.com/uedakazushi/as-decidability/blob/eca4ef4c65ff35e08466db5efce37dbdcc2d93a0/code/hyperplane_edge.py) はこの一辺の仮定と零化直線を入力側で確認した場合に使える。

出典側の証明と四次元での仮定の対応を点検し、上記実装の四文字での正負両例を確認した。三表の再分類、内部の辺の定理の全依存先の再監査、未知の成分の存在・不存在の決定は含まない。

## 全標準AS窓の各辺の片側安定性と中央一行列による同型判定

固定出典は as-decidability v0.57 の [点対応](https://github.com/uedakazushi/as-decidability/blob/2c8e1eb04a896fb2110ce078c8bcfcfa85be55fb/papers/sections/edge-degree.tex) の **ed-strict、ed-four**、[同型判定](https://github.com/uedakazushi/as-decidability/blob/2c8e1eb04a896fb2110ce078c8bcfcfa85be55fb/papers/sections/edge-quotient.tex) の **edge-extend、edge-minors**。複素数体上で適用する。ここで使う有限次元の議論は標数零の代数閉体でも同じである。内部入力は [全標準AS窓の辺](../../sections/all_as_semistability.tex) の thm:all-as-semistable と [二窓からの延長](../../sections/cut_serre_criterion.tex) の cor:two-window-extension である。

**各辺の制約。** 標準有限双対Frobenius窓で全辺に非零の純テンソル関係がなく、点対応の各射影の幾何学的ファイバーが空または一点とする。全標準AS窓はこれを満たす。各 $R_i\subset V_i\otimes V_{i+1}$ について、右側で $S\subset V_{i+1}$ の次元が順に 1,2,3 なら

$$
\dim(R_i\cap(V_i\otimes S))\le 0,\ 2,\ 3
$$

がそれぞれ成立し、左側も同様である。両端は純関係の不在と、双対文字を一つ代入したときの階数が三以上であることによる。中央には ed-strict が適用できる。実際、四次元では同系の幅 $1,2,1$ の三下界が双対の相補対合によってちょうど二つの射影の条件になる。従って各辺の片側ずつの特殊線形群についてPlücker点は安定である。両側同時の安定性、四テンソルの安定性はここから主張しない。候補の六平面が二平面との交わりで三次元以上を持つ場合、分類枝の選択に先立って標準ASから除外できる。二平面はGrassmann多様体で動かし、交叉次元は射影の小行列式で検査する。

**中央一行列での検査。** 上の条件を満たす二窓 $(R_0,R_1)$ と $(R'_0,R'_1)$ に対し、$[g]\in\operatorname{PGL}_4$ を中央位置での射影同型とする。次の二つの線型系を作る。剰余写像を $\pi'_i:V'_i\otimes V'_{i+1}\to (V'_i\otimes V'_{i+1})/R'_i$ とする。

$$
 h\longmapsto\pi'_0(h\otimes g)|_{R_0},\qquad
 k\longmapsto\pi'_1(g\otimes k)|_{R_1}.
$$

ともに $60\times16$ 行列で係数は $g$ の成分に線型。二つの階数がともに15以下であることが、$[g]$ が延長できる必要十分条件である。実際には両方15になり、核直線の行列は自動的に可逆である。従って三つの行列の同時探索を、射影15次元の可逆開部分での二組の次数16の小行列式の消滅へ帰着できる。核で両端を取り、残る位置は三文字の積の双対の枠を合わせる。二つの窓の辺像の一方だけが同じ軌道に入る場合も、中央の同一行列が両系を満たすことを検査する。単純点、有限辺、Noether性、通常表示は不要。始点を保った比較であり、移動した窓と比較すればその移動との同型の検査になる。AS性の十分条件や未被覆の辺成分の排除を得たわけではない。

出典側の [有理数版](https://github.com/uedakazushi/as-decidability/blob/2c8e1eb04a896fb2110ce078c8bcfcfa85be55fb/code/edge_isomorphism.py) は指定した $g$ からの延長を求める。未知の $g$ の消去は含まない。一般定理の証明と内部二定理の適用条件をAIで照合し、有理数テストの四次元の正例と負例を再現した。内部定理の全ての長い依存や分類表全体を再監査していない。

## 全標準AS窓を含む開部分での一辺の有限復元と同型の延長

以下は複素数体上での適用である。一般定理の固定出典は [as-decidability v0.55](https://github.com/uedakazushi/as-decidability/tree/71b843582fbd7692ae5dde814474a6d6445f4d33/papers/sections)。窓は射影化し、四つの文字空間の位置別射影基底変更を取る。内部の [全標準AS窓の辺の定理](../../sections/all_as_semistability.tex) `thm:all-as-semistable` を入力する。

**基底を指定した商。** 標準二次Frobenius候補のうち、全辺で非零純テンソル関係がなく、点対の両射影が空または一点のファイバーしか持たず、双対の全始点で内部次数四までbar検査を通る開部分を取る。全標準AS窓を含む。幅二の切断階数は純関係の不在から二以上、幅三の両端は直線ファイバーの不在から三以上である。実際、幅三の双対の任意の非零元は残りの一文字の代入であり、端の切断の核はその点に対応する隣の文字の空間である。幅三の中央も三以上となるので、[旗と同型の延長](https://github.com/uedakazushi/as-decidability/blob/71b843582fbd7692ae5dde814474a6d6445f4d33/papers/sections/flag-transport.tex) の `ft-rank`、`ft-extend`、`ft-quotient` を適用できる。

- 一つの位置の射影基底を固定すると同型関係は閉で、全候補をこの開部分上で一つの準射影多様体により有効に分類できる。二模型の一般点の射影同型が一位置で元の格子の相似類を保てば、全位置で保つ。両特殊点の安定性・有限辺・被約性を仮定しない。残る一位置の基底変更を許せば、その群の軌道比較が改めて必要となる。
- 指定辺の両位置を固定すると、この商から六平面のGrassmann多様体への射は準有限不分岐である。[三次条件からの復元](https://github.com/uedakazushi/as-decidability/blob/71b843582fbd7692ae5dde814474a6d6445f4d33/papers/sections/short-window.tex) の `sw-window`、`sw-finite`、`sw-stabilizer`、`sw-count` で $d=4$、$D=42$、$M=45$ と取ると、一辺の軌道から可能なindexed同型類は高々 $42^{45}$ 個で、候補の代表を列挙できる。二位置の基底を動かす前の固定辺ファイバーは、残る二位置の射影群の自由軌道の有限な非交和である。従って位置別基底変更に不変な既約閉部分の次元とその辺像の閉包の次元の差は30であり、真の軌道退化なら全辺で軌道次元が同じだけ下がる。
- [二窓からの一意延長](../../sections/cut_serre_criterion.tex) `cor:two-window-extension` と [単純点を持つ有限辺](../../sections/four_cycle_quantum_component_germs.tex) `thm:finite-as-edge-component-descent` の主束表示は保持する。ここでの次元差30は単純点なしの N、非有限域でも使える。新しい辺成分を探す場合、辺に見えない連続変形はない。辺像が既知の $L_W,L_B$ に入っても別の離散的延長がないとは言えない。射の固有性、延長の一意性、四次検査だけでの全AS判定は得ていない。

## 周期表示の特殊化と指定した格子

[周期表示の商](https://github.com/uedakazushi/as-decidability/blob/71b843582fbd7692ae5dde814474a6d6445f4d33/papers/sections/periodic-limits.tex) の `pl-lattice`、`pl-torsion`、`pl-classical`、`pl-stable` を $h=1,2$ に適用する。ここで多安定は非零なアフィン代表の $\mathrm{SL}_4^4$ 軌道が閉であること、安定はさらに射影安定化群が有限であることをいう。

- **安定な特殊点。** 四テンソルとその一移動または二移動を結ぶ射影同型の入射は安定部分上で有限不分岐で、指定した一般の移動同型そのものが元の格子上に延びる。特殊点がASなら最小周期は増えない。[被約有限域の周期特殊化](../../sections/four_cycle_quantum_component_germs.tex) `cor:finite-as-graded-fiber-specialization` とは適用範囲が異なる。二十点の置換による個数評価は使わず、安定なら非被約・非有限の辺も扱える。
- **多安定な特殊点。** [有限位数のgraded根の注意](graded_image_fibers.tex) の格子問題では、一般点の指定した通常表示で巡回補正の全固有値が単元（特に有限位数）なら、有限体拡大後に共通格子を取り直して、一般のgraded表示を保ち、特殊点を指定されたindexed軌道に入れられる。一般の射影基底変更は各行列の行列式の四乗根を取り、スカラーを一般テンソルの代表に吸収して特殊線形にできる。指定格子への延長をこの主張だけから推論しない。
- **表示を選び直せる場合。** indexed同型を保って巡回補正の位数を一周期なら32以下、二周期なら128以下にできる。この操作は指定したgraded同型類を変え得る。多安定点上で周期が $h$ を割る条件は相対閉であり、多項式窓を通る外部 `dp-global` の各成分の多安定点は符号付き巡回表示を持つ。非閉軌道の全AS特殊化への拡張は残る。

**正規直線。** [周期を指定しない探索](https://github.com/uedakazushi/as-decidability/blob/71b843582fbd7692ae5dde814474a6d6445f4d33/papers/sections/normal-lines.tex) の `nl-search`、`nl-central` により、上の開部分で正規一次直線の全両側列は最初の一つの射影三空間内の閉部分と帰還写像から求まる。幅二で乗法単射なら、周期を別途課さずとも四周期の直線列で最高形式の四超平面への制限は零となる。従って下記の `ihp-cutoff` の七次判定を使える。幅二の乗法に核がある正規族をこの帰結で扱わない。

**確認範囲。** 外部の各節の一般証明とその依存箇所を担当間で論理点検し、内部の辺・単純点・格子の各主張と仮定を照合した。外部の整数・有理数検算は次数式、順序、巡回補正等の補助検算である。内部の辺の定理に至る全分類の独立再監査、商環の全生成元の具体計算、人間の査読、形式証明は未実施。

## 多項式窓の六成分に共通する非可換な二つの同型類

複素数上、四つの一次生成元のうち $x_1,x_2$ を中心とし、残りの関係を

$
[y_1,y_2]=f(x_1,x_2),\qquad f\in\operatorname{Sym}^2\langle x_1,x_2\rangle
$

とした窓は、**全ての f で標準ASであり、多項式窓を通る六つの大域成分すべてに入る**。非零 f では $x_1^2$ と $x_1x_2$ の二つが添字を保つ同型類の代表となる。固定出典は [as-decidability v0.45 の Poisson 構造と対称性](https://github.com/uedakazushi/as-decidability/blob/4023a656fcaf2179a213d068b200d26f3bd560bd/papers/sections/poisson-symmetries.tex) の `vert-six` 証明(iii)、`vert-pbw`。高次元の積の個数に関する s≥2 という仮定は、この四文字の例には不要である。

- 全次数の確認は順序語によるPBW性、可換点での最高次対合の完全性、非零の一様倍率の同型から従う。多項式窓の [六成分の相異性](../../sections/polynomial_window_poisson_components.tex) は内部の `thm:polynomial-poisson-slice` と `thm:polynomial-six-global-components-and-orbit-parameters` を使う。対応する一形式は $f(x_1,x_2)(x_1\,dx_2-x_2\,dx_1)$ である。例外型への所属も線型写像の退化で確認できる。量子化で二つの一次式の積への高次補正が消えるため、形式芽での共通所属をこの代数族の全体に移せる。
- 点対応の第一射影は被約台が $f=0$ で、一平面と二平面の和を区別する。従って提示した六関係のいずれかに同時基底変更できた通常表示については、六つの閉包への所属とAS性を別々に検査しなくてよい。特に成分間の交叉を調べる際、可換点を除いても六成分は同じ二つの非可換な正例を共有する。この計算は六成分の交叉の全点の分類でも、他の成分の非交叉の証明でもない。

## 孤立した二平面分解での負の内部次数の変形

[孤立窓の通常表示](../../sections/isolated_split_component.tex) の `thm:isolated-split-graded-fiber` で一移動を選ぶ際、[外部の具体的な六関係](https://github.com/uedakazushi/as-decidability/blob/4023a656fcaf2179a213d068b200d26f3bd560bd/papers/sections/isolated-extension.tex) に記載された通常表示 B では、二色の一方の関係 $r_Y$ を特定の $x\in X$ に送り他を零にする写像が $\mathrm{HH}^2(B,B)_{-1}$ の非零類になる。固定出典は同節の `be-D`、`be-no-normal`、`be-central` と直後の注意。内部次数零での四窓の孤立性と両立する。一次の中心変数 z を足すと $r_Y=\theta xz$ が全ての θ で正則な五文字の族を与える。θ≠0 で元の B への分裂全射はない。四窓の孤立性を中心拡大の剛性にまで使うことはできない。通常表示を指定した結論であり、全ての一移動について同じ負次数類を主張しない。

外部の [行列計算](https://github.com/uedakazushi/as-decidability/blob/4023a656fcaf2179a213d068b200d26f3bd560bd/code/verify_isolated_extension.py) をSymPyで実行し、六次式を法として三辺、交換の両方向の可逆性、重なりの恒等式を検査した。六成分所属の証明と点対応を照合した。全AS窓の被覆、六成分の交叉の完全な決定、形式証明、新規性確認は含まない。

## 射影安定化群の最大階数と二平面分解の個数

**標準四窓の有限Frobenius候補で、射影安定化群の階数が三なら、AS正則性は各辺の六関係に非零の純テンソルがないことと同値である。このときのAS点は量子多項式環の窓に尽きる。** 四位置を独立に基底変更し、添字を保つ同型を使う。階数は極大トーラスの次元であり、安定化群そのものの次元とは区別する。量子点には可換多項式窓も含める。

固定出典は [as-decidability v0.44 の一位置への射影](https://github.com/uedakazushi/as-decidability/blob/ed9d2e9cdcee4fccacc3ba4806d26da81b12ad1f/papers/sections/torus-projection.tex) の `tp-inject`、`tp-gap`、`tp-quantum` と [置換語の判定](https://github.com/uedakazushi/as-decidability/blob/ed9d2e9cdcee4fccacc3ba4806d26da81b12ad1f/papers/sections/character-obstruction.tex) の `cho-quantum`。候補は二次双対の二次性、幅0〜5の 146410、全ての最高次対合を課したものに限る。隣接切断の階数条件だけを課した周囲空間に適用しない。

- 必要性は内部の [全標準AS窓の辺](../../sections/all_as_semistability.tex) `thm:all-as-semistable` による。有限辺を別途仮定しない。
- 十分性では、安定化群が一位置に忠実に作用するため階数は三以下。最大階数ではどの位置の四重みもアフィン独立で、隣接重み集合が平行移動で一致しない辺には少なくとも二本の独立な単項式関係がある。純テンソルを排除すると四位置の重みが揃い、最高次テンソルの台は置換語に入る。一つの非零係数からの隣接交換で全係数が非零になり、外部定理で量子点を得る。量子点はPBWであり、四文字の共通倍率作用をスカラーで割ると階数三を実現する。
- 各辺での純テンソルの存在は二つの射影空間の積上の入射で検査できる。最大階数は四つの基底変更後のテンソルの台を有限個列挙して検査できる。各台で、現れる四文字語の重みが全て等しいという整数行列の核次元から各位置のスカラーの四次元を引く。実現可能な台での最大値が階数となる。トーラスをスカラーを含む群に持ち上げ、同時対角化すれば全てを拾う。これらは標数零の代数閉体上でも同じ証明である。

[二平面分解を忘れる系](../../sections/split_inverse_windows.tex) `cor:split-finite-unmarking` の有限性は、同じ固定出典の `tp-count` によって**順序付きで高々六通り、順序を忘れて高々三通り**となる。いずれも射影安定化群の恒等成分による共役を除く。固定した極大トーラスに移して対角化した後、最初の位置の二文字の選択が他の位置の作用も決める。補集合の選択は全位置での二色同時交換を表すため、最初から順序なしの二分割三通りで足りる。共役類への交換が自由である必要はない。特に階数一で分解が存在すれば、原始的な一径数は符号を除き一つなので順序なしで一通りとなる。

**孤立例からの応用。** [孤立点](../../sections/isolated_split_component.tex) `thm:isolated-split-component` の開軌道は射影次元59、安定化群は次元一である。半安定部分ではこの軌道が閉じ、量子点は半安定かつ軌道次元57以下だから、その閉包に量子点はない。この一例により、量子点に会う成分だけで全成分を認証する方針は除外される。半安定性と次元の比較は [閉条件の命題](https://github.com/uedakazushi/as-decidability/blob/ed9d2e9cdcee4fccacc3ba4806d26da81b12ad1f/papers/sections/product-exclusion.tex) `px-closed` を参照。さらに [複数因子の移送](https://github.com/uedakazushi/as-decidability/blob/ed9d2e9cdcee4fccacc3ba4806d26da81b12ad1f/papers/sections/nonquantum-transfer.tex) `nt-separate`、`nt-cross` はこの共同研究の四次元入力で、一般次元に量子点を含まない成分と小さい成分の交叉の持上げを与える。高次元での異なる因子数は異なる既約成分の一覧を与える。さらに [全倍率での積](https://github.com/uedakazushi/as-decidability/blob/4023a656fcaf2179a213d068b200d26f3bd560bd/papers/sections/isolated-connected.tex) の `kun-clopen` と `kun-one` により、四次元因子だけなら一つの開閉成分、一文字を加えると別成分への接続を得る。他の一覧同士の連結性は一般には未判定。

ここでの確認範囲は、固定出典の仮定と証明、内部定理の適用、二分割の数え方である。全AS窓の辺の定理の上流全体の再検証、階数二以下の全分類、形式証明、新規性確認は行っていない。

## 量子窓に退化する三表の閉包と一般最小周期四の成分

[量子窓への流入の閉性](../../sections/quantum_regular_closure.tex) の `thm:quantum-regular-closure` を四次元での先行入力とする。外部の [as-decidability v0.47](https://github.com/uedakazushi/as-decidability/blob/ef698cc10a6487afcb7eee078f8f3506b87ad404/papers/sections/filtered-limits.tex) の `filt-weight` 、`filt-limit` 、`filt-separated` 、`filt-nerve` を、四つの一文字、すなわち $S=S_{4,0}$ に適用する。今回は **全三表に共通の一つの有限検査** と、その閉包での交叉を扱う。

二次双対が有限Frobenius型14641となる候補空間の射影化を $Q$、そのAS部分を $K$、全量子窓の飽和を $S$ とする。$F$ を軌道閉包が $S$ に会う候補全体、$D$ を $F$ の $Q$ 内の閉包とする。$D$ は量子点だけの閉包と区別する。四つの一文字の積は通常の多項式環であり、自由な交換倍率で量子窓を尽くす。閉軌道と極大トーラスは外部の `filt-separated` の s=0 で確認できる。外部定理により $D\cap U_{4,N}=D\cap K=F$ となる N を有限探索できる。三表を使えば内部の [構成可能な被覆の判定](../../sections/global_component_coverage.tex) `thm:constructible-cover-finite-certificate` を $D$ に制限してもよい。$U_{4,N}$ は二次双対の内部次数 N までの bar 検査。N の数値は未算出。標数零の代数閉体には、有限な一径数表示と閉包、各有限検査を移行する。実際、$F\subset K$ は群不変開条件を各次数で用い、$D\cap U_{4,N}\subset F$ は一つの有限条件なので十分である。

$Y\subset Q$ を基底変更不変な既約閉集合で、一般点が周期二の表示を持たないものとする。下記の周期表と [30節点四次三様体型の量子点](../../sections/global_component_coverage.tex) `thm:walsh-component-period-one-anchor` の一軌道 $q_*$ を用いると、次の等式と同値が成り立つ。$C$ は同定理の射影75次元成分を $Q$ に制限したもの、$F(q_*)$ はこの一軌道へ退化する全点である。

$$
 Y\cap D\cap U_{4,N}=Y\cap F(q_*)=Y\cap D\cap K\cap C,
 \qquad Y\cap D\cap U_{4,N}\ne\varnothing\ \Longleftrightarrow\ q_*\subset Y .
$$

実際、周期二の表示を持つ開近傍と $Y$ は交わらない。よって $Y$ の量子点は原始四乗根の一軌道だけである。30節点四次三様体型の表示 $(1,1,-i,-i,1,-1)$ で $X_jX_k=q_{jk}X_kX_j$ としたとき $T_{012},T_{013},T_{023},T_{123}$ は $-i,i,-i,i$ となり、有向面値は全部 $i$ である。逆規約では全てその逆数となる。$Y\cap F$ の点の量子極限も $Y$ に入る。`filt-weight` で一径数を選べ、[量子点への流入の所属](../../sections/quantum_ore_component_incidence.tex) の `thm:quantum-ore-incidence` によりその全点が $C$ に入る。逆に $q_*$ 自身は正例である。

従って、この種の任意個の候補成分と $D$ の多重交叉について、各候補が $q_*$ を含むかだけを調べればよい。全てが含めば同じ周期一点が証人となり、一つでも含まなければ同じ N 以内に空になる。これは $D$ 外での30節点四次三様体型との交叉を排除しない。個々の周期四点が必ず $D$ に入るという主張でもない。前提は一般点での周期の制限で、単発の周期四点の存在だけでは足りない。

外部・内部の該当する仮定と証明、倍率の規約を照合した。内部の全上流の独立監査、隣接階数だけの周囲スキーム全体への拡張、形式証明、分類本体の新たな被覆完了は主張しない。

## 量子点を通る全候補の周期とKoszul開近傍

**帰結。一般最小周期四の既約成分が量子点を含むなら、その量子点は四つの面値が全て同じ原始四乗根となる一軌道に限られる。** 四辺有限性は仮定しない。一般点が周期二の表示を持たない既約族の閉包にも同じ制限がある。等調和五直線型は前節の通り量子点に会わない。

固定出典は [as-decidability v0.42](https://github.com/uedakazushi/as-decidability/blob/2b60a90d55804ba8b8e4934739d09c07e3ed5611/papers/sections/resonance-reduction.tex) の `rr-quantum` と `rr-period`。四窓は位置別基底変更を許し、二次双対が有限Frobenius型 14641 である候補空間内で考える。周期は添字保持同型での表示の周期である。表は特定の量子背景への退化ファイバーを超えて、**その点のあるZariski開近傍の全候補**に成り立つ。アフィンでの定理をスカラーで飽和し射影化する。固定出典の基礎体は複素数体。表の主張は代数閉体、標数零でも成り立つ。実際、切片・移動・整数関係の証明はこの仮定だけで成立し、三文字の有効開部分の条件も有限な階数・幾何学性条件である。必要ならば有効開部分の包含は代数閉体の移行原理で、そこからのbar完全性は各内部次数ごとに同じ原理で移せる。

| 向き付き面値（積一） | 近傍全体で使える周期 | この判定による全点Koszul開近傍 |
|---|---:|---|
| 相異なる、ちょうど一対一致、またはちょうど三面一致 | 1 | 得られる。単一重複値が1のときも含む |
| 二対 (c,c,d,d)、c≠d、cd=1 | 1 | 未判定 |
| 二対 (c,c,d,d)、c≠d、cd=−1 | 2 | 未判定 |
| 全て1 | 1 | 未判定 |
| 全て−1 | 2 | 未判定 |
| 全て同じ原始四乗根 | 4 | 未判定 |

「未判定」はこの二定理だけでの判定状況。モデルの追加条件による既存の認証は保持する。特に全て1の場合の一周期近傍とPoisson六枝は既に [多項式窓の定理](../../sections/polynomial_window_poisson_components.tex) `thm:polynomial-poisson-slice` にあり、一般次元の [行列式点の定理](https://github.com/uedakazushi/as-decidability/blob/2b60a90d55804ba8b8e4934739d09c07e3ed5611/papers/sections/determinant-poisson.tex) `dp-main` と整合する。六枝をこの表から数えたものではない。

### 仮定対応と証明

[四面の共鳴](../../sections/quantum_face_resonance.tex) `thm:quantum-face-resonance` の規約 x_b x_a=q_ab x_a x_b を使う。外部定理での交換係数は u_ab=q_ab⁻¹。面値は (T₁₂₃,T₀₂₃⁻¹,T₀₁₃,T₀₁₂⁻¹) とし T_ijk=q_ij q_jk q_ki。[量子同型](../../sections/quantum_indexed.tex) `thm:quantum-indexed-all` により対角twistと置換で整理でき、奇置換は面を入れ替えるとともに全値を反転する。[全接次元](../../sections/four_cycle_quantum_component_germs.tex) `thm:quantum-all-tangent-face-count` の計算とも一致して、負対 i,j の共鳴は h_i=h_j のときに限り、補集合の二文字への三出力が全て現れる。負位置一つの e_i−e_j の共鳴は残る二面がともに1のときに限る。以下、λ は μ_m(α)=∏_j u_mj^{α_j} の負位置外の共通値。全ての λ の r 乗が1になる代表があれば `rr-period` の指数は r を割る。

- 相異なる場合は共鳴なし。単一の重複対を x,y とすると、出力は z,w の二次式で、重複値が1のときだけ ±(e_z−e_w) もある。z が中心の代表を取れば全て λ=1。負位置一つでは交代性から負位置でも同値になる。順序用の重みを x,y,z,w の順に (−1,1,0,0) とすると、全共鳴に零で最大重複度は二。
- 三面一致では [三面の定理](../../sections/quantum_triple_face.tex) `thm:quantum-triple-face` の中心文字 t と残り三文字を取る。九共鳴の全てで t が負位置の外にあるので λ=1。t に1、他に0を付けると全共鳴で非負、同重みの組の大きさは高々三。これら二項の順序条件は `rr-quantum` の証明末尾の不等式で従う。
- 二対では d≠1 とし、γ=cd、a²=d を選ぶ。[二対の表示](../../sections/quantum_double_pair.tex) `thm:quantum-double-pair` の直前の背景 yx=xy, zx=a xz, zy=a⁻¹ yz, wx=a⁻¹ xw, wy=a yw, wz=γ zw を使う。直接計算で面値は (γa⁻²,γa⁻²,a²,a²) だから、同定理の仮定外の c=1, d=−1 にもこの背景は使える。xy から z^s w^{2−s} への出力で λ=γ^s、zw から x^s y^{2−s} では λ=1。c=1 のとき加わる ±(e_z−e_w) は λ=−1。従って表の周期を得る。
- 全て1なら可換代表を、全て−1なら異なる文字間の交換係数が全て−1の代表を取る。後者は平方出力で λ=1、混合出力で λ=−1。残る二つの原始四乗根は奇置換で同じ軌道となる。既約な族の閉包が周期二の表示を許す開集合に会えば一般点もそこに入る。これで冒頭の制限が従う。

**近傍の周期の鋭さ。** [量子接点の族](../../sections/quantum_tangent_windows.tex) `thm:quantum-tangent-finite`、`cor:quantum-tangent-invariants` の係数行列を一般の C から tC に動かす。t≠0 は補生成元の倍率変更で同型。t=0 は中心文字 X と三文字の巡回交換係数 ζ の量子窓で、面値は全て ζ またはその逆数となる。関係と四次双対直線はこの族で階数一定だからこれは窓の特殊化である。ζ=−1、ζ²=−1 の各場合に、どの開近傍にも最小周期がそれぞれ二、四のAS点がある。従ってその二行の共通周期は改善できない。族を含む既約成分の一般最小周期まではここから決められない。

固定出典の共鳴・周期の仮定、面値と代表、各 λ、既存の量子接点の族への適用を論理点検した。全上流定理の独立再証明、全量子点を通る成分や交叉の列挙、形式証明、新規性の確定は行っていない。

## 一般の成分認識から得る連結成分の制約

一般定理は [as-decidability の成分認識](https://github.com/uedakazushi/as-decidability/blob/78ef42d99259b7b9f355d651eb9bed470c28ffb2/papers/sections/component-recognition.tex)（v0.40、`cr-irreducible`、`cr-connected`、`cr-effective`、`cr-orbits`）。内部の [大域被覆節](../../sections/global_component_coverage.tex) の `prop:as-components-generic-points`、`thm:constructible-cover-finite-certificate`、`cor:period-one-component-finite-certificate` に生成点と負の有限排除は既にある。ここでは四窓の射影有限Frobenius開部分で、全次数AS部分 K に誘導するZariski位相を使う。以下は内部定理の仮定・証明を入力とする帰結である。

**全 K には少なくとも六つの連結成分がある。** 既知十七成分のうち次の五つは、未知の周囲成分も含めて他成分と K 内で交わらない。

- 等調和五直線型は [孤立点定理](../../sections/isolated_split_component.tex) `thm:isolated-split-component` で半安定部分が一つの周囲滑らかな軌道。[全AS半安定性](../../sections/all_as_semistability.tex) `thm:all-as-semistable` によりAS部分もこの一軌道。
- 共役な二軌道成分 C_op⁺, C_op⁻ は大域被覆節 `thm:fourteenth-open-orbit-component` と `cor:fifteenth-conjugate-open-orbit-component` によりそれぞれ全AS点が周囲の滑らかな点で、各々にちょうど二軌道ある。
- 三対一の二成分 I_(3,1)⁺, I_(3,1)⁻ は同節 `thm:seventeen-distinct-as-components` により各々一つのAS軌道で、他成分とのAS交叉がない。

各々は K 内の既約閉部分である。他の既約成分は有限個で、その和が補集合となるので開でもある。従って各々が一つの連結成分である。二軌道の場合も一つの連結成分として数える。多項式窓はこれらの外にあるから下界六を得る。四位置基底変更群は連結で各成分を保つので、同型類集合の商位相でも同じ結論である。成分同士が射影境界で交わる可能性とは両立する。

**既知十七成分のAS部分の和だけを取ると、連結成分数は六以上八以下。** 五つの孤立成分を除く十二頂点は次の三つの連結な部分にまとめられる。

| 頂点数 | 既約成分 | 接続を与えるAS点 |
| --- | --- | --- |
| 9 | 多項式窓を含む六成分、Walsh、反転 B、二捩れ点付き楕円四次型 C₋ | 多項式窓、Bᵢ（i²=−1）、四文字の全反可換量子窓 |
| 2 | 調和六直線型と C₆₅ | K₀ |
| 1 | 複比六直線型 | 一頂点 |

実際、最初の六成分は大域被覆節 `thm:twelve-distinct-as-components-period-one` による。同節 `thm:matrix-ore-triple-incidence` の Bᵢ は量子・Ore・負・Walsh に同時に属する。四文字の量子交換係数を全て −1 とする窓は二次双対が可換な平方零完全交叉であり、[中心PBW節](../../sections/central_pbw_components.tex) `lem:reversible-contains-all-ci-sharp` により反転 B にも属する。ここで Bᵢ は点の名前で、楕円八次被覆型 B と区別する。二頂点の接続は [Bell境界](../../sections/c_ore_bell_boundary.tex) `prop:c-ore-bell-positive-incidence` による。

したがって既知部分の連結性を決める残りの検査は、表の三行を単位とした三対の和集合間のAS交叉で足りる。二辺を肯定できれば残りは不要。分離を証明するには異なるブロックの交叉上で U_N が空となる一つの N を示せばよい。大域被覆節 `prop:bar-minor-cover-certificate` の根基所属で検証できる。上界八を全 K に移すには、例えば既知十七成分の全被覆が別途必要である。未知成分を介する接続や追加の連結成分、各既約成分が周期一に会うかは、この三対の検査のみからは決まらない。

**局所計算の位置付け。** [一般の四面体型](https://github.com/uedakazushi/as-decidability/blob/78ef42d99259b7b9f355d651eb9bed470c28ffb2/papers/sections/quantum-components.tex) の `qc-chart` と `qc-global` は、d=4 の単一重複・重複値非単位の場合に [四窓局所環](../../sections/four_cycle_quantum_component_germs.tex) `thm:quantum-simple-wall-full-germ` の二枝と同じ積の方程式を与える。負位置一つの共鳴には単位面が二つ必要で、負位置二つの共鳴は対応する二面値の一致である。三補正が同じ負位置を持ち、アフィン次元61,63と交叉60（射影60,62と59）を得る。既存の二枝を追加の成分に数えない。

確認先は本repoの `7a6a99b5d529f2376693e043f58a1d3904f04ae3`（数学版1932）。上記の内部定理の記述と該当証明、外部定理の適用、五つの開閉性と四つの接続点を照合した。内部の全依存・外部as4係数表・全計算の再監査、三対の交叉判定、全Kの連結分割の決定は未実施。

## 結論と適用範囲

有限周期の二次候補について、全二項係数型の有限 Frobenius 双対、各途中商における二次族の幅1正規性、および独立に認証した最終商の Koszul 性と標準 Hilbert 級数があれば、`snr-general-as-recognition` により**任意次元 d で全段の左右正則性・Koszul 性と ambient の左右 AS 正則性**が従う。四次元・二段の場合は、有限146410型 Frobenius 双対と H_C(t)=(1+t)²/(1−t)² を入力する。共通対合、正規化自己同型の事前入力、第二以降の元のambient正規性は不要である。

商の曲線が二次完全交叉で、実際の同型グラフが被約既約成分ごとの埋込み次数を保存するなら、商の全次数 Koszul 性を曲線型ごとに証明し直す必要もない。`uec-koszul-section-algebra` は非被約曲線を含む共通数値類の任意束列を扱う。さらに**非被約な二次完全交叉では成分次数保存は自動**である。被約枝では `rec-balance-square-test` の有限な層計算を使え、三成分を巡回する例は速いminor条件19/20と exact graph を満たしても非Koszulとなる。

具体的な既存適用は、nc-p3 の非量子・対向階数8の等係数純平方窓である。二つの正規化作用を共通化せず、既存の14641型 Frobenius 双対と楕円グラフから認証できる。既存の位置別符号変更による共通対合の表示も、有効な補助証明書として保持する。

四重直線商 S(δ) の八関係空間 Qᵢ に含まれる**全ての六関係候補 Rᵢ⊂Qᵢ では、二次双対の146410型Frobenius条件が、PBW・左右Koszul性を伴う四次元二項係数型AS正則性と同値**である。核の正規性、横断性、δや関係の周期性は入力に要らない。従って任意の両側δ列について、AS持上げが存在する必要十分条件は全δᵢが等しいことであり、全てのAS持上げの最小indexed周期は1である。高い二変数関係階数や一次零因子を持つ層は、この商クラスの未解決残余ではなくなる。

全持上げは通常gradedの逐次Ore拡大にindexed同型となり、外部v0.31の `flclass-complete-indexed-classification` は、**商写像・その核・二変数部分を標識として保持しない全indexed同型類**を六行の非交和で記述する。量子模型、対称三係数族、可換二導分模型、一導分模型の値域階数2・1、および残る中心曲率二類である。一導分模型では曲率軌道を全て決定し、任意indexed同型が位置別スカラーを除いて通常graded同型となる。Jordan積と中心平方曲率は一導分模型に含め、重複を除く。対称族のindexed類A¹⊔4点と、選んだ一周期模型のgraded類A¹⊔6点の区別も保持する。

nc-p3の最新内部定理は、四重直線の幅3認識と非可換非対称枝の全κ_bin分類・四面体型への所属を既に持つ。外部の曲率軌道・indexed剛性・全枝間分離を追加の入力とし、重なる結果は独立な証明として比較する。導分単独の標準形は既知の二次元evolution algebra分類（CLOR14）と同じであり、新規な分類とは扱わない。全分類表のnc-p3本文・成果台帳への組込証明、各成分への所属・交叉の照合は未完である。幅5の外部Frobenius認識を現在の最小既知判定幅とは扱わず、最小幅の最適性も主張しない。

純平方領域は既存の `thm:central-pbw-support-zero-pure-square-surface-all-degree` で既に認証されている。本ノートは一般の商認証と既存領域の証明義務を削減するものであり、nc-p3 の具体的な未決定母数を新たに AS 認証したこと、全対象を被覆したこと、既存の証明・計算資産を不要にしたことは主張しない。

二重二次曲線については、任意束列の双対PBW表示と普遍双対上の正規零化子法の障害を保持する。外部v0.34は、**任意の一定差分dの商S_dへの全通常graded六関係持上げ**を四次までで認識する。E=A!の次元列14641と次数4への全積対合の完全性がAS4性の必要十分条件であり、E₅=0・有限次元性・Koszul性・切断の正規性は入力しない。全差分と全切断平面を動かすA¹×Gr(2,8)上のAS locusは有効局所閉である。非零dの中心像階数2をNakayama作用ν=(A,det A)の全六標準形で排除する。s−κh切断の残る二次元条件は純P₂型と混合型に帰着し、混合f=YW+(d/2)(2XZ+h)はκ≠d²/4で正例となる。d=1の双対Aは次数一中心零なので、斉次化U(sl₂)へのgraded同型には帰着しない。任意indexed・非定常持上げ、全同型分類、既知AS4成分への所属は別の問題であり、内部のribbon鉛筆構成とは双対化の向きが異なる。

## 四つの超平面からの一周期化と七次の例外

[as-decidability v0.38 の固定本文](https://github.com/uedakazushi/as-decidability/blob/1ccdd4e0ba67988498566c46b37008170c92aa25/papers/sections/indexed-hyperplane.tex) の `ihp-cutoff`、`ihp-quotient`、`ihp-incidence`、`ihp-one-line`、`ihp-class` が出典。[大域被覆の設定](../../sections/global_component_coverage.tex) の X, K, U_N の記法を使う。各点は剰余体の代数閉包へ移す。以下の有限線型代数と多項式の支点は標数零の代数閉拡大でも変わらない。

**可構成な範囲 H。** 位置 i の生成空間 Vᵢ で直線 ℓᵢ を選び、双対で Wᵢ=ℓᵢ⊥ と置く。四次の最高形式を W₀⊗W₁⊗W₂⊗W₃ に制限して零、かつ ℓᵢ Vᵢ₊₁ と Vᵢ ℓᵢ₊₁ が各々四次元となる組を持つ点を H とする。境界は双対の中山周期同型で W₄=ν(W₀) とし、選んだ四周期の座標による恒等写像を無条件では使わない。X で幅四までの二次双対の完全対合が既にあるのでこれだけでよい。

1. 最初の ℓ₀∈P(V₀) だけを動かす。v↦(u↦uv mod ℓᵢVᵢ₊₁) の核が一次元ならそれが ℓᵢ₊₁ である。三回反復し、周期境界と全条件を確認する。Rᵢ に非零分解可能テンソルのない開集合では H は相対閉である。
2. K∩H=U₇∩H であり、ここでの全AS点の最小周期は一である。特に周期一像を含む可構成な被覆候補 D について U₇∩H⊂D が分かり、`thm:constructible-cover-finite-certificate` の残りは X∖H 上で調べればよい。標準三次元AS商のある全点を含み、正則商の核の探索にも上の一本からの復元が使える。逆に最小周期が一より大きいAS点はこの種の商を持てない。
3. H 内で内部六次まで通る非AS点の indexed 同型類は A⁵/μ₃ であり、全て一次中心元のある一周期表示を持つ。五係数の式と同型条件は `ihp-five`、`ihp-class`。全点で dim A₇=124 かつ dim Tor₆ᴱ(k,k)₇=4。従って下の四交換子の範囲 D（同節だけの記号）からは外れる。既存の他の七次障害との同型を次数だけで推定しない。

[固定出典の検算コード](https://github.com/uedakazushi/as-decidability/blob/1ccdd4e0ba67988498566c46b37008170c92aa25/code/verify_indexed_hyperplane.py) で五係数の多項式消去、線型部分の微分階数、特定点の有理数計算を実行した。ここでは X と U_N への仮定の対応を論理点検した。H と全終端・各成分との交差や、全対象の被覆までは未確認。担当、課題、STATE、分類本体の証明を変更しない。

## 周期一表示で四本以上の交換子関係を持つ部分

[as-decidability v0.36 の固定本文](https://github.com/uedakazushi/as-decidability/blob/8e44f39f3420f3ac858567163126c5c392fb6467/papers/sections/commutative-ci-recognition.tex) の `ccir-main`、`ccir-defect`、`ccir-effective`、`ccir-hyperplane`、`ccir-four-commutators` が出典である。通常graded四生成元六関係の対称射影が階数二以下なら、二次双対の四次までの14641と全対合の完全性の下で AS iff dim A₄=35。負なら指数増大商があり、dim A₄≥36 である。共通一次因子を持つ二式にも適用できる。標準三生成元AS3商への全射が独立に分かる場合には、一次核の正則正規性も四次対合から回復する。

**四周期表示への適用。** [大域被覆の設定](../../sections/global_component_coverage.tex) `sec:global-component-coverage` の X で、四周期に同一視した生成空間 Vᵢ と六関係 Rᵢ を取る。幾何点上で同型 gᵢ:Vᵢ→V（i=0,…,3）、H∈GL(V)、R⊂V⊗V を動かし、次の入射の像を D とする。

- g₄=H g₀ として (gᵢ⊗gᵢ₊₁)Rᵢ=R を四位置全てに課す。
- (H⊗H)R=R と dim(R∩Λ²V)≥4 を課す。

gᵢ₊₄=H gᵢ と延長すると全位置で同一の R となる。この有限入射の像 D は可構成であり、D 上では K∩D=U₄∩D が成立する。実際、基底変更で全始点の積とbar複体は通常graded模型のものに移る。外部定理により D 内では四次の関係行列の階数221以上だけでよい。特に `thm:constructible-cover-finite-certificate` の候補を検査する際、D 内の残余は U₄ と交わるかだけを確かめればよい。D が既知成分の和に含まれることや、全周期一化の像と一致することは仮定しない。通常graded模型を一度固定してからも、位置別基底変更が対称射影階数を保存するとは限らない。

**検証と障害。** `ccir-negative` を定常化すれば、全始点で14641完全対合を満たすが dim A₄=38 となり、三次までのbar検査を通る。したがって D 全体でも四が最小である。出典の `code/verify_commutative_ci.py` で反例、各枝、一般係数を保った二つの多項式行列を検算した。上記の入射は本研究の表示への適用で、全成分被覆の実行や一般indexedの数値cutoffは含まない。新規性・形式証明・人間の査読は未確認。

## 四直線cycle・一般Clifford中心切断と相対開性

この節の固定出典は [as-decidability v0.35][as35]（`2eb174b56f8ca7f215183735797fbdc8e178419d`）。通常gradedのAS4可構成性はas4の有限atlasから既に証明されている。本入力は、その全分類への依存を減らす構造認識と、全indexed側へ拡張する際の有限性条件を提供する。全indexed可構成性・全成分被覆・数値cutoffを解決したという意味ではない。

| 固定出典のpath・label | 正確な入力と結論 | 本研究で減る証明義務と残余 |
|---|---|---|
| `papers/sections/clifford-flag-recognition.tex`、`cfr-all-lifts-recognition`、`cfr-locally-closed-as-locus` | S□=k[x₁,x₂,x₃,x₄]/(x₁x₂,x₃x₄)へ全射する、四生成元六二次関係の全通常graded候補Aを扱う。E=A!の次数0〜4が14641で全最高対合が完全 iff 標準AS4。AS locusはGr(2,8)の有効局所閉集合 | 指定した可換四直線cycleへの持上げで、正規性・正則性・E₅=0・全次数Koszul性の追加認証を省ける。通常gradedまたは選択済みの周期1模型への適用であり、任意indexedの束列や全同型分類には広げない |
| 同節 `cfr-ci-central-intersection-recognition` と `papers/sections/ribbon-central-cut.tex`、`rcc-clifford-central-line` | 任意の可換正則二次列(q₀,q₁)の商SについてD=S!、F⊂D₂ dim2。四次14641Frobeniusに加え、Fが標準二次中心〈h,s〉と非零に交わればE=D/(F)はKoszulでE!はAS4。Clifford二次形式のrankは1〜4を許す | 指定中心方向を一つ切る層で、第二切断のnormal/regular性を仮定せず回復できる。一般pencilの中心像rank2層では上の四次元数条件も使う。曲線の退化型別の証明を追加する必要はない |
| `papers/sections/strong-noetherian-openness.tex`、`thm:sno-koszul-open`、`cor:sno-local-neighbourhoods` | 有限型基底上の有限局所自由な二次族Eで、相対双対A=E!が基底上strongly right NoetherianならKoszul locusは開・一様有限bar cutoffあり。全Koszul点の実際のZariski開近傍でこの性質を示せば足りる | 先に全次数flatを仮定せず有限層別化で回収する。普通のfiberのNoether性や局所環上のNoether性から開近傍を仮定しない。主担当の全候補空間への適用は追加条件付き |
| `papers/sections/koszul-homology-openness.tex`、`kho-curve-openness`、`kho-curve-coherent-criterion` | 次元≤1の基底では通常のrelative right Noether性で十分。さらにcoherent性と各既約成分のtorsionイデアルの有限生成へ弱められる。有限頂点へ折り畳んだ周期的Z代数にも同じ証明が適用される | 成分接続用の一曲線族を係数込みでNoetherと証明すれば、Koszul開性・有限cutoffを得られる。全curve上での開性から周囲の全空間の開性を結論しない |

**中心切断と正規列を区別する。** D□=k⟨a,b,c,d⟩/(a²,b²,c²,d²,ac+ca,ad+da,bc+cb,bd+db) は、中心k[h,s]上自由rank16の素なClifford模型である。h=ab+ba,s=cd+dcの像がE₂で独立なら、四次Frobenius条件はF=〈ba+qab,dc+rcd〉（q,r≠0,1）を強制する。二切断はregular normalだが、例えばq=r=2ではF∩Z(D□)₂=0となる。ribbonの「中心像がrank≤1」という制限を他のClifford pencilへ外挿せず、normal flagを回復する認識を使う。量子外積代数そのものを新しいAS族として扱わない。

**相対有限性の残余を一点の問題と取り違えない。** `kho-koszul-stalk-flat` によりKoszul点では相対双対の全次数がその局所環上自由である。`lem:sno-stalk-noetherian` はfiberのNoether性から相対stalkのNoether性も回収する。ただし全次数に共通する一つのZariski開近傍の存在は別である。既存四周期族の `kho-relative-strand-obstruction` は、相対四次Koszul strandが完全でも、A₄=D³⁵⊕D/(t−t*)のTor₁から特殊fiberのH₂が生じる例を与える。全相対homology有限生成の反例や通常graded一頂点の反例としては使わない。

**確認状態。** 上記の証明本文と仮定対応をas-decidability側でroot・独立担当が点検した。`code/verify_clifford_flag_recognition.py` は独立語還元で三trace場合の全48式、例外値を保持するLaurent消去、rank小行列式、20重なり、最高対合、一般Cliffordノルムを検算しPASS。原稿v0.35はLuaLaTeXで384頁に組版済みで、有限計算・数学的証明・形式証明・新規性を区別する。形式証明と新規性確定は未実施。nc-p3本体への組込証明、既知成分所属、任意indexedへの拡張は本外部入力だけで完了としていない。

## 出典と確認状態

### as-decidability 側

四重直線と逐次正規認識の固定出典は [as-decidability v0.31][as31]、ribbonの双対と障害は [as-decidability v0.32][as32]、全一定差分の通常graded持上げの四次認識は [as-decidability v0.34][as34]、四交換子の入力は上のv0.36、Clifford切断と相対Noether性は上記 [as-decidability v0.35][as35] である。以下に各固定出典の相対 path と定理ラベルを記す。一般定理の証明、外部文献の照合、再現コードは同 repo を正本とする。

| 正本の path | ラベル | 用いる内容 |
|---|---|---|
| `papers/sections/sequential-normal-recognition.tex` | `snr-general-as-recognition`、`snr-dual-hilbert-lifting`、`snr-dual-normal-cut`、`snr-hilbert-normal-regular`、`snr-final-quotient-period` | 任意次元の逐次正規認識。三次元数から幅1単射性を回復し、双対の逆順正規列と全 Hilbert 等式から全段のKoszul性・正則性、ambientのAS性を得る。最終商は最終段の正規化により二移動周期を持つ。 |
| 同上 | `snr-sequential-recognition`、`snr-normal-depth-two`、`snr-jordan-example`、`snr-general-regularity-depth` | 深さ二を経由する四次元の独立証明、商で初めて正規になるJordan例。最後の命題は双対の次数四以下だけを仮定する弱い入力の結果であり、それ単独では一般dのAS性を結論しない。 |
| `papers/sections/elliptic-normal-recognition.tex` | `enr-automatic-low-injections`、`enr-two-normal-criterion` | 共通対合を持つ有効な特例。保持する純平方の符号変換もこの特例に接続する。 |
| `papers/sections/uniform-elliptic-certificates.tex` | `uec-koszul-section-algebra`、`uec-evaluation-recursion` | 種数一 Gorenstein 曲線上の共通数値類の任意束列。非被約も含み、二次・左右 Koszul 性と全最小線型分解を与える。 |
| `papers/sections/reduced-elliptic-certificates.tex` | `rec-koszul-section-algebra`、`rec-balance-square-test`、`rec-support-incidence` | 被約の場合の評価核 filtration による別証明と、全二次完全交叉での成分次数保存の有限判定。 |
| `papers/sections/geometric-incidence.tex` | `gic-effective-incidence`、`gic-effective-coverage`、`gic-unbalanced-exact-graph` | 有限群・コサイクルの有限リスト、任意の二次完全交叉、全同型グラフと次数保存を持つ証拠空間、その有効可構成像。次数保存を外した非Koszul反例も記す。 |
| `papers/sections/unbalanced-graph-obstructions.tex` | `ugo-nonreduced-automatic-balance`、`ugo-exact-fast-graph`、`ugo-non-koszul-cycle`、`ugo-first-obstruction` | 非被約枝での成分次数保存の自動性。被約三成分の exact graph・速い19/20条件を通過する明示的な非Koszul障害。 |
| `papers/sections/fourfold-normal-lifts.tex` | `fnl-transverse-rigidity`、`fnl-transverse-lift-locus`、`fnl-nontransverse-example` | 固定平方空間に横断する全六関係持上げの三次剛性と、AS存在域が対角であること。非横断AS例により chart の範囲を明示する。 |
| 同上 | `fnl-shift-two-locus`、`fnl-pencil-preserving-obstruction`、`fnl-sequential-period-obstruction` | 四重直線商の二周期 locus。ambient の正規化を降ろすには pencil 保存を要するが、逐次正規正則列では最終段の別の正規化から同じ二平面条件が従う。 |
| `papers/sections/fourfold-dual-normal-obstruction.tex` | `fdno-binary-normal-family`、`fdno-two-normal-images`、`fdno-normal-lift-binary-rank` | 双対の二変数量子平面への射影。有限双対と逆順の双対正規二切断から全位置で dim(Rᵢ∩Tᵢ)=1 を得る。元の代数の整域性・Noether性や周期性は使わない。 |
| 同上 | `fdno-complete-normal-lift-locus`、`fdno-finite-recognition-locus` | 任意の両側δ列に対する全逐次正規正則AS持上げの存在判定と、四周期の有限Frobenius・幅1逐次正規認識入力の存在域。いずれもδ一定が必要十分。 |
| `papers/sections/fourfold-binary-rigidity.tex` | `fbr-rank-five-rigidity`、`fbr-rank-five-lift-locus`、`fbr-alternating-as-family` | 純二変数関係が一本の全層の三次剛性と、全逐次正規正則持上げへの適用。対称rank2では交代する交換子補正が残り得るが、商のδは一定となる。 |
| `papers/sections/fourfold-dual-frobenius.tex` | `fdf-frobenius-binary-rank`、`fdf-binary-nondegenerate` | 正規性を仮定せず、有限146410型Frobenius双対だけから全位置の dim(Rᵢ∩Tᵢ)=1 と、その二変数関係の非退化性を得る。周期性や一般AS代数の整域性を使わない。 |
| `papers/sections/fourfold-frobenius-pbw.tex` | `ffp-triangular-pbw`、`ffp-finite-frobenius-as`、`ffp-composable-domain`、`ffp-complete-lift-locus`、`ffp-effective-finite-test` | 四つの三次重なりによるPBW・Koszul認識。全六関係候補の有限Frobenius条件とAS性の同値、非零合成可能積の非消滅、全AS持上げの存在域δ一定、固定有限周期の有効な幅5判定。 |
| `papers/sections/fourfold-lift-isomorphisms.tex` | `fli-one-period-model`、`fli-all-fourfold-lifts-one-period`、`fli-indexed-classification`、`fli-graded-classification`、`fli-marked-isomorphisms` | 全AS持上げの一周期化。明示族 A(d,η) の同型類集合 P¹⊔{*}、商の核を標識する同型と商写像を恒等で保つ同型の区別。全持上げの母数分類とはしない。 |
| `papers/sections/fourfold-nonsymmetric-forms.tex` | `fns-noncommutative-collapse`、`fns-six-parameter-chart`、`fns-quantum-indexed-isomorphisms`、`fns-jordan-indexed-isomorphisms` | 非可換・非対称枝ではδ=0。六母数の固定表示、量子/Jordan積への内導分消去、全indexed同型と自己同型を記述する。nc-p3の既存κ_bin分類と重なる部分は独立証明として扱う。 |
| `papers/sections/fourfold-symmetric-classification.tex` | `fsc-all-parameters-as`、`fsc-normal-pairs`、`fsc-indexed-isomorphisms`、`fsc-indexed-classes`、`fsc-graded-classes` | 対称枝の三係数族を全母数で認証し、局所正規対から任意indexed同型を制御する。indexed同型類はA¹⊔4点、選んだ一周期模型のgraded同型類はA¹⊔6点。 |
| `papers/sections/fourfold-commutative-forms.tex` | `fcf-commuting-rank`、`fcf-complete-presentations`、`fcf-rank-zero-isomorphism`、`fcf-rank-two-isomorphism`、`fcf-all-iterated-ore`、`fcf-cubic-as-recognition`、`fcf-locally-closed-as-locus` | 可換二変数部分の可換導分対を階数0・1・2へ整理し、全持上げの逐次Ore表示を得る。階数0の三類と階数2のκ²分類を与え、三次認識・局所閉性を全Ore表示経由で独立に証明する。階数1と枝間の同型は次の三節で完成する。 |
| `papers/sections/fourfold-rank-one-normal-forms.tex` | `fcr1-flag-isomorphisms`、`fcr1-image-two-forms`、`fcr1-image-one-forms`、`fcr1-intrinsic-flag`、`fcr1-unmarked-graded`、`fcr1-unmarked-indexed`、`fcr1-explicit-overlaps` | 一導分模型の曲率を含む全標準形。値域階数2の三型と階数1の四型を与え、標識を忘れたgraded・indexed分類でも追加の同一視がないことを証明する。導分単独の分類はCLOR14と一致する。 |
| `papers/sections/fourfold-rank-one-isomorphisms.tex` | `fri-commuting-hyperplane-pairs`、`fri-radial-rigidity`、`fri-alternative-ore-base`、`fri-indexed-graded-rigidity`、`fri-effective-isomorphism-test` | 可換導分対の階数0・1を同時に扱い、任意indexed同型が位置別スカラーを除いて通常graded同型となることを証明する。可換三次元部分の保存を仮定せず、Euler補正と別のOre基底の例外を処理する。18等式と可逆性条件による有限同型判定も与える。 |
| `papers/sections/fourfold-lift-classification.tex` | `flclass-normal-pair-ratio`、`flclass-differential-normal-pairs`、`flclass-other-normal-pairs`、`flclass-branch-separation`、`flclass-central-overlap`、`flclass-complete-indexed-classification`、`flclass-effective-classification`、`flclass-scope` | 局所正規対の作用比の射影共役類による枝分離、Jordan・中心平方曲率の重複除去、全持上げの六行の非交分類。固定有限周期の有効係数入力にはAS認識から同型判定までの有限手順を与える。モジュライのスキーム構造・全AS4被覆は結論しない。 |
| `code/verify_fourfold_rank_one_normal_forms.py`、`code/verify_fourfold_rank_one_isomorphisms.py` | 一導分標準形・indexed剛性の厳密再現コード | 導分の対角・三角作用、曲率軌道、対称化、隣接可換超平面、Euler補正の障害、位置差分、別のOre基底と有限同型式を検算する。全同型の尽性と枝分離は本文の数学的証明による。 |
| `code/classify_fourfold_one_derivation.py` | 有理七係数入力の分類器 | 平方表示の導分四係数と曲率三係数から、複素数体上のindexed同型類の正規キーを出力する。導分が零の中心曲率も扱う。有理数体上の同型判定や任意のAS4表示の認識器とは区別する。 |
| `code/verify_fourfold_nonsymmetric_forms.py`、`code/verify_fourfold_symmetric_classification.py`、`code/verify_fourfold_commutative_forms.py` | 全表示・同型式の厳密再現コード | 内的導分・二次中心・曲率とshear符号、対称族の双対・同型変換、可換導分の係数式と階数2同型を確認する。任意同型の尽性と全次数AS性は本文の証明による。 |
| `code/verify_balanced_curve_certificates.py` | 具体模型の厳密再現コード | 非被約入力のグラフ、非定常係数の二次重なり、次数を交換する exact graph と二次双対の有限次数計算。一般切断定理や一般消去算法の実装とは区別する。 |
| `code/verify_sequential_normal_recognition.py`、`code/verify_unbalanced_cycle_obstructions.py`、`code/verify_fourfold_normal_lifts.py` | 各具体例の厳密再現コード | Jordan例の普遍恒等式・全対合と有理数上の混合核、三成分例の全minorと最初のKoszul障害、四重直線商の周期条件と横断 chart の普遍三次恒等式。定理の全次数の証明と有限計算を区別する。 |
| `code/verify_fourfold_dual_normal_obstruction.py`、`code/verify_fourfold_binary_rigidity.py` | 四重直線の射影・剛性・交代AS族の厳密再現コード | 双対射影と符号変換、重根を含む正規商の例、階数公式、交代族の重なりと双対対合を検算する。全位置の零の伝播・全次数の存在判定は数学的証明による。 |
| `code/verify_fourfold_dual_frobenius.py`、`code/verify_fourfold_frobenius_pbw.py`、`code/verify_fourfold_lift_isomorphisms.py` | 有限認識・一周期化・同型式の厳密再現コード | 独立な位置別δによる双対の重なり、η=WZの正規性と混合対合、普遍四重なりと三次の20正規語、一周期化・内導分除去・同型の母数変換式を検算する。任意indexed列の全証明・同型の尽くし上げとは区別する。 |

ribbonに関する次の三行は固定出典v0.32を用いる。

| 正本の path | ラベル | 用いる内容 |
|---|---|---|
| `papers/sections/ribbon-dual-presentation.tex` | `rdp-split-ribbon`、`rdp-section-presentation`、`rdp-dual-pbw`、`rdp-moving-casimir`、`rdp-stationary-central-module`、`rdp-canonical-lift`、`rdp-canonical-cubic` | 任意束列の八関係と双対の普遍PBW表示、定常時の中心自由加群、指定六関係の三次元数20/16による必要十分認識。分裂とPicard群は既知幾何、非零一定差分の標準模型は既知のhomogenized U(sl₂)である。 |
| `papers/sections/ribbon-dual-obstruction.tex` | `rdo-central-pbw`、`rdo-prime-normal-obstruction`、`rdo-exact-center`、`rdo-normal-linear-pairs`、`rdo-square-zero-products`、`rdo-annihilator-not-ideal` | 定常双対の素性・全中心・正規冪零元の不在、差分零のindexed正規一次対の尽性、非両側零化子の具体例。二切断後の有限Frobenius商や任意の位置依存高次正規族は排除しない。 |
| `code/verify_ribbon_dual_presentation.py`、`code/verify_ribbon_dual_obstruction.py` | 普遍恒等式の厳密再現コード | Čech切断の二積・直交性、十二重なり、標準持上げの四三次障害、有限双対の対合、定常Clifford行列表現と零化子の例を有理多項式係数で検算する。素性・全中心・正規対の尽性は本文の証明による。 |

全定常ribbonの次の入力は固定出典v0.34を用いる。差分零の証明も同じ出典に保持する。

| 正本の path | ラベル | 用いる内容 |
|---|---|---|
| `papers/sections/ribbon-central-cut.tex` | `rcc-center-zero`、`rcc-complete-h-cut`、`rcc-clifford-central-line`、`rcc-central-line-recognition` | 全定常dのh切断条件du=0、u∧v=0。d=0で中心像階数≤1なら、四次までの14641と全対合から中心正則元・第二正則正規元、全Hilbert級数とKoszul性を回復する。 |
| `papers/sections/ribbon-frobenius-center.tex` | `rfc-center-rank-bound`、`rfc-orthogonal-normal-forms`、`rfc-all-graded-lifts-recognition`、`rfc-degenerate-pairing-example`、`rfc-locally-closed-as-locus` | Nakayama標準形の全12場合から中心像階数2を排除し、S₀への全通常graded六関係持上げの幅4認識と有効局所閉性を得る。次元14641だけでは不十分な例を含む。 |
| `code/verify_ribbon_central_cut.py`、`code/verify_ribbon_frobenius_center.py` | 普遍係数の厳密検算 | h切断の20重なりと正規性欠陥、Cliffordノルム、全12 twisted traceと一様非零minor、例外W⁴矛盾を検算する。幾何学的・全次数の論証は本文に置く。 |
| `code/recognize_commutative_ribbon_lift.py` | 有理二切断と一定差分の必要十分判定器 | `--difference d`（既定値0）と独立な8係数cut二本から次数0–4・全最高次数対合をQQ上で計算し、複素数体上の標準AS4性をAS/nonASとして出力する。入力不正と非ASを区別し、五次は計算しない。 |
| `papers/sections/ribbon-nonzero-center.tex` | `rnc-center-rank-bound`、`rnc-nakayama-lift` | 非零一定dの四次Frobenius条件から、平方の欠陥でNakayama作用を持ち上げ、全六trace標準形で中心像階数2を排除する。 |
| `papers/sections/ribbon-nonzero-cut.tex` | `rnc-central-line-recognition`、`rnc-all-stationary-lifts-recognition`、`rnc-locally-closed-as-locus`、`rnc-mixed-positive-family` | 全中心線と全第二切断を認識し、全一定差分の四次必要十分判定と有効局所閉性を得る。混合正例・退化値を含む。 |
| `code/verify_ribbon_nonzero_center.py`、`code/verify_ribbon_nonzero_cut.py` | 普遍係数の厳密検算 | 六trace標準形、三次rank条件の全chart、ノルム零の排除・正例の最高次数対合を検算する。網羅性と全次数Koszul性は本文の証明を用いる。 |

外部入力は D. Hernández Ruipérez, A. C. López Martín, D. Sánchez Gómez, C. Tejero Prieto, *Moduli Spaces of Semistable Sheaves on Singular Genus One Curves*, IMRN 2009, no. 23, 4428–4462, [arXiv:0806.2034v2](https://arxiv.org/abs/0806.2034v2), [DOI:10.1093/imrn/rnp094](https://doi.org/10.1093/imrn/rnp094)（HRLST09）の Proposition 1.13 と Theorem 1.20 である。対角イデアルによる Fourier–Mukai 変換の WIT 条件と Simpson 半安定性保存を用いる。任意束列の切断代数の Koszul 性はこの既知定理から導く系であり、HRLST09 自体の定理文とは区別する。一次資料の適用仮定の確認先は as-decidability の `research/LITERATURE.md` と上記一般切断節であり、この系および具体反例の新規性は未確認である。

逐次認識の左右深さには、K. Ajitabh, S. P. Smith, J. J. Zhang, *Injective resolutions of some regular rings*, J. Pure Appl. Algebra 140 (1999), 1–21, [原著PDF](https://sites.math.washington.edu/~smith/Research/ASZ2.pdf), Lemmas 1.1–1.2 のRees変環原理を用いる。出典の `snr-normal-depth-two` は必要な片側捩りを明記し、Noether性を使わない形で直接証明している。

一導分模型の導分部分は J. M. Casas, M. Ladra, B. A. Omirov, U. A. Rozikov, *On Evolution Algebras*, Algebra Colloquium 21 (2014), 331–342, [DOI:10.1142/S1005386714000285](https://doi.org/10.1142/S1005386714000285)（CLOR14）, Theorem 4.1 の二次元evolution algebra分類と双対である。[出版本文](https://www.math.uci.edu/~brusso/Onevolutionalgebras.pdf)の型E₆は零の母数も含み、非零母数間の同型条件だけを別記する。導分の再分類と、追加の曲率軌道・非可換代数の全同型との比較を区別する。

S. J. Sierra, *G-algebras, Twistings, and Equivalences of Graded Categories*, Algebras and Representation Theory 14 (2011), 377–390, [DOI:10.1007/s10468-009-9193-y](https://doi.org/10.1007/s10468-009-9193-y), Theorem 1.2 / Corollary 4.4 は、通常graded代数のZhang twistと対応するZ-代数のindexed同型を結び付ける。この一般論だけでは通常graded同型への剛性は従わず、`fri-indexed-graded-rigidity` は平方値域条件でEuler補正を排除する。本族の曲率分類・剛性・全枝統合の新規性は、既存のOre分類との網羅的照合を要する。

### nc-p3 側

今回確認した受入れ前mainは `e54301bc2e9a5ed5049f5cb33cb2050f7b16cb9d`（数学版1932）。AGENTS・現行研究方針・実行状態と外部入力二文書を確認した。四重直線の内部三定理は、本文・直接証明を確認済みの `1681f35995d5d6b9c506080816a6731b89d7a8d4` から保持されている。内部の幅3認識、全一周期性・既知十七成分被覆、非可換非対称枝のκ_bin分類・四面体型への肯定的所属を維持する。外部v0.31の全indexed分類は追加の入力であり、内部本文・成果台帳への組込証明を完了したとはしない。ribbonの内部 `thm:conic-ribbon-as` の本文・直接証明も読み、既知の分裂・Picard群・交互二束のKoszul認証・鉛筆構成との重複を区別した。分類主担当のL4・W/B・曲線状有限AS研究、そのSTATE・課題・計算には介入しない。

| 正本 | 照合したラベル・役割 |
|---|---|
| [central_pbw_components.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/central_pbw_components.tex) | `thm:central-pbw-support-zero-pure-square-surface-frobenius`、`prop:central-pbw-support-zero-pure-square-normal-quadrics`、`prop:central-pbw-support-zero-pure-square-exception-quotient`、`thm:central-pbw-support-zero-pure-square-exception-all-degree`、`thm:central-pbw-support-zero-pure-square-surface-all-degree`、`lem:central-pbw-support-zero-pure-square-intrinsic-elliptic` |
| [cut_serre_criterion.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/cut_serre_criterion.tex) | `thm:cut-serre`、`cor:two-window-extension` |
| [complete_arrow_return_test.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/complete_arrow_return_test.tex) | `thm:two-full-arrow-cones-all-windows`、`prop:joint-full-cones-normal-flag` |
| [elliptic_reversible_pencil.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/elliptic_reversible_pencil.tex) | `thm:elliptic-pencil-all-as`、`thm:elliptic-pencil-integral-boundary`、`prop:elliptic-pencil-polygons`、`cor:elliptic-polygon-degree-balance` |
| [additive_pencil_boundary.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/additive_pencil_boundary.tex) | `thm:additive-degree-balance`、`cor:reduced-quartic-conductor` |
| [global_component_coverage.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/global_component_coverage.tex) | `thm:constructible-cover-finite-certificate`、`prop:bar-minor-cover-certificate` |
| [global_component_coverage.tex（四重直線の内部正本）](https://github.com/uedakazushi/nc-p3/blob/1681f35995d5d6b9c506080816a6731b89d7a8d4/sections/global_component_coverage.tex) | `thm:fourfold-line-cubic-recognition`、`thm:fourfold-line-all-as-lifts-period-one`、`thm:fourfold-nonsymmetric-quantum-stratum`。三次までの必要十分認識、全一周期性・固定graded分類による既知十七成分被覆、κ_bin=ab/g²による非可換非対称枝の分類・四面体型への所属。Jordanの可換二変数表示との重複例も含む。 |
| [ribbon_and_graph_recognition.tex](https://github.com/uedakazushi/nc-p3/blob/9d0c3a58092f11f13641efa5d7ac1c0718b1fc42/sections/ribbon_and_graph_recognition.tex) | `thm:conic-ribbon-as`。種数一ribbonの分裂とPicard群、交互二束の切断環のKoszul性、基点自由鉛筆による反転二窓のAS構成・同型を扱う内部結果。外部の双対表示や特定の持上げの認識と同一視しない。 |

確認済みの数学的入力は、定理本文・直接証明の該当箇所と一般認識への仮定対応である。保持する純平方の符号変換、共通数値類から評価核の帰納が閉じること、次数保存の平方判定、下記反例の支持部分空間による論証を点検した。nc-p3 の全係数計算・全依存証明の再監査や形式証明は行っていない。

## 幅1の逐次正規性だけを入力にする

二次族 q₀,q₁ と B=A/(q₀)、C=B/(q̄₁) を取り、四周期foldの次数一部分について

$$
q_0A_1=A_1q_0,\qquad \bar q_1B_1=B_1\bar q_1
$$

を課す。始点ごとの二つの乗法行列と連結行列の階数を比較すれば、この入力は有限に検査できる。第二式は第一の商で計算する。正規化自己同型の行列、共通性、有限位数を先に構成する必要はない。

有限146410型 Frobenius 双対と、独立に認証した C の Koszul 性および H_C(t)=(1+t)²/(1−t)² を合わせると、下記 `snr-general-as-recognition` の d=4,c=2 が適用できる。幅1の単射性は A₂=10、A₃=20 と C₂=8、C₃=12 から自動的に従い、次数四の混合核計算を入口にする必要もない。旧 `snr-sequential-recognition` は、A₄≥35 と C₄=16、混合核の比較から全正則性と深さ二を回復する独立な証明として保持する。

この条件が実際に許容データを拡げる例は、Jordan平面と k[z,w] の積

$$
A_\lambda=k\langle x,y,z,w\rangle/(yx-xy-\lambda x^2,\ [z,x],[z,y],[w,x],[w,y],[w,z])
$$

における q₀=x²、q₁=y² である。q₀ の正規化は σ₀(y)=y+2λx、他の三生成元は固定で、λ≠0 では無限位数である。B=k[x,y,z,w]/(x²) では q̄₁ が中心となり、C=k[x,y,z,w]/(x²,y²) は四重直線の認証済みKoszul商である。指定pencil αx²+βy² では λβ≠0 の元はambientで正規でなく、σ₀(y²)=y²+4λxy+6λ²x² はpencilの外に出る。したがって第二の元のambient正規性もpencil保存も不要である。別のpencilを選ぶ旧証明書を排除したわけではなく、旧認証像全体の真包含を示す例とはしない。

四次元では最初の正則二次族から A≅A(2) が従うため、最小周期4の対象はこの認識経路では覆えない。最終商 C にも最終段の正規化から C≅C(2) が従うが、その作用を最初の q₀ の正規化と同一視する必要はない。二次族の存在を全AS対象へ追加仮定するのではなく、その証明書を実際に持つ部分を認証する。

## 任意次元の認識と双対の逆順正規列

`snr-general-as-recognition` の正確な入力は、d≥1、1≤c≤d、指定された共通の有限周期 p と、次の三項である。

1. E=A! の全始点で dim Eᵢ,ᵢ₊ₙ=binom(d,n)（0≤n≤d）、Eᵢ,ᵢ₊d₊₁=0、最高次数への全積対合が完全であること。単に低次数が二項係数に一致するという条件ではない。
2. B⁽ʲ⁾=A/(q₀,…,qⱼ₋₁) において qⱼ の像が幅1正規性 qⱼB⁽ʲ⁾₁=B⁽ʲ⁾₁qⱼ を持つこと。第二以降の式は必ずその途中商で計算する。
3. C=B⁽ᶜ⁾ が独立にKoszulと認証され、全行で H_C(t)=(1−t²)^c/(1−t)^d を持つこと。

この入力から、全ての B⁽ʲ⁾ とその二次双対がKoszulとなり、各 qⱼ はその途中商で左右正則となる。全行の級数は H_B⁽ʲ⁾(t)=(1−t²)^j/(1−t)^d、ambient A は大域次元 d の左右AS正則代数である。c≥d−2 という制限はない。周期には A≅A(gcd(d,2)) という制約が生じるので、d=4では前節の二移動制約が残る。

証明の入口は三次までである。aₙ=binom(d+n−1,n) と置くと、双対の次数二・三から A₂=a₂、A₃=a₃ が従う。C₂=a₂−c と C₃=a₃−cd により、全 qⱼ の二次独立性と、各始点での写像

$$
A_{i+2,i+3}^{\oplus c}\longrightarrow(q_0,\ldots,q_{c-1})_{i,i+3},
\qquad (b_j)_j\longmapsto\sum_jq_{j,i}b_j
$$

が同型であることを得る。これを先頭 j 個の座標へ制限すれば、各途中商における qⱼ の幅1左右単射性が従う。正規化写像はこの時点で矢空間の線型同型として定まり、自己同型の事前入力は要らない。

双対化すると E⁽ʲ⁾=(B⁽ʲ⁾)! に対し E⁽ʲ⁾=E⁽ʲ⁺¹⁾/(θⱼ) となり、C! から A! へ逆順の二次正規列ができる（`snr-dual-normal-cut`）。CのKoszul性から全行の H_C!(t)=(1+t)^d/(1−t²)^c が分かり、周期内の全行を足した級数には

$$
\mathsf H_{A^!}(t)=(1-t^2)^c\mathsf H_{C^!}(t)
$$

が成立する。各正規商のHilbert式に現れる零化子が非零なら、その最小非零次数で右辺に正の余剰係数が生じる。この全級数等式はそれを許さないので、双対の全正規列が左右正則になる（`snr-hilbert-normal-regular`）。C!から正則二次商へのKoszul降下を繰り返し、全双対と全 B⁽ʲ⁾ のKoszul性を得る。最後に各行のHilbert式から元の qⱼ の全次数零化子も消える。

この証明は「最終商がKoszulなら二次正規拡大もKoszul」という一般には誤った逆向き推論を使わない。全二項係数双対のHilbert等式が必要な追加入力である。旧 `snr-general-regularity-depth` は双対の次数四以下だけを用いて正則性・級数・深さを得る別の弱入力命題であり、それ単独で一般dのAS性を結論するものではない。双対化・正則二次商へのKoszul降下の既知原理と、この有限周期での組合せの新規性は区別し、原典照合は出典側に置く。

## 共通数値類の一般切断定理が担う証明義務

標数零の代数閉体上で、純一次元の射影 Gorenstein スキーム E と次数四の豊富な直線束 H を取り、

$$
H^0(E,\mathcal O_E)=H^1(E,\mathcal O_E)=k,
\qquad \omega_E\simeq\mathcal O_E
$$

を仮定する。全被約既約成分 Z と全整数 i について

$$
\deg(L_i|_Z)=\deg(H|_Z)
$$

を満たす任意の直線束列を用いる。この条件は各束の総次数が四であることより強い。束列が交互・周期的であることや、一つの自己同型から得られることは不要である。

`uec-koszul-section-algebra` は切断代数 S(E,L) の次数一生成・二次性・左右 Koszul 性を証明し、

$$
H_S(z)=\frac{(1+z)^2}{(1-z)^2},
\qquad \beta_0=1,\quad\beta_n=4n\ (n\ge1)
$$

を与える。評価核 Mₙ の階数と Euler 標数は (2n+1,−4n)。次の評価束 Mₙ⊗Lᵢ₊ₙ は H に関して Simpson 半安定で、傾き (n+1)/(2n+1)>1/2 を持つ。HRLST09 の閾値 1/4 を超えるため評価は全射、H¹ は零で、次の核も半安定になる。正長 tail を掛けた核の H¹ 消滅を全 n で得て、実際の加群の最小線型分解を接続する。有限次数の Hilbert 数だけを全次数へ外挿する証明ではない。

任意の (2,2) 完全交叉 E⊂P³ は、被約性によらず随伴公式と構造層の Koszul 列から上の曲線条件を満たし、H=O_E(1) の次数は四である。従って、商の曲線型を node、cusp、tacnode、複数成分、ribbon、さらに他の非被約型へ分けて、それぞれに全 syzygy の消滅を証明する義務は、この一般定理へ置き換えられる。曲線・グラフの実際の定義式は依然として必要である。成分次数保存は非被約枝では次の補題により自動で、被約枝では別に認証する。

## 成分次数保存：非被約での自動性と被約での有限検査

`ugo-nonreduced-automatic-balance` によれば、純一次元の非被約 Cohen–Macaulay 曲線上では、次数四の任意の二つの豊富な直線束は全被約既約成分で同じ次数を持つ。generic multiplicity を m_Z、制限次数を d_Z とすると、豊富性から d_Z は正整数で、∑m_Zd_Z=4 である。非被約性と Cohen–Macaulay 性から少なくとも一つの m_Z≥2 があり、可能な重複度列 (2)、(4)、(2,1)、(3,1)、(2,2)、(2,1,1) のそれぞれについて正整数解の次数列は一意である。

従って、**非被約二次完全交叉の同型グラフについては成分次数保存の層計算を省ける**。これはグラフのスキーム論的な認証まで省けるという意味ではない。被約曲線への一般化は成り立たず、下記の三成分例が障害となる。

八双線型関係の零スキームが τ:E→E′ の同型グラフ Γ であることを、被約化に置き換えず元のスキームについて認証する。その上で F=Γ_red、B=O(−2,2)|_F と置くと、`rec-balance-square-test` は

$$
\deg(\tau^*\mathcal O_{E'}(1)|_Z)
 =\deg(\mathcal O_E(1)|_Z)\quad(\text{全被約既約成分 }Z)
$$

が、次の有限条件と同値であることを与える。

$$
H^0(F,B)=0
\quad\text{または}\quad
H^0(F,B)\otimes\mathcal O_F\longrightarrow B
\text{ が全射}.
$$

非被約の場合の総次数は generic multiplicity m_Z による重み付き次数である。K=O(−1,1)|_Γ について ∑m_Z deg(K|_Z)=0 となるのは、両超平面束の次数がともに四だからであり、K|_F の重みなし総次数零は仮定しない。

この一般的な検査には被約台を表す有限 incidence を使える。非被約枝では上の自動性で省略できるが、既存の被約台の認証法自体も有効である。非被約な四次完全交叉の被約台は次数三以下で、相異なる直線と滑らかな二次曲線の有限型の候補で尽くされる。候補 F の根基イデアルを成分のイデアルの交叉で作り、四標準 affine chart で I_E⊂I_F と I_F⁴⊂I_E を課すと、F=E_red を正確に認識できる。指数四は generic Artin length≤4 と O_E の純性から従う。被約枝は Jacobian の特異部分が射影次元零以下である条件で認識する。有限層上のコホモロジーと評価写像を計算して補助変数を消去するため、成分を全 fiber であらかじめ標識する必要はない。

被約化はこの次数検査に限って用いる。グラフの認識を被約台上だけで済ませることや、全族を一度だけ被約化して各 fiber の被約化と同一視することは認証にならない。被約台の候補の交叉イデアルも、各 fiber で正しくなる comprehensive Gröbner 分割を用いる。

## 速いminor条件を含む exact graph だけでは足りない

### 三成分を巡回する例：19/20条件を通過する

三本の P¹ を環状に貼った曲線 C 上で、多重次数 (2,1,1) の束 L を取り、三成分を巡回する自己同型 τ に沿って Lᵢ=(τⁱ)*L とする。`ugo-cycle-section-ring` の基底 (a,b,c,x) では、二積の核は

```text
ax, cc−ab, ca−bx, cx−bb, xc−aa, xa−bc, xb, xx
```

であり、埋込み像は E=V(ab−x²,cx)⊂P³、すなわち二次曲線と二直線からなる三角形である。`ugo-exact-fast-graph` は、八関係の全双線型零スキームがτの同型グラフであり、**両射影で三次minorの線型包が20次元、四次minorの線型包がCIイデアルの四次部分の19次元**であることを証明する。したがって速いminor条件の追加も次数保存の代わりにならない。

切断環 S は次数一で生成され、dim Sₙ=4n (n>0) を持つが、`ugo-non-koszul-cycle` は右Koszul複体の H₃,₅ に明示的な非零類を与える。二次核から作る K₃ の元を

```text
κ=abc−axa−bxb+cab−ccc,  u=axx,  v=bxx−cax
```

とすれば、κ⊗ab+u⊗cb+v⊗ac がcycleとなる。abcのテンソル係数と、S₂のab,ccに値1を取る汎函数の積は、このcycleに値1を取り、全境界を消す。従って非Koszul性は有限次元表の推測ではなく、非境界cycleで証明されている。

有理数上の独立な全関係挿入計算では、二次提示 T と S は次数五以下で一致し、Tの次数0〜5は (1,4,8,12,16,20)、双対は (1,4,8,12,16,21) となる。右Koszul複体は内部次数四以下で完全で、最初の障害は H₃,₅≅k である（`ugo-first-obstruction`）。T→S の全次数での同型は仮定していない。貼合せと成分内スケールを変える全非零パラメータの拡張は `ugo-universal-scaled-cycle` に置く。

### 二成分を交換する例：四次minorの階数18

二本の P¹ のそれぞれの零点と無限遠点を貼り合わせた曲線 E 上で、節点の貼合せ係数を一とし、多重次数 (1,3) の L と (3,1) の M を交互に並べる。両完全線型系の像は

$$
E_*=V(x_2^2-x_0x_3,\ x_3^2-x_1x_2)\subset\mathbb P^3
$$

で、直線成分と有理正規三次曲線成分が交換される。二積の八次元の核が定める双線型零スキームは、両射影の全四 chart でこの同型の exact graph になる。四次 minor の線型包は18次元で、CI イデアルの四次部分の19次元とは異なる。この例は exact graph の条件と、速い四次階数19の十分条件も区別する。

それでも交互切断代数 S は非Koszulである。各位置で次数三の成分上だけに支持され、両節点で消える切断の空間 Uᵢ は二次元である。隣接する位置では支持成分が異なるため UᵢUᵢ₊₁=0。従って二次双対から、各隣接矢空間が Uᵢ* の二次元で、関係を持たない自由 Z-代数への全射がある。双対の長さ n の成分次元は少なくとも 2ⁿ となる。

一方、S の各正長成分は非負多重次数の消滅から dim Sᵢ,ᵢ₊ₙ=4n を持つ。Koszul であれば二次性と Euler 等式により双対も dim Sᵢ,ᵢ₊ₙ^!=4n となるが、n=5 で 32>20 となり矛盾する。この論証は S の全関係の二次生成を先に仮定しない。

as-decidability 側の有理数上の厳密計算では、二次提示の次数0〜4の次元が (1,4,8,12,16)、二次双対が (1,4,8,12,25) であり、次数四の時点でも Koszul の要求16との差9を検出する。K=M⊗L⁻¹ の多重次数は (2,−2)、H⁰(K²) は三次元で負次数成分上では全て零なので、平方判定も正しく不均衡を検出する。

この例は「総次数四と exact graph があれば商は Koszul」という一般化を反証する。**次数保存しない全ての束列が非Koszulであるとは主張しない。** また、別途の正則性の入力なしに、この商から ambient の非AS性を推論しない。反例の正本と全データは `gic-unbalanced-exact-graph` と上記再現コードに置く。

## 四重直線商：全六関係候補の有限Frobenius認識

### 入力、同値条件、存在域

この節では標数零の代数閉体上で、任意の両側無限列 δ=(δᵢ) を取る。標準八関係

```text
xx, yy, xy−yx, xw−wx, yw−wy, xz−zx, yz−zy, zw−wz+δᵢxy
```

の空間を Qᵢ とし、その二次Z代数を S(δ) とする。全位置の六次元部分空間 Rᵢ⊂Qᵢ から A=T(V)/(R) と E=A! を作る。これは A→S(δ) が次数一で同型となる全六関係候補を、商の指定生成矢に沿って表示したものである。

`ffp-finite-frobenius-as` は、この候補クラスで次の二条件が同値であることを証明する。

1. 全始点で E の幅0〜5の次元が (1,4,6,4,1,0) であり、幅4への全ての積対合 Eᵢ,ᵢ₊ᵣ×Eᵢ₊ᵣ,ᵢ₊₄→Eᵢ,ᵢ₊₄（0≤r≤4）が完全である。
2. A は四次元二項係数型の左右AS正則代数である。

いずれの条件からも、固定した二変数基底変更後のPBW基底、左右Koszul性、全行の H_A(t)=(1−t)⁻⁴ が得られる。**核の正規列、幅1正規性、指定平方空間への横断性、既知の整域性・Noether性、δや関係の周期性は入力に含めない。** 一般の146410型Frobenius代数に対するAS判定ではなく、Rᵢ⊂Qᵢ という商の構造が不可欠である。

`ffp-complete-lift-locus` により、任意の両側δ列に対するこのAS持上げの存在は、全δᵢが等しいことと同値である。十分性は、定数dごとのOre模型

$$
k[x,y,w][z;\partial],\qquad
\partial(x)=\partial(y)=0,\quad\partial(w)=-dxy
$$

と二つの中心正則切断 x²,y² が与える。必要性にはこの正規切断の構成を使わない。四周期では存在域は正確に δ₀=δ₁=δ₂=δ₃ となる。

指定した共通の有限周期pのデータに限れば、`ffp-effective-finite-test` は、各位置の幅5までの双対次元と完全対合を有限行列で調べるAS判定を与える。その認証域は有効可構成で、必要な代数的基底変更後のPBW証明書も構成できる。幅5はこの商クラスに対する十分な判定範囲であり、最小性や一般のAS4候補での一様判定次数は主張しない。

### 正規性を使わない双対の階数強制

Uᵢ=span{xᵢ,yᵢ}、Tᵢ=Qᵢ∩(Uᵢ⊗Uᵢ₊₁)=span{x²,y²,xy−yx} と置く。D=S(δ)! の W,Z によるイデアルを Iᴰ とすると、P=D/Iᴰ は XY+YX=0 の二変数量子平面である。D→E の二次核 Lᵢ は二次元で、その P₂ への像の階数を kᵢ と書く。`fdf-frobenius-binary-rank` は、有限146410型Frobenius条件だけから kᵢ=2、従って

$$
\dim(R_i\cap T_i)=1,\qquad
\operatorname{rank}(R_i\longrightarrow Q_i/T_i)=5
$$

を全位置で導く。ここでの「有限」は各行が幅5以降で零であるという意味で、有限周期への折り畳みを仮定しない。

証明は ηᵢ=WᵢZᵢ₊₁ を使う。W,Z は全生成矢と反交換し、W²=Z²=0 であるから、I=(W,Z)⊂E は I²=(η)、I³=0 を満たし、ηは正規な族である。ηが一位置で零なら、Frobenius対合が低次数のsocleを許さないことにより全位置で零となる。この場合 I²=0 であり、

$$
\dim I_{i,i+2}=3+k_i,\qquad
(3+k_i)+(3+k_{i+2})\le6
$$

が完全な E₂×E₂ 対合から従う。従って全kᵢ=0で、Eの商に無限なPが残って矛盾する。この不等式には周期平均も端点条件も不要である。

ηが全位置で非零の場合は、Kᵢ,ⱼ={a∈Eᵢ,ⱼ｜ηᵢ₋₂a=0} が両側イデアルとなることをηの正規性から直接示す。F=E/K の各行は (1,r,1,0,…) となり、幅1の積対合が左右非退化である。W,ZはFで零なので r≤2 であり、非退化性からrは全位置で共通の1または2になる。r=1なら、各矢空間から一次元への射影がEの全二次関係を消す。Eの二次性により、三次の切断を課さない一矢の多項式Z代数への全射を得るため、Eの有限性と矛盾する。F自体が二次代数であるとは仮定しない。

従ってr=2で、ηに続くX,Yの積の2×2行列τは可逆となる。四つの混合元 WX,WY,ZX,ZY の最高次数への積対合は

$$
\begin{pmatrix}0&-\tau\\ \tau&0\end{pmatrix}
$$

であり、その行列式は (det τ)² である。これら四元は独立で、ηはその線型包に入らないので dim I₂=5、従ってkᵢ=2となる。

さらに `fdf-binary-nondegenerate` は、Rᵢ∩Tᵢ を生成する

$$
r_i=a_ix^2+g_i(xy-yx)+b_iy^2
$$

の係数行列が非退化、すなわち aᵢbᵢ+gᵢ²≠0 であることを同じ対合から導く。高い二変数関係階数や退化した純二変数関係はここで排除される。一般AS代数の整域性やnc-p3の全AS純テンソル排除は、この論証の前提ではない。

正規二切断に対する `fdno-two-normal-images` と `fdno-normal-lift-binary-rank` も有効である。そちらはFrobenius対合を要しない弱い有限性の入力で動く独立な補題だが、今回の有限Frobenius候補を認証する際に正規性を追加する必要はない。

### 三次剛性と四つの重なりから全次数へ進む

E₃=4から二次双対の次元公式により A₃=4³−2·6·4+4=20 が従う。上記の階数条件と E₅=0 を `fbr-rank-five-rigidity` に渡すと、二変数関係の直線rと商のδは一定になり、混合関係も一定の導分 D_w,D_z で表される。この剛性には周期性を仮定しない。残る関係 zw−wz=Fᵢ は、rの交代成分が非零なら一定であり、rが対称なら

$$
F_i=F_{\mathrm{st}}+(-1)^ih,\qquad h\in k\,\overline{xy-yx}
$$

という交代成分だけを許す。この方向は商S(δ)で消え、δの変動を生じない。

非退化なrは固定した二変数基底で量子平面またはJordan平面の形にでき、その二変数代数をD₀と書く。`ffp-triangular-pbw` では、w,zの個数を優先する語順を使い、六関係の先頭語を vu,wu,wv,zu,zv,zw とする。三次の重なりは wvu,zvu,zwu,zwv の四つだけである。20個の既約三次語は常にA₃を張り、A₃=20だから各重なりの差は零になる。添字付きDiamond lemmaにより全次数で uᵃvᵇwᶜzᵉ がPBW基底となり、左右Koszul性が従う。そのうえで有限Frobenius双対から左右AS正則性を得る。有限個の母数点の計算から全次数を外挿する証明ではない。

`ffp-composable-domain` は、この候補クラスでは非零の合成可能な斉次元a,bに対してab≠0となることも導く。二変数関係の非退化性とPBW濾過の随伴次数環 D₀[w,z] を使う結論であり、一般AS4の整域性を先取りした仮定ではない。従って、非定常δの持上げを高い二変数関係階数や一次零因子の層に残す必要はない。

### 全持上げの一周期性と明示二母数族の同型分類

`fli-all-fourfold-lifts-one-period` により、ここで扱う**全AS持上げは通常graded代数のZ代数とindexed同型であり、最小正indexed周期は1**である。rの交代成分が非零なら全六関係は既に一定である。対称の場合は vu=−uv の基底で混合導分が内的になるので、w,zの一次変更によりそれを消し、最後に位置iのuを (−1)ⁱu へ移せば関係が一定になる。元の商写像を恒等で保つ座標変更であるとは主張しない。

明示族 A(d,η) は

$$
x^2-y^2=0,\qquad [x,w]=[y,w]=[x,z]=[y,z]=0,
$$

$$
zw-wz=-\frac d2(xy+yx)+(-1)^i\eta(xy-yx)
$$

で与えられ、全d,ηでAS正則、q₀=x²、q₁=xy−yxは正規正則列、商はS(d)となる。u=(x+y)/2、v=(x−y)/2 の後、uᵢ↦(−1)ⁱu、vᵢ↦v、wᵢ↦w、zᵢ↦z によって、一周期graded模型

$$
B(d,\eta):\quad uv=vu,\quad uw=-wu,\quad uz=-zu,\quad
vw=wv,\quad vz=zv,\quad zw-wz=d(u^2+v^2)-4\eta uv
$$

を得る（`fli-one-period-model`）。切断核は定常な (v²−u²,uv) に移る。η≠0の二周期係数表示も最小周期2の例ではない。d=η=0 は指定平方対に非横断な既存例であり、その有効性も保たれる。

`fli-indexed-classification` と `fli-graded-classification` による同型条件は次のとおりである。

| 母数 | 同型の必要十分条件 |
|---|---|
| d,d′≠0 | η²/d²=(η′)²/(d′)² |
| d=d′=0、η,η′≠0 | 常に同型 |
| d=η=0 | d′=η′=0 の場合に限る |

従って明示族のindexed同型類と B(d,η) のgraded同型類は、それぞれ集合として

$$
\mathbb P^1(k)\sqcup\{*\},\qquad
(d,\eta)\ne(0,0)\longmapsto[d^2:\eta^2],\quad(0,0)\longmapsto *
$$

に対応する。任意のindex shiftを許しても類は合併しない。moduli schemeやstackの同値は主張しない。核を標識し商の同型を許す場合の存在条件も同じだが、同じS(d)への指定商写像を恒等で保つ同型はη=η′の場合に限られる（`fli-marked-isomorphisms`）。この二母数族が全持上げを尽くすとは結論していない。

### 全持上げのOre表示と枝内分類

`fcf-all-iterated-ore` は全持上げの表示を次の三群で尽くす。指定した二変数部分を用いた表示の分類であり、三群のindexed像が互いに素という主張ではない。

| 二変数関係の型 | 全表示と分類済み範囲 |
|---|---|
| 非可換・非対称：r=ax²+by²+g[x,y]、g≠0、(a,b)≠0 | δ=0。内的導分をshearで消すとQ_q=k⟨u,v⟩/(vu−quv)⊗k[w,z]、q≠0,1,−1、またはJordan積Jとなる。Q_qのindexed同型はq↔q⁻¹、Jは一類。固定座標でg=1とした全関係空間は (a,b)≠0、ab+1≠0 と任意の四shear係数で重複なく表示される。 |
| 対称：g=0 | 全て三係数族C(α,β,γ)：vu=−uv、UとWは交換、[z,w]=αu²+γv²+(−1)ⁱβuvに移る。全indexed同型類はA¹⊔4点。 |
| 可換：r=[x,y] | 可換な二つの次数1導分D_w,D_zと曲率Fによる逐次Ore表示。導分階数0・1・2の表示で尽くす。階数0は二次形式Fの階数0・1・2に対応する三類。階数2は下記H(κ)のκ²で分類される。階数1の全indexed同型は下記の曲率標準形と剛性定理で決定する。 |

対称枝の同型類は次の表で完全に分離される。局所正規対 nV=Vm が二つの二変数方向を内在的に回復するため、指定した二変数部分を保存すると先に仮定していない。

| 条件 | 完全不変量または代表 |
|---|---|
| αγ≠0 | β²/(αγ)∈k |
| α,γの一方だけが非零、β=0 | C(1,0,0) |
| α,γの一方だけが非零、β≠0 | C(1,1,0) |
| α=γ=0、β≠0 | C(0,1,0) |
| α=β=γ=0 | C(0,0,0) |

従来のA(d,η)=C(−d,−4η,d)は、この表のA¹族と最後の二点を覆う。C(1,0,0)、C(1,1,0)が追加の二類である。選んだ一周期模型B(α,β,γ)では、uとvを交換するindexed同型が通常graded同型とは限らず、一方だけが非零の二層がそれぞれ二分される。従ってそのgraded同型類はA¹⊔6点となる。これは全ての可能なgraded構造のファイバーを求めた主張ではない。

可換枝の導分階数2の代表は

$$
H(\kappa):\quad [x,y]=[x,z]=[y,w]=0,\quad
[x,w]=x^2,\quad [y,z]=y^2,\quad [z,w]=\kappa xy.
$$

`fcf-rank-two-isomorphism` により、全indexed同型で H(κ)≅H(λ) となる必要十分条件は λ=±κ である。ここでκは曲率母数であり、選んだ正規化表示の商ではκ=−δとなる。これはnc-p3の非可換非対称枝で使う **κ_bin=ab/g²=−(q−1)²/(q+1)²とは別の不変量**である。

nc-p3の `thm:fourfold-nonsymmetric-quantum-stratum` は、量子/Jordan積への縮約と六母数表示を既に独立に持ち、さらに四面体型Lへの肯定的所属を証明している。外部の同じ枝の結果はその独立証明・全indexed自己同型の明示として比較し、新しい未認証成分の発見とはしない。特にJの変数を(x′,y′,w′,z′)=(x,w,y,z)と取り直すと、純二変数関係は可換となり、唯一の非零補正は[x′,w′]=−(x′)²となる。従って非対称非可換表示と可換階数1表示は、商を忘れると実際に重なる。

全ての選んだgraded模型は二次元AS平面の逐次Ore拡大であり、double extension定理からstrongly noetherian・Auslander regular・Cohen–Macaulayなdomainとなる。これは本商クラスで得た結論であり、一般AS4候補の定義へ追加する仮定ではない。

### 一導分模型の曲率標準形とindexed剛性

導分対の包が一次元の場合は、D_w=D≠0、D_z=0とできる。U=⟨x,y⟩、H=⟨x,y,z⟩と置き、

$$
\Delta|_U=D,\qquad \Delta(z)=F\in\operatorname{Sym}^2U,\qquad
A(D,F)=\operatorname{Sym}(H)[w;-\Delta]
$$

と書く。すなわち [H,H]=0、[h,w]=Δ(h) であり、通常のOre規約 w h=h w+δ(h) では δ=−Δ である。最初の表示では D(x),D(y)∈⟨x²,y²⟩となる。ここで r=dim D(U) と ρ=dim Δ(H) を区別し、さらに二導分の包の次元とも区別する。zの剪断による曲率の残余は Sym²U/D(U) であり、Dの安定化群の作用と非零スカラー倍まで商を取る必要がある（`fcr1-flag-isomorphisms`）。

`fcr1-image-two-forms` の r=2 の標準形は次のとおりである。全行で ε∈{0,1} とし、明記した同一視以外は互いに異なる。

| 型 | D(x) | D(y) | F | 母数と同一視 |
|---|---|---|---|---|
| I | x²+B y² | C x²+y² | εxy | BC≠1、(B,C)∼(C,B) |
| II | x²+τy² | x² | εxy | τ≠0 |
| III | y² | x² | εxy | 追加母数なし |

型Iの完全不変量は (s,p)=(B+C,BC) で、p≠1である。`fcr1-image-one-forms` の r=1 では D(x)=f、D(y)=0 として次の表を得る。

| 型 | f | Fの代表 |
|---|---|---|
| IV | x² | 0、xy、y²、xy+y² |
| V | x²+y² | 0、xy、y²+βxy（β∼−β） |
| VI | xy | 0、x²、y²、x²+y² |
| VII | y² | 0、xy、x² |

型Vの非零曲率の類は、有限座標β²と無限遠点F=xyにより集合としてP¹となる。他の類と合わせて r=1 は P¹⊔12点である。型VIは u=x+y、v=x−y と取り直すと D(u)=D(v)=(u²−v²)/4 となり、元の平方表示の範囲に入る。

これらは旗U⊂Hを保持する同型だけの分類ではない。ρ≥2ではHが唯一の三次元可換部分となり、交換子像を自然な対称化 Sym²A₁≅A₂で引き戻した二次形式空間の最小支持からUも回復できる。ρ=1の四つの零曲率型は、交換子二次形式の階数と一次中心を法としたその像の階数で分離される（`fcr1-intrinsic-flag`、`fcr1-unmarked-graded`）。

さらに `fri-indexed-graded-rigidity` は、D=0も許す可換導分対階数0・1の全族で、任意indexed同型が位置別非零スカラーを除いて一つの通常graded同型に一致することを示す。可換超平面の保存を先に仮定しない。別の可換超平面がOre基底になり得る中心曲率の場合を処理し、残り得る一次形式倍のEuler導分の加算を平方値域条件から排除する。この剛性は全Ore拡大についての一般定理ではない。

従って上の表は無標識の全indexed分類でもある（`fcr1-unmarked-indexed`）。同型の存在は、G∈GL(H)、a≠0について

$$
\operatorname{Sym}^2(G)\,\Delta=a\Delta'G
$$

が成り立つことと同値である。これは18個の係数等式と a det G≠0 の有限条件となる（`fri-effective-isomorphism-test`）。この式は同型の存在判定であり、一般のindexed同型を任意のgraded同型と同一視する規約ではない。

### 枝間の分離と全同型類の六行の表

`flclass-normal-pair-ratio` は、局所正規対 nV=Vm によって定まる作用Θの二つの比について、射影共役類がindexed同型で不変となることを証明する。微分Ore模型では全ての比が平方零の差を持つunipotentで、その差の階数は高々1である。H(κ)では階数2の比があり、量子模型・対称模型では非自明な半単純比がある。正規対の個数・成分と比の固有値も合わせると、量子q≠±1、対称族、H(κ)、可換導分対階数0・1の四群は互いにindexed非同型となる（`flclass-differential-normal-pairs`、`flclass-other-normal-pairs`、`flclass-branch-separation`）。

表示枝の重複は明示的に取り除く。Jordan積は型IVのF=0であり、u=x、v=−w とすると vu−uv=u² となる。中心平方曲率は型VIIのF=0であり、[x,w]=y²、y,zは中心元である。中心曲率の残る二類は四変数多項式環と、x,yを中心元として[z,w]=xyとなる代数であり、一導分模型とは重ならない（`flclass-central-overlap`）。

以上により、標数零の代数閉体k上で、**あるS(δ)への二次全射を持つ四次元二項係数型AS正則Z-代数**の、商・核・二変数部分を忘れたindexed同型類は次の非交和となる（`flclass-complete-indexed-classification`）。T={(s,p)∈A²(k):p≠1} と置く。

| 模型 | 同型類の母数集合 | 完全不変量または代表 |
|---|---|---|
| 量子Q_q | A¹∖{2,−2} | q≠0,±1、q+q⁻¹ |
| 対称C | A¹⊔4点 | αγ≠0でβ²/(αγ)、境界C(1,0,0)、C(1,1,0)、C(0,1,0)、C(0,0,0) |
| 二導分H(κ) | A¹ | κ² |
| 一導分、r=2 | {0,1}×(T⊔G_m⊔{*}) | 型I–III、ε=0,1 |
| 一導分、r=1 | P¹⊔12点 | 型IV–VII。Jordanと中心平方曲率を含む |
| 残る中心曲率 | 2点 | 多項式環と[z,w]=xy |

全代表はAS正則で、ある一定δの四重直線商を持ち、最小正indexed周期は1である。固定有限周期の入力Rᵢ⊂Qᵢについては、幅3認識後に有限な線型代数と代数方程式の求解で一つの行と母数へ帰着できる（`flclass-effective-classification`）。有効な零判定・有限消去・代数的拡大の演算を持つ係数体上の入力に関する計算可能性であり、一般消去を実装・全母数で実行済みという主張ではない。

実装済みの部分は `code/classify_fourfold_one_derivation.py` の有理七係数入力である。[x,w]=a x²+b y²、[y,w]=c x²+d y²、[z,w]=r x²+sxy+t y² の順に整数・分数を与えると、複素数体上のindexed同型類の正規キーを厳密な有理演算で出力する。中心曲率の三場合と一導分の全七型を扱い、浮動小数点を入力しない。全六枝への任意の関係空間からの標準化と、一般の有限消去全体はこの実装の範囲に含まれない。

表は同型類の集合を記述する。粗モジュライのスキーム構造、全自己同型を含むstack、指定商を保つ同型、各同型類に対する固定δの商写像の存在・分類、退化・閉包は別の問題である。全AS4の被覆、nc-p3の各成分への所属・全交叉、およびこの表をnc-p3の本文・成果台帳へ組み込む証明は未完である。内部で既に得た非可換非対称枝の四面体型Lへの所属や既知十七成分被覆を、この外部分類だけからの結論へ置き換えない。

### nc-p3の幅3認識との接続

`thm:fourfold-line-cubic-recognition` は、全位置で純二変数関係が一本で非退化であり、三次元数が20であることをAS性の必要十分条件とする。双対幅4・5と最高次数対合は入力から除ける。固定周期の階数1・非退化開部分では、64×48の三次挿入行列の全45次小行列式がAS軌跡を切り出す。外部の零化子商が必要性を与え、内部の十分性は四重なりによるPBW性とPBW変形による完全対合の回復で証明される。外部v0.30の `fcf-cubic-as-recognition` と `fcf-locally-closed-as-locus` は同じ結論を全Ore表示経由で独立に証明する。既存の内部定理を保持し、外部結果を同型・構造の整理と別の十分性証明として使う。最小判定幅や他の商への同じcutoffは未決定である。

### 商自身の周期条件との比較

四周期δに対し、`fnl-shift-two-locus` は

$$
S(\delta)\simeq S(\delta)(2)\quad\Longleftrightarrow\quad
\delta\in P_+\cup P_-,
$$

$$
P_+=V(\delta_2-\delta_0,\delta_3-\delta_1),\qquad
P_-=V(\delta_2+\delta_0,\delta_3+\delta_1)
$$

を与える。ambientの正規化を商へ降ろす議論にはpencil保存を要するが、逐次正規正則列の最後の切断はそれ自身の正規化により最終商の二移動同型を与える（`snr-final-quotient-period`）。最初のq₀の作用と同一視してはならない。

全AS持上げの対角条件はこの商の周期条件より厳しい。例えば (1,2,1,2) と (1,2,−1,−2) は二平面上にあるが、正規性を指定しない全六関係候補の範囲でもAS持上げを持たない。商S(δ)自身のKoszul性・exact graphは全δで成立するため、商の良性や二移動周期だけから持上げの存在は従わない。nc-p3ではRᵢ⊂Qᵢを確認した上で、対角外を候補そのものの非AS性として排除できる。

## 二重二次曲線：任意束列の双対と零化子法の適用範囲

被約化がP¹、冪零イデアルJがO_P¹(−2)である種数一ribbonを取り、Lᵢ|P¹=O(2)とする。分裂を固定するとLᵢはλᵢ∈kで表され、dᵢ=(λᵢ₊₁−λᵢ)/2と置ける。添字を左から連続させる記法で、その切断代数S(d)の八関係は

$$
[x,w]=[y,w]=[z,w]=0,\quad w^2=0,\quad
[x,y]=d_i xw,\quad [y,z]=d_i zw,\quad [x,z]=2d_i yw,\quad
xz+zx-2y^2=0.
$$

`rdp-section-presentation` はこの表示を任意の両側列について証明する。双対D(d)の二次還元は独立な隣接dᵢ,dᵢ₊₁でも十二重なりが全て解消し、各始点でXᵃYᵇZᶜWᵉ（a,c∈{0,1}, b,e≥0）が基底となる（`rdp-dual-pbw`）。そのHilbert級数は(1+t)²/(1−t)²であり、有限146410型の双対そのものではない。

### 標準六関係の認識と、その限定

上の八関係からw²とq=xz+zx−2y²だけを外したA(d)については、**標準AS4性、全位置の三次元数20、全dᵢが一定であることが同値**である。実際にdim Aᵢ,ᵢ₊₃はdᵢ=dᵢ₊₁なら20、異なれば16となる（`rdp-canonical-lift`、`rdp-canonical-cubic`）。一定dではw²,qが中心正則列で、商はS(d)となる。d=0は可換多項式環、d≠0はe=x, f=−z, H=−2y, t=dwという基底変換による既知のhomogenized U(sl₂)であり、新しいAS族とは扱わない。

この必要十分条件は**指定した六関係だけ**を対象とする。S(d)の八関係空間に含まれる他の六次元関係空間RᵢのAS性、非定常dに対する別の持上げの不存在、全ribbon持上げの同型分類は結論しない。

### 定常双対で使えない零化子構成

一定dの通常graded双対D_dでは、h=Y²,s=W²について

$$
Z(D_d)=k[h,s],\qquad
D_d=\bigoplus_{a,b,c,e\in\{0,1\}}k[h,s]X^aY^bZ^cW^e.
$$

分数体上で非退化四変数Clifford代数となり、D_dは素環である（`rdo-prime-normal-obstruction`、`rdo-exact-center`）。従って非零な**通常の正規元**は全て左右正則で、任意の次数で非零正規冪零元が存在しない。差分零では、ℓV=Vmを満たす非零一次対は比例し、indexedな非零平方零正規一次族も存在しない（`rdo-normal-linear-pairs`）。この強さを任意の位置依存高次正規族へ拡張してはいない。

単なる平方零性では零化子は両側にならない。ω=XYは非零平方零だが、ωX=0に対してωZX=−hXY≠0となる（`rdo-annihilator-not-ideal`）。従って四重直線のように、普遍双対内の正規冪零元を先に選んでE/ann(ω)を作る手順は、そのままでは使えない。D₀/(h,s)は外積代数となり新しい正規冪零元を持つため、この障害は**二切断後**の有限Frobenius商を排除するものでもない。

### 可換商の全通常graded持上げを四次までで認識する

S₀=k[x,y,z,w]/(w²,xz−y²)の八次元二次関係空間をQとする。**任意の六次元R⊂Q**に対する通常graded A=T(V)/(R)について、標準AS4性と、E=A!の次数0,…,4の次元が(1,4,6,4,1)で全積Eⱼ×E₄₋ⱼ→E₄が完全であることは同値である（`rfc-all-graded-lifts-recognition`）。有限次元性・E₅=0・正規性・Koszul性は結論である。

証明はEの四次切断のNakayama自己同型から始める。h,sの像が独立なら、自己同型はXYZ上の三次元直交変換とW↦±Wに分かれる。半単純・非半単純の全12場合を厳密に尽くすと、二次積の階数6と中心二行の独立性が両立しない。唯一残る二次根基ではE→k[W]によりW⁴≠0だが、twisted traceがλ(W⁴)=0を強制する。このためF=ker(D₀→E)₂は非零中心切断cを含む。

c=hなら次項を使う。c=s−κhなら第一商はk[h]上の四生成元Clifford代数となる。第二切断f=ω+αhの三次像からωの階数を制限し、ω=u∧vの場合にノルムN=α²+q(u)q(v)−B(u,v)²を得る。N=0はE₁×E₃の完全性に反する。従ってfは正則で、三次元数4からfV=Vf、すなわち正規性が従う。正則正規二切断のKoszul降下とHilbert等式で全次数を認識する。

切断平面F∈Gr(2,8)の三次・四次挿入行列は12×16、16×64で、所要階数は8、15である。これらの階数層上で最高次数対合の行列式の非消滅を課すと、AS locusそのものを有効局所閉集合として得る。幅4の最適性、graded/indexed同型分類、一般AS4への被覆は結論しない。

有理入力は出典repoで次により判定する。基底順序は(XY,XZ,XW,h,YZ,YW,ZW,s)である。

```bash
python3 code/recognize_commutative_ribbon_lift.py \
  --cut 0,0,0,1,0,0,0,0 --cut 0,0,0,0,0,0,0,1
```

これは(h,s)をASと判定する。一方、(s−h,XZ+h)は同じ次元14641を持つが、対合階数が次数1/2/3で3/4/3となりnonASである。次元条件だけを使う簡略化はできない。

### 全定常差分で第一中心平方を殺す枝

hを殺した後の第二切断が有限次元商を与えることは、W²係数が非零であることと同値である。係数を正規化してf=W²+uW+v、u=aX+bY+cZ、v=pXY+qXZ+rYZと書く。この商が14641型Koszul Frobeniusとなる必要十分条件は

$$
da=db=dc=0,\qquad ar-bq+cp=0.
$$

同じ条件はdim E₃=4およびfの正規性とも同値である。du=0かつu∧v≠0ならHilbert列1463、du≠0なら1462となる。d≠0の他の中心方向と中心像階数2、任意の位置依存二切断については未決である。普遍双対の素性だけから切断後を排除せず、可換の場合に得た構造回復の拡張を検討する。

### 内部ribbon構成との対応

nc-p3の `thm:conic-ribbon-as` は、同じribbon幾何と交互二束のKoszul認証を既に持ち、基点自由鉛筆から反転二窓を構成する。外部入力でこの構成・同型判定を置き換えない。特に、既存鉛筆構成は切断代数を二切断した有限Frobenius代数の**双対**をAS代数とする経路である。今回の六関係A→Sという持上げとは切断と双対化の向きが異なるため、既存構成の全対象をA(d)の定常標準形へ同定しない。Hu–MoriのClifford二次完全交叉の双対対応もこの向きの違いを保つ。利用できる追加情報は、任意束列の明示二次双対、普遍双対の障害、可換S₀への全通常graded持上げの四次認識、および全定常dのh切断条件である。

## 具体的適用：純平方窓へそのまま適用する

標数零の代数閉体上で、既存 `surface-all-degree` の非量子・対向階数8領域 U を取る。すなわち同節の母数チャートにおける
`h ≠ 0, p ≠ q, h^4 ≠ 1, h^4 ≠ x^4`
の領域であり、同節の母数方程式とチャート条件を保持する。

巡回表示の次数付き代数を A、その二次正規元を Q₀,Q₁ とする。以下の三入力は、全次数 AS 性を結論する前の段階で既存資料に置かれている。

1. `surface-frobenius` は、隣接切断階数6の全対象で二次双対の Hilbert 関数 (1,4,6,4,1)、次数5以降の消滅、最高次数の完全積対合を与える。
2. `normal-quadrics` は、非零で独立な Q₀,Q₁ と
   `Q₀ X_j = (−1)^j X_j Q₀`、
   `Q₁ X_j = (−1)^(j+1) X_j Q₁`
   を与える。両元は可換で、二つの符号自己同型は両 Q に自明に作用する。
3. `exception-quotient` のグラフ部分と `surface-all-degree` の前半は、商 C=A/(Q₀,Q₁) の八関係が、指定の滑らかな楕円四次曲線上の自己同型グラフで消えることを与える。例外代表では小行列式・階数3の計算、全 U への延長では滑らかな固有曲線の良い還元を使用している。この幾何入力自体は省略しない。

`snr-sequential-recognition` へは、q₀,ᵢ=Q₀、q₁,ᵢ=Q₁ として直接入力できる。Q₀の正規性は既知であり、Q₁はambientで正規なので第一の商でも幅1正規性を持つ。二つの符号作用を共通化する必要はない。

以下の位置別符号変更は、旧共通対合の認識にも接続する任意の補助表示として保持する。次数付き表示で二つの符号を単に同一視するだけでは共通自己同型にならないため、四周期に折り畳んだ indexed 表示を使う。X_{j,i} を位置 i から i+1 の j 番目の矢として

- q₀,ᵢ = Q₀、
- q₁,ᵢ = (−1)^i Q₁、
- σ(eᵢ)=eᵢ₊₂、
- σ(X_{j,i})=(−1)^j X_{j,i+2}

と定める。添字 i は法4で読む。既存の符号作用が関係を保つので σ は代数自己同型であり、σ²=1 である。

任意の基底矢について

```text
X_{j,i} q₀,i+1 = q₀,i σ(X_{j,i}),
X_{j,i} q₁,i+1
 = (−1)^(i+1) X_j Q₁
 = (−1)^(i+j) Q₁ X_j
 = q₁,i σ(X_{j,i})
```

となる。両 Q の符号作用による不変性と (−1)^(i+2)=(−1)^i から、σ(qᵣ)=qᵣ でもある。これで `enr-automatic-low-injections` の正規族の仮定が満たされる。位置別の符号変更は二つの元が生成するイデアルを変えないため、商は元の C の indexed 表示である。

幾何入力から得た次数4束列の切断代数は二次かつ左右 Koszul であり、各行の Hilbert 級数は

```text
H_C(t) = (1+t)^2 / (1−t)^2.
```

商 C の二次関係は、元の六関係に独立な二正規元を加えた八次元空間である。一方、切断の二積の核も 16−8=8 次元である。グラフ上での消滅から包含があり、次元で一致する。両代数の二次性により C と切断代数は全次数で同型となる。この同定では「次数6まで同じ」を全次数へ外挿していない。

一般認識の適用には、このグラフ上での消滅と関係核の一致で十分である。`gic-effective-incidence` が要求する「八関係の零点対応全体が同型グラフ」については、例外代表の source が小行列式のスキーム論的一致を与える。全 U での C と切断代数の同定から、この条件を確認するには次の短い追加論証も使える。既存 `lem:central-pbw-support-zero-pure-square-intrinsic-elliptic` の証明前半でまず幾何点を同定し、局所の厚みを下記の接空間で除く。グラフの包含だけを零点対応全体の一致と読み替えない。

滑らかな曲線上の次数4束 L,M と点 P に対し、U=H⁰(L(−P))、V=H⁰(M(−P)) と置く。積 UV は H⁰(LM(−2P)) 全体を張る。実際、L≠M なら次数3の L(−P) の基点自由鉛筆と非自明な次数零束の H¹ 消滅による。L=M なら次数3束の平面三次埋込みに二次関係がないことによる。従ってこの積の像は6次元である。八双線型式の零スキームの P での接ベクトルは、積の双対から来るテンソルで UV を消すものを、点評価の直線で割った空間となる。その次元は 8−6−1=1 である。零スキームは滑らかなグラフを含み、全幾何点がその上にあるので、全ての閉点で1次元正則局所環を持ち、グラフとのスキーム論的一致が従う。これは今回の仮定対応で補った論理点検であり、元の A の AS 性や nc-p3 の新たな計算を用いない。

以上により `snr-sequential-recognition` が適用でき、q₀と第一の商のq̄₁の左右正規正則性、および A の標準14641型 Koszul・左右 AS 正則性が従う。位置別符号変更を用いれば `enr-automatic-low-injections` の特例にも接続する。ここではコサイクル捩りを使わず、`gic-effective-incidence` の群リストには自明群だけで足りる。

## 減る証明義務と残る入力

この経路で新たに仮定・計算する必要がなくなるのは、次の項目である。

- Q₀ と Q₁ mod Q₀ の出力次数6までの左右乗法単射性。
- 二つの正規化自己同型の共通化、対合性、pencil保存のための位置別符号変更。この純平方例の既存変換は有効だが、認識の準備条件ではない。
- A と途中商の次数4・5・6の Hilbert 数を、正規性の全次数化のための追加入力として別々に確認すること。
- 認識の入口で次数四の混合核を構成すること。新定理では次数二・三の商次元から幅1単射性を直接得る。
- この対象の認証に限れば、二段のコサイクル中心化、双対中心元、零化加群の Hilbert 級数比較による既存 `exception-all-degree` の後半の議論。
- 下記 Serre 判定のために、全反復を一つずつ計算すること。

必要なまま残るのは、全次数が有限に確定した Frobenius 双対、各段の幅1正規性を表す出力次数3の乗法像の一致、八関係の実際のグラフへの消滅と曲線・グラフのスキーム論的認証である。この純平方領域の商曲線は滑らかで一成分なので、一般定理の成分次数保存は総次数四から自動的に満たされる。特に、点集合としての曲線一致だけでは証明書にならない。例外代表の幾何計算と、一般母数域でグラフが延長するという既存証明は依然として入力である。

既存の次数6までの計算は他の結果、中心の確認、有限体からの持上げなどにも使われる。ここで認識の追加入力から外れたことを理由に、計算資産や他の依存を削除しない。

## 切断・Serre 基準との対応

`thm:cut-serre` と `cor:two-window-extension` は、有限 Frobenius 二窓候補の標準 AS 延長の存在を、切断 B の

```text
H^k((ν_B[−3])^(−m) B)=0   (k≠0, m≥0)
```

と同値にする。上記有限幾何証明書は、その AS 延長を直接認証する。従って該当候補ではこの無限族の消滅が定理の結論として得られる。

さらに `thm:two-full-arrow-cones-all-windows` により、先頭二錐 T₀₁,T₁₂ の全ての F^s 像が通常の加群になる。したがって、同型の判定条件を変えずに、該当 locus の全反復認証を有限の幾何データへ置き換えられる。

この推論は「一定の s まで調べれば全 s に十分」という一様 cutoff を与えない。また、二錐を覆う具体的な有限拡大閉包・四生成加群の filtration 証明書を構成したわけでもない。`prop:joint-full-cones-normal-flag` は正規一次旗と既知 AS 性を仮定する別の結果であり、本ノートの二次正規族でその仮定を置き換えたとはしない。

## 既存の被約曲線の証明との重なり

nc-p3 の `prop:elliptic-pencil-polygons` は、環状有理曲線上で共通の正多重次数を持つ二束の評価核を、次数二の鉛筆の逆束と O(−p) によって filtration する。`thm:additive-degree-balance` は同じ方法を一多重点の被約加法境界へ適用し、`cor:reduced-quartic-conductor` は被約四次完全交叉の型を整理している。切断代数の Koszul 性の帰納では二束の交互性を使わないため、as-decidability の被約任意列版 `rec-koszul-section-algebra` はこの既存証明を明示化した別証明である。filtration や被約型の分類を新しい結果として還元しない。

一般定理の利点は、この被約型別の論証を採用しなくても、HRLST09 の半安定性保存を一つの入力として**非被約を含む全二次完全交叉の共通数値類**を扱えることである。既存の分裂型・基底・鉛筆構成・同型判定は、それぞれの追加情報を与える証明として保持する。

既存楕円鉛筆構成では、切断代数 S を二中心切断で割った有限 Frobenius 代数の**二次双対**が分類対象である。二正規切断認識では、分類対象 A 自身の商 A/(q₀,q₁) を切断代数と同定する。この向きの違いから、全ての既存楕円鉛筆対象が新 incidence に入るとは結論しない。具体的な未決定母数について新しい入力が全て揃うかは未確認であり、確認済みの純平方適用は既認証の滑らかな商を持つ領域である。

## 任意の二次完全交叉を使う有限 incidence と残る入力

`gic-effective-incidence` は四周期の14641型 Frobenius 候補上で、次の有限データを同時に記録する。

1. 二次二族と、ambientおよび第一の商における幅1の逐次正規性。正規化行列は補助証明変数として保持してもよいが、共通対合やpencil保存を課す必要はない。
2. 指定した有限リスト内の有限群次数付けと実際のコサイクル捩り。自明群を含めてよい。
3. 各位置の任意の二次完全交叉と、八関係による全八方向のスキーム論的同型グラフ。
4. 被約枝の各グラフについて上記の成分次数保存の有限条件。非被約枝では保存は自動である。

この入力から商の二次・左右 Koszul 性と行 Hilbert 級数が得られ、`snr-sequential-recognition` によって逐次二族の左右正則性と ambient の標準 AS 性へ進む。商曲線の型ごとの全次数証明、A と途中商の低次数単射性の追加検算は、この認証経路では独立の義務でなくなる。有限 Frobenius 性、幅1逐次正規二族の存在、実際のグラフ、被約枝での次数保存は残る。

像を C_geom とすれば、C_geom は有効可構成で C_geom⊂K_AS である。nc-p3 の有限 Frobenius atlas に基底変更を含めて引き戻し、`thm:constructible-cover-finite-certificate` と `prop:bar-minor-cover-certificate` の被覆候補 D に加えられる。具体的な候補族 Y について Y⊂C_geom かどうかは、指定証明書の存在という意味で有限消去に帰着する。

残るのは、新しい Y または全成分の一般点でその入力を構成することと、認証域の外側の AS 性・排除である。全成分での逐次正規二族の存在、有限群リストの十分性、最小周期四の全対象被覆、C_geom の補集合の非AS性は結論しない。一般消去算法全体や新しい nc-p3 母数族への消去を実装・実行したともしていない。

## 検証状態と利用方法

四重直線の有限Frobenius認識について、正本には任意の両側indexed列に対する数学的証明がある。双対のηの零伝播、η=0の場合の位置別次元不等式、零化子Kの両側性、Fの完全対合、r=1から二次性で得る一矢多項式商、混合対合の符号と二変数関係の非退化性は、作成担当以外のAIによる独立の論理点検も受けている。rank 5剛性では周期性を使わないことと量子母数0,1,−1の各場合を確認し、三次元数20からの四重なり解消、一周期化への接続を点検した。明示族の同型分類にも本文の証明があり、任意同型の尽くし上げは有限個の母数点の計算によるものではない。

全Ore表示・対称三係数族・可換階数0/2の分類に、一導分の曲率標準形、全indexed剛性、正規対作用比による全枝分離を加えた証明は、出典v0.31の本文を正本とする。三次元可換部分の保存を仮定しない点、別のOre基底の処理、Euler補正の排除、低階数の内在的不変量、Jordan・中心平方曲率の重複と中心階数2曲率の分離を独立のAI読解でも点検した。非可換非対称節はnc-p3の現行定理と仮定・符号・母数対応を照合し、重なる成果と追加の全自己同型記述を区別する。計算・組版・独立点検の詳細な実施範囲は、出典の `research/VALIDATION.md` を参照する。一般AS4全被覆や内部成分への全照合、nc-p3本文への組込証明は未完である。

計算の確認はこれらの証明と区別する。as-decidabilityの厳密再現コードは、有理数体上の独立な位置別母数、双対とPBWの重なり、混合対合、一周期化、内導分除去、同型の母数変換式を扱う。全indexed列の存在判定をコードだけから外挿せず、有限Frobenius条件の一般消去を全母数空間で実行したともしていない。人間による査読や形式証明器での検証は未実施であり、新規性も未確認である。

四重直線入力の受入れ確認では `code/verify_fourfold_rank_one_normal_forms.py` と `code/verify_fourfold_rank_one_isomorphisms.py` を独立に再実行し、ともにPASSだった。前者は七標準形の変換恒等式・曲率作用と有理入力分類器の境界例・座標変更、後者は対称化・隣接超平面・Euler補正・位置差分・中心曲率基底・18同型式を検算する。後者のcanonical SHA256は `4a3a589bf48b6515e0f107c382d1cf99bf6fed8763e66f1cfab2d1ca15fe3386`。これらは全軌道の尽性や全次数AS性の形式証明ではない。今回nc-p3のTeX本文は変更せず、組版も再実行していない。

ribbonの外部二節は、作成担当以外のAIがČech遷移・直交関係・任意位置のPBW・標準持上げの三次元数・有限双対対合・中心正則列、および素性・全中心・正規一次対・零化子の例を独立に点検した。標準持上げ側の還元順序は(長さ,x/y/zの総数,辞書式順序)を用いる。`code/verify_ribbon_dual_presentation.py` と `code/verify_ribbon_dual_obstruction.py` は独立再実行PASSで、canonical SHA256は順に `5b8e319a628e1659c273baa4294849572dea60e4cf55d5ee7cd276c8adeffb92`、`940dce24ef603c27c223b52f2145086ed493dc9d18be4ed999aaeebe5b231521`。これらは全六関係候補の認識や形式証明ではない。内部 `thm:conic-ribbon-as` は本文・直接証明を照合したが、依存全体の再監査や内部計算の再実行はしていない。今回nc-p3のTeX本文は変更せず、再組版もしない。

v0.33の新しい二節は、h切断の正則性・全重なり、Clifford中心切断のノルム、直交標準形の尽性、全12の場合と四次での例外排除について、作成担当以外のAIが全文と検算器を独立に点検した。二検算器は担当者・独立担当・統合担当の実行でPASS、canonical SHA256は `a5b469b2dac155e6cf56ca5fc48b25802d87909d2bc1731ba7b7992142811797`、`aa7a0e2c5dd513a02a06a03decbfd144d849e512905607518d6d3a61f8a01d81`。有理判定器では(h,s)、(h,s+XY)、(s,h+XY)、(s−h,h+XY)をAS、(s−h,XZ+h)、(h,s+XW+YZ)をnonASと確認し、切断基底のGL₂変更でも判定が不変だった。形式証明・人間の査読・既出性確定は未実施である。差分零のこの必要十分認識は全一定差分の新定理に含まれるが、一般AS4の有限認識とはしない。

非零差分の新二節は、作成担当以外のAIと統合担当が全文を点検した。中心像の階数制限、六trace標準形の尽性、C₁と局所化したClifford一次部分の区別、純粋・非等方混合・等方混合の全分岐、κ=d²/4の例外、正の二族の正則正規性と完全対合を確認した。七係数の明示判定も別に展開して一致を確認した。`code/verify_ribbon_nonzero_center.py` と `code/verify_ribbon_nonzero_cut.py` は独立再実行PASSで、canonical SHA256は順に `d0fdb7f2c5eed709becd22fef3473793c30e8d93b105171117c349e6d39d79bb`、`593b45042eb61e23504c7029014891beafce1b66244f6b33ebbff39550c362e3`。有理判定器の11数学例と11不正入力の独立確認を行い、d=1,2,−1,1/2の正例・例外値・ノルム零・等方混合を含めた。統合担当は差分零を含む6例を再実行した。二つの新検算器は既存PBW還元を共有するため、独立実装による演算の照合や形式証明とは区別する。正本の日本語LuaLaTeX原稿は369頁で組版終了コード0、警告・未定義参照・欠落文字は零で、280・283・285・286頁を画像でも確認した。nc-p3本体の再組版や全計算の再実行は行っていない。

一般dの逐次認識、最終商の二移動周期、共通数値類の一般切断定理、非被約枝の次数保存、平方判定、二・三成分の非Koszul障害、純平方の既存適用と符号変換も保持する。HRLST09、Rees補題、双対化とKoszul降下の原典確認、および各具体模型の計算範囲は、正本の `research/LITERATURE.md`、`research/VALIDATION.md` と再現コードを参照する。nc-p3側の既存全係数計算・全依存証明を今回再監査したものではなく、内部の全AS純テンソル排除の長い分類証明も新しい外部認識の入力にしていない。

本受入れ文書の構成・参照検査：`python3 scripts/check_project.py` と `python3 scripts/check_research_structure.py` はPASS。固定v0.31入力の35 path・87 distinct label・出典表の85 label/path対応、およびnc-p3内部の21 labelの照合結果を保持する。v0.32の追加4 path・13 label/path対応と内部 `thm:conic-ribbon-as` も照合し、欠落・不一致はない。全定常ribbonの現行入力9 path・15 label/path対応をv0.34の出典本文と照合し、欠落・不一致はない。構成検査は入口・参照・文書構成の確認であり、数学的証明や一般消去算法の検証とは別である。

本ノートと認識モジュールの外部入力欄だけを更新し、現行 STATE、課題カード、主担当の補完incidence計算、TeX 本文、計算コードには介入しない。分類主担当は通常の再開時に必要な範囲で採用でき、外部入力の受領待ち・承認待ちを設ける必要はない。

[as31]: https://github.com/uedakazushi/as-decidability/tree/3b1f2f775fa0c12a7d656ff3c748d939fac11385
[as32]: https://github.com/uedakazushi/as-decidability/tree/19df9b1f64c76a69d38bda0ef9054c9b1369d360

[as34]: https://github.com/uedakazushi/as-decidability/tree/d3d434d000817c10f2a38c238a42b8c5c8517f64

[as35]: https://github.com/uedakazushi/as-decidability/tree/2eb174b56f8ca7f215183735797fbdc8e178419d
