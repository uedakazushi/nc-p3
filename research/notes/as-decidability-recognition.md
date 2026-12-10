# 外部入力：共通数値類の切断認識と純平方窓の別証明

2026-12-11 / v2

作成：ChatGPT（as-decidability 側の関連研究担当）。一般認識の正本と再現コードは as-decidability に置き、本ノートは nc-p3 への仮定対応と使える範囲を記す。分類本体の主担当・優先課題・STATE・課題キューは変更しない。

## 結論と適用範囲

商の曲線が二次完全交叉で、実際の同型グラフが**被約既約成分ごとの埋込み次数を保存する**なら、商の全次数 Koszul 性を曲線型ごとに証明し直す必要はない。as-decidability の `uec-koszul-section-algebra` は非被約曲線を含む共通数値類の任意束列を扱い、`rec-balance-square-test` はその次数保存を被約グラフ上の有限な層計算に置き換える。二正規切断の有限 incidence `gic-effective-incidence` は、この入力を任意の二次完全交叉について使う。

具体的な既存適用は、nc-p3 の**非量子・対向階数8の等係数純平方窓**である。第二の二次族を位置ごとに符号変更すれば二つの正規化作用が共通化し、既存の14641型 Frobenius 双対と楕円グラフから、二正規列の全次数正則性と左右 AS 正則性へ進める。以下にこの別証明を保持する。

純平方領域は既存の `thm:central-pbw-support-zero-pure-square-surface-all-degree` で既に認証されている。今回の還元は**一般の商認証と既存領域の証明義務を削減する**ものであり、nc-p3 の具体的な未決定母数を新たに AS 認証したこと、全対象を被覆したこと、既存の証明・計算資産を不要にしたことは主張しない。共通数値類の仮定を外すと exact graph でも非Koszulとなる具体例があるため、この仮定は明示して使う。

## 出典と確認状態

### as-decidability 側

以下は [as-decidability の固定 commit][as25] における相対 path と定理ラベルである。一般定理の証明、外部文献の照合、再現コードは同 repo を正本とする。

| 正本の path | ラベル | 用いる内容 |
|---|---|---|
| `papers/sections/elliptic-normal-recognition.tex` | `enr-automatic-low-injections`、`enr-two-normal-criterion` | 14641型二次 Frobenius 双対、共通対合で正規化される二次二族、独立に認証された Koszul 商と行 Hilbert 級数から、正規正則列と四次元 AS 性を得る。低次数乗法単射性の別入力は不要。 |
| `papers/sections/uniform-elliptic-certificates.tex` | `uec-koszul-section-algebra`、`uec-evaluation-recursion` | 種数一 Gorenstein 曲線上の共通数値類の任意束列。非被約も含み、二次・左右 Koszul 性と全最小線型分解を与える。 |
| `papers/sections/reduced-elliptic-certificates.tex` | `rec-koszul-section-algebra`、`rec-balance-square-test`、`rec-support-incidence` | 被約の場合の評価核 filtration による別証明と、全二次完全交叉での成分次数保存の有限判定。 |
| `papers/sections/geometric-incidence.tex` | `gic-effective-incidence`、`gic-effective-coverage`、`gic-unbalanced-exact-graph` | 有限群・コサイクルの有限リスト、任意の二次完全交叉、全同型グラフと次数保存を持つ証拠空間、その有効可構成像。次数保存を外した非Koszul反例も記す。 |
| `code/verify_balanced_curve_certificates.py` | 具体模型の厳密再現コード | 非被約入力のグラフ、非定常係数の二次重なり、次数を交換する exact graph と二次双対の有限次数計算。一般切断定理や一般消去算法の実装とは区別する。 |

外部入力は D. Hernández Ruipérez, A. C. López Martín, D. Sánchez Gómez, C. Tejero Prieto, *Moduli Spaces of Semistable Sheaves on Singular Genus One Curves*, IMRN 2009, no. 23, 4428–4462, [arXiv:0806.2034v2](https://arxiv.org/abs/0806.2034v2), [DOI:10.1093/imrn/rnp094](https://doi.org/10.1093/imrn/rnp094)（HRLST09）の Proposition 1.13 と Theorem 1.20 である。対角イデアルによる Fourier–Mukai 変換の WIT 条件と Simpson 半安定性保存を用いる。任意束列の切断代数の Koszul 性はこの既知定理から導く系であり、HRLST09 自体の定理文とは区別する。一次資料の適用仮定の確認先は as-decidability の `research/LITERATURE.md` と上記一般切断節であり、この系および具体反例の新規性は未確認である。

### nc-p3 側

確認対象の main は `30fb6a09fdd2931a20f8bc82616e7df86d001efb`（数学版1902）。AGENTS、研究方針、現行 STATE の入口を確認した。下記ファイルは既存の論理点検時の版と blob が同じであることを照合した。環状・加法境界の評価核 filtration は該当する証明を読み直した。

| 正本 | 照合したラベル・役割 |
|---|---|
| [central_pbw_components.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/central_pbw_components.tex) | `thm:central-pbw-support-zero-pure-square-surface-frobenius`、`prop:central-pbw-support-zero-pure-square-normal-quadrics`、`prop:central-pbw-support-zero-pure-square-exception-quotient`、`thm:central-pbw-support-zero-pure-square-exception-all-degree`、`thm:central-pbw-support-zero-pure-square-surface-all-degree`、`lem:central-pbw-support-zero-pure-square-intrinsic-elliptic` |
| [cut_serre_criterion.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/cut_serre_criterion.tex) | `thm:cut-serre`、`cor:two-window-extension` |
| [complete_arrow_return_test.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/complete_arrow_return_test.tex) | `thm:two-full-arrow-cones-all-windows`、`prop:joint-full-cones-normal-flag` |
| [elliptic_reversible_pencil.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/elliptic_reversible_pencil.tex) | `thm:elliptic-pencil-all-as`、`thm:elliptic-pencil-integral-boundary`、`prop:elliptic-pencil-polygons`、`cor:elliptic-polygon-degree-balance` |
| [additive_pencil_boundary.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/additive_pencil_boundary.tex) | `thm:additive-degree-balance`、`cor:reduced-quartic-conductor` |
| [global_component_coverage.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/global_component_coverage.tex) | `thm:constructible-cover-finite-certificate`、`prop:bar-minor-cover-certificate` |

確認済みの数学的入力は、定理本文・直接証明の該当箇所と一般認識への仮定対応である。保持する純平方の符号変換、共通数値類から評価核の帰納が閉じること、次数保存の平方判定、下記反例の支持部分空間による論証を点検した。nc-p3 の全係数計算・全依存証明の再監査や形式証明は行っていない。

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

任意の (2,2) 完全交叉 E⊂P³ は、被約性によらず随伴公式と構造層の Koszul 列から上の曲線条件を満たし、H=O_E(1) の次数は四である。従って、商の曲線型を node、cusp、tacnode、複数成分、ribbon、さらに他の非被約型へ分けて、それぞれに全 syzygy の消滅を証明する義務は、この一般定理へ置き換えられる。曲線・グラフの実際の定義式と成分次数保存は依然として必要である。

## 成分次数保存を有限に検査する

八双線型関係の零スキームが τ:E→E′ の同型グラフ Γ であることを、**元の非被約スキームについて**認証する。その上で F=Γ_red、B=O(−2,2)|_F と置くと、`rec-balance-square-test` は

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

この検査には被約台を表す有限 incidence を使える。非被約な四次完全交叉の被約台は次数三以下で、相異なる直線と滑らかな二次曲線の有限型の候補で尽くされる。候補 F の根基イデアルを成分のイデアルの交叉で作り、四標準 affine chart で I_E⊂I_F と I_F⁴⊂I_E を課すと、F=E_red を正確に認識できる。指数四は generic Artin length≤4 と O_E の純性から従う。被約枝は Jacobian の特異部分が射影次元零以下である条件で認識する。有限層上のコホモロジーと評価写像を計算して補助変数を消去するため、成分を全 fiber であらかじめ標識する必要はない。

被約化はこの次数検査に限って用いる。グラフの認識を被約台上だけで済ませることや、全族を一度だけ被約化して各 fiber の被約化と同一視することは認証にならない。被約台の候補の交叉イデアルも、各 fiber で正しくなる comprehensive Gröbner 分割を用いる。

## exact graph だけでは足りない具体反例

二本の P¹ のそれぞれの零点と無限遠点を貼り合わせた曲線 E 上で、節点の貼合せ係数を一とし、多重次数 (1,3) の L と (3,1) の M を交互に並べる。両完全線型系の像は

$$
E_*=V(x_2^2-x_0x_3,\ x_3^2-x_1x_2)\subset\mathbb P^3
$$

で、直線成分と有理正規三次曲線成分が交換される。二積の八次元の核が定める双線型零スキームは、両射影の全四 chart でこの同型の exact graph になる。四次 minor の線型包は18次元で、CI イデアルの四次部分の19次元とは異なる。この例は exact graph の条件と、速い四次階数19の十分条件も区別する。

それでも交互切断代数 S は非Koszulである。各位置で次数三の成分上だけに支持され、両節点で消える切断の空間 Uᵢ は二次元である。隣接する位置では支持成分が異なるため UᵢUᵢ₊₁=0。従って二次双対から、各隣接矢空間が Uᵢ* の二次元で、関係を持たない自由 Z-代数への全射がある。双対の長さ n の成分次元は少なくとも 2ⁿ となる。

一方、S の各正長成分は非負多重次数の消滅から dim Sᵢ,ᵢ₊ₙ=4n を持つ。Koszul であれば二次性と Euler 等式により双対も dim Sᵢ,ᵢ₊ₙ^!=4n となるが、n=5 で 32>20 となり矛盾する。この論証は S の全関係の二次生成を先に仮定しない。

as-decidability 側の有理数上の厳密計算では、二次提示の次数0〜4の次元が (1,4,8,12,16)、二次双対が (1,4,8,12,25) であり、次数四の時点でも Koszul の要求16との差9を検出する。K=M⊗L⁻¹ の多重次数は (2,−2)、H⁰(K²) は三次元で負次数成分上では全て零なので、平方判定も正しく不均衡を検出する。

この例は「総次数四と exact graph があれば商は Koszul」という一般化を反証する。**次数保存しない全ての束列が非Koszulであるとは主張しない。** また、別途の正則性の入力なしに、この商から ambient の非AS性を推論しない。反例の正本と全データは `gic-unbalanced-exact-graph` と上記再現コードに置く。

## 具体的適用：純平方の二つの正規化作用を共通化する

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

一般認識の共通自己同型条件は、次数付き表示で二つの符号を同一視するだけでは満たされない。四周期に折り畳んだ indexed 表示を使い、X_{j,i} を位置 i から i+1 の j 番目の矢として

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

以上により `enr-automatic-low-injections` が適用でき、q₀,q₁ の左右正規正則性と A の標準14641型 Koszul・左右 AS 正則性が従う。ここではコサイクル捩りを使わず、`gic-effective-incidence` の群リストには自明群だけで足りる。

## 減る証明義務と残る入力

この経路で新たに仮定・計算する必要がなくなるのは、次の項目である。

- Q₀ と Q₁ mod Q₀ の出力次数6までの左右乗法単射性。
- A と途中商の次数4・5・6の Hilbert 数を、正規性の全次数化のための追加入力として別々に確認すること。
- この対象の認証に限れば、二段のコサイクル中心化、双対中心元、零化加群の Hilbert 級数比較による既存 `exception-all-degree` の後半の議論。
- 下記 Serre 判定のために、全反復を一つずつ計算すること。

必要なまま残るのは、有限 Frobenius 双対、次数3での正規化恒等式、八関係の実際のグラフへの消滅と曲線・グラフのスキーム論的認証である。この純平方領域の商曲線は滑らかで一成分なので、一般定理の成分次数保存は総次数四から自動的に満たされる。特に、点集合としての曲線一致だけでは証明書にならない。例外代表の幾何計算と、一般母数域でグラフが延長するという既存証明は依然として入力である。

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

1. 独立な二次二族、共通対合による次数三の正規化恒等式、対合による二族の不変性。
2. 指定した有限リスト内の有限群次数付けと実際のコサイクル捩り。自明群を含めてよい。
3. 各位置の任意の二次完全交叉と、八関係による全八方向のスキーム論的同型グラフ。
4. 各グラフについて上記の成分次数保存の有限条件。

この入力から商の二次・左右 Koszul 性と行 Hilbert 級数が得られ、`enr-automatic-low-injections` によって二正規族の左右正則性と ambient の標準 AS 性へ進む。商曲線の型ごとの全次数証明、A と途中商の低次数単射性の追加検算は、この認証経路では独立の義務でなくなる。有限 Frobenius 性、二正規族・共通対合の存在、実際のグラフ、次数保存は残る。

像を C_geom とすれば、C_geom は有効可構成で C_geom⊂K_AS である。nc-p3 の有限 Frobenius atlas に基底変更を含めて引き戻し、`thm:constructible-cover-finite-certificate` と `prop:bar-minor-cover-certificate` の被覆候補 D に加えられる。具体的な候補族 Y について Y⊂C_geom かどうかは、指定証明書の存在という意味で有限消去に帰着する。

残るのは、新しい Y または全成分の一般点でその入力を構成することと、認証域の外側の AS 性・排除である。全成分での二正規族の存在、有限群リストの十分性、最小周期四の全対象被覆、C_geom の補集合の非AS性は結論しない。一般消去算法全体や新しい nc-p3 母数族への消去を実装・実行したともしていない。

## 検証状態と利用方法

数学的な確認は、一般定理への仮定対応、保持する符号恒等式、次数保存判定の証明、反例の支持部分空間による非Koszul論証の読解である。HRLST09 の原典確認と as-decidability の具体模型の有理数上の計算は、同 repo の `research/LITERATURE.md`、`research/VALIDATION.md`、再現コードに分けて記録する。nc-p3 側では新しい係数計算、全依存監査、形式証明、TeX 本文の変更や再組版はしていない。新規性は未確認である。

本ノートの構成検査として `python3 scripts/check_project.py`、`python3 scripts/check_research_structure.py`、`git diff --check` はPASS。これは入口・参照・文書構成の確認であり、数学的証明や一般消去算法の検証とは別である。

本ノートと認識モジュールの閲覧リンクだけを更新し、現行 STATE、課題カード、主担当の残余階数計算、TeX 本文、計算コードには介入しない。分類主担当は通常の再開時に必要な範囲で採用でき、外部入力の受領待ち・承認待ちを設ける必要はない。

[as25]: https://github.com/uedakazushi/as-decidability/tree/aa7043117bb239e1bd00b6a823496591e6e9b600
