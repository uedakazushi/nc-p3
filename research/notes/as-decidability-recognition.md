# 外部入力：逐次正規切断による有限認識と純平方窓への適用

2026-12-11 / v5

作成：ChatGPT（as-decidability 側の関連研究担当）。一般認識の正本と再現コードは as-decidability に置き、本ノートは nc-p3 への仮定対応と使える範囲を記す。分類本体の主担当・優先課題・STATE・課題キューは変更しない。

## 結論と適用範囲

有限周期の二次候補について、全二項係数型の有限 Frobenius 双対、各途中商における二次族の幅1正規性、および独立に認証した最終商の Koszul 性と標準 Hilbert 級数があれば、`snr-general-as-recognition` により**任意次元 d で全段の左右正則性・Koszul 性と ambient の左右 AS 正則性**が従う。四次元・二段の場合は、有限146410型 Frobenius 双対と H_C(t)=(1+t)²/(1−t)² を入力する。共通対合、正規化自己同型の事前入力、第二以降の元のambient正規性は不要である。

商の曲線が二次完全交叉で、実際の同型グラフが被約既約成分ごとの埋込み次数を保存するなら、商の全次数 Koszul 性を曲線型ごとに証明し直す必要もない。`uec-koszul-section-algebra` は非被約曲線を含む共通数値類の任意束列を扱う。さらに**非被約な二次完全交叉では成分次数保存は自動**である。被約枝では `rec-balance-square-test` の有限な層計算を使え、三成分を巡回する例は速いminor条件19/20と exact graph を満たしても非Koszulとなる。

具体的な既存適用は、nc-p3 の非量子・対向階数8の等係数純平方窓である。二つの正規化作用を共通化せず、既存の14641型 Frobenius 双対と楕円グラフから認証できる。既存の位置別符号変更による共通対合の表示も、有効な補助証明書として保持する。

四重直線商 S(δ) については、**逐次正規正則な二次二族による四次元AS持上げが存在する必要十分条件は、全δᵢが等しいこと**である。任意の両側無限列を扱い、δ、持上げの関係表示、切断列のいずれにも周期性を仮定しない。固定平方空間への横断性も仮定せず、有限双対と逆順の双対正規二切断から純二変数関係が一本であることを自動的に得て、三次剛性へ接続する。四周期では商自身の二移動周期条件 P₊∪P₋ より強い完全な存在判定となる。ただし、二次核が逐次正規列を持つとは仮定しない任意のAS持上げ全体は未分類である。

純平方領域は既存の `thm:central-pbw-support-zero-pure-square-surface-all-degree` で既に認証されている。本ノートは一般の商認証と既存領域の証明義務を削減するものであり、nc-p3 の具体的な未決定母数を新たに AS 認証したこと、全対象を被覆したこと、既存の証明・計算資産を不要にしたことは主張しない。

## 出典と確認状態

### as-decidability 側

以下は [as-decidability の固定 commit][as28] における相対 path と定理ラベルである。一般定理の証明、外部文献の照合、再現コードは同 repo を正本とする。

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
| `code/verify_balanced_curve_certificates.py` | 具体模型の厳密再現コード | 非被約入力のグラフ、非定常係数の二次重なり、次数を交換する exact graph と二次双対の有限次数計算。一般切断定理や一般消去算法の実装とは区別する。 |
| `code/verify_sequential_normal_recognition.py`、`code/verify_unbalanced_cycle_obstructions.py`、`code/verify_fourfold_normal_lifts.py` | 各具体例の厳密再現コード | Jordan例の普遍恒等式・全対合と有理数上の混合核、三成分例の全minorと最初のKoszul障害、四重直線商の周期条件と横断 chart の普遍三次恒等式。定理の全次数の証明と有限計算を区別する。 |
| `code/verify_fourfold_dual_normal_obstruction.py`、`code/verify_fourfold_binary_rigidity.py` | 四重直線の射影・剛性・交代AS族の厳密再現コード | 双対射影と符号変換、重根を含む正規商の例、階数公式、交代族の重なりと双対対合を検算する。全位置の零の伝播・全次数の存在判定は数学的証明による。 |

外部入力は D. Hernández Ruipérez, A. C. López Martín, D. Sánchez Gómez, C. Tejero Prieto, *Moduli Spaces of Semistable Sheaves on Singular Genus One Curves*, IMRN 2009, no. 23, 4428–4462, [arXiv:0806.2034v2](https://arxiv.org/abs/0806.2034v2), [DOI:10.1093/imrn/rnp094](https://doi.org/10.1093/imrn/rnp094)（HRLST09）の Proposition 1.13 と Theorem 1.20 である。対角イデアルによる Fourier–Mukai 変換の WIT 条件と Simpson 半安定性保存を用いる。任意束列の切断代数の Koszul 性はこの既知定理から導く系であり、HRLST09 自体の定理文とは区別する。一次資料の適用仮定の確認先は as-decidability の `research/LITERATURE.md` と上記一般切断節であり、この系および具体反例の新規性は未確認である。

逐次認識の左右深さには、K. Ajitabh, S. P. Smith, J. J. Zhang, *Injective resolutions of some regular rings*, J. Pure Appl. Algebra 140 (1999), 1–21, [原著PDF](https://sites.math.washington.edu/~smith/Research/ASZ2.pdf), Lemmas 1.1–1.2 のRees変環原理を用いる。出典の `snr-normal-depth-two` は必要な片側捩りを明記し、Noether性を使わない形で直接証明している。

### nc-p3 側

確認対象の main は `628f21fedbb199a78334011e4e4744482129dbbf`（数学版1922）。AGENTS、研究方針、`scripts/research_context.py status` を確認した。既存適用の証明位置は以下の固定版を参照する。分類主担当は有限辺の補完incidenceとW/Bの成分比較を継続中であり、そのSTATE・課題・計算には介入していない。

| 正本 | 照合したラベル・役割 |
|---|---|
| [central_pbw_components.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/central_pbw_components.tex) | `thm:central-pbw-support-zero-pure-square-surface-frobenius`、`prop:central-pbw-support-zero-pure-square-normal-quadrics`、`prop:central-pbw-support-zero-pure-square-exception-quotient`、`thm:central-pbw-support-zero-pure-square-exception-all-degree`、`thm:central-pbw-support-zero-pure-square-surface-all-degree`、`lem:central-pbw-support-zero-pure-square-intrinsic-elliptic` |
| [cut_serre_criterion.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/cut_serre_criterion.tex) | `thm:cut-serre`、`cor:two-window-extension` |
| [complete_arrow_return_test.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/complete_arrow_return_test.tex) | `thm:two-full-arrow-cones-all-windows`、`prop:joint-full-cones-normal-flag` |
| [elliptic_reversible_pencil.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/elliptic_reversible_pencil.tex) | `thm:elliptic-pencil-all-as`、`thm:elliptic-pencil-integral-boundary`、`prop:elliptic-pencil-polygons`、`cor:elliptic-polygon-degree-balance` |
| [additive_pencil_boundary.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/additive_pencil_boundary.tex) | `thm:additive-degree-balance`、`cor:reduced-quartic-conductor` |
| [global_component_coverage.tex](https://github.com/uedakazushi/nc-p3/blob/30fb6a09fdd2931a20f8bc82616e7df86d001efb/sections/global_component_coverage.tex) | `thm:constructible-cover-finite-certificate`、`prop:bar-minor-cover-certificate` |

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

## 四重直線商：全逐次正規正則持上げの存在域

### 正確な結論と有限認識への適用

任意の両側無限列 δ=(δᵢ) に対し、標準八関係

```text
xx, yy, xy−yx, xw−wx, yw−wy, xz−zx, yz−zy, zw−wz+δᵢxy
```

を持つ二次Z代数を S(δ) とする。`fdno-complete-normal-lift-locus` は、四次元二項係数型AS正則 A と左右正則な逐次正規二次族 q₀,q₁ によって A/(q₀,q₁)≅S(δ) と表せることが、**全δᵢが等しいことと同値**であると証明する。δ、持上げの関係表示、切断族のどれにも周期性を仮定しない。指定平方対への横断性や、最初の正規化によるpencil保存も不要である。

四周期の有限認識入力については `fdno-finite-recognition-locus` が直接使える。全位置の146410型Frobenius双対、A上のq₀と第一の商上のq̄₁の幅1正規性、実際の商 A/(q₀,q₁)≅S(δ) を満たす四周期候補が存在するための必要十分条件は

$$
\delta_0=\delta_1=\delta_2=\delta_3
$$

である。低次数単射性・正規化自己同型・全次数正則性を入力に加えない。全 S(δ) の独立なKoszul認証と標準級数を一般認識定理へ渡せるので、この有限入力だけから列の正則性とambientのAS性を回復できる。十分性は `fnl-naive-as-locus` の一定係数Ore模型と二中心正則切断 x²,y² が与える。

### 双対射影が二変数関係を一本にする

Qᵢを八関係の空間、Uᵢ=span{xᵢ,yᵢ}、Tᵢ=Qᵢ∩(Uᵢ⊗Uᵢ₊₁)=span{x²,y²,xy−yx} と置く。六次元 Rᵢ⊂Qᵢ を持つ候補の二次双対を E=A! とする。`fdno-normal-lift-binary-rank` は、各切断がその段で非零・幅1正規・幅1左右単射であり、Eの各行が十分大きな幅で零なら、全位置で

$$
\dim(R_i\cap T_i)=1,
\qquad \operatorname{rank}(R_i\longrightarrow Q_i/T_i)=5
$$

となることを与える。この補題の入力には、元のAのAS性、Frobenius性、整域性、Noether性、全次数正則性、周期性を要しない。有限周期の場合、Eの有限性は折り畳みが有限次元であるという条件でよい。

要点は双対の逆順二正規列を二変数量子平面へ写すことである。D=S(δ)! を W,Z で割った P は XY+YX=0 の平面であり、Xᵢ↦sᵢ、Yᵢ↦(−1)ⁱtᵢ により可換多項式環 k[s,t] のindexed表示と同型になる。第一の正規族の像は全零か、全位置で共通の二次式 F に比例する。非零の場合の一切断商 k[s,t]/F には、Fの因子でない一次式の正則性から左右socleがない。第二の像が一位置で零なら、幅1正規性により零が全位置へ伝播し、無限次元の一切断商がEの商として残って矛盾する。従って二つの射影は各位置で独立であり、次数二の制限写像 Qᵢ*→Tᵢ* の階数公式から上記の結論を得る。正規化が射影核を保つことは仮定しない。

### rank 5 の層では商の係数が一定になる

`fbr-rank-five-rigidity` は、全位置の dim(Rᵢ∩Tᵢ)=1、dim Aᵢ,ᵢ₊₃=20、A!ᵢ,ᵢ₊₅=0 からδの定常性を与える。ここでも周期性・正規性・Frobenius性は仮定しない。w,zの個数による重み濾過で、隣接する二変数関係の直線が異なれば三次元数が高々19になることを使い、その直線を一定にする。純平方の関係は双対の次数五消滅と両立しない。その後、三次の交換恒等式から四つの混合補正が一定となり、残る関係 zw−wz=Fᵢ に曲率式が課される。

二変数関係の交代成分が非零ならFᵢも一定になる。対称rank2の場合には

$$
F_i=F_{\mathrm{st}}+(-1)^i h,
\qquad h\in k\,\overline{xy-yx}
$$

という交代成分だけが残り得る。しかしこの方向は可換商 S(δ) で消えるため、δを変えない。可換型に一見残る等差変動も、混合導分の曲率係数の比較で零となる。この直接計算によって周期平均は不要になり、任意の両側列を扱える。

指定平方空間 Kᵢ=span{x²,y²} に対する旧横断条件 Qᵢ=Rᵢ⊕Kᵢ は、この二変数条件より強い。旧 `fnl-transverse-rigidity` は有限周期の横断chartで三次元数20だけから全係数定常性を得る有効な結果として保持する。今回の双対射影は、この横断性を全AS対象から導くのではなく、逐次正規切断を持つ対象に必要な弱いrank 5 条件を自動的に与える。

### 交代する関係表示のAS例と残る範囲

対称rank2の場合に全関係係数の定常性までは強められない。`fbr-alternating-as-family` は任意の d,η に対し

$$
x^2-y^2=0,\qquad [x,w]=[y,w]=[x,z]=[y,z]=0,
$$

$$
zw-wz=-\frac d2(xy+yx)+(-1)^i\eta(xy-yx)
$$

という二周期表示が標準AS代数を定め、q₀=x²、q₁=xy−yx が正規正則列で、商が S(d,d,d,d) になることを証明する。PBW基底、146410型双対の完全対合、切断の正則性を正本で確認する。η≠0なら指定表示の係数は交代するが、最小indexed周期が2であるとは主張しない。

d=η=0 は既存の非横断例 `fnl-nontransverse-example` である。u=(x+y)/2、v=(x−y)/2 により uv=−vu の量子平面と k[w,z] の積となり、q₀=u²+v²、q₁=−4uv である。第一の商は k[v,w,z] 上の基底1,uを持ち、u²=−v²から第二の元の正則性も従う。x²−y²∈R∩K なので旧横断条件は満たさないが、今回のrank 5 条件は満たす。この例の存在により、全係数定常化と商δの定常化を区別する必要がある。

**未分類なのは、二次核が逐次正規列を持つとは限らない任意のAS持上げ全体である。** 一般AS代数の整域性やnc-p3の全純テンソル排除を、この存在判定の入力には使っていない。任意の二次商への自動適用、全AS成分での二正規族の存在、全indexed同型類の分類も結論しない。

この残余にも `fdno-linear-zero-divisor-obstruction` の必要条件がある。標数零の代数閉体上で、δが非定常な任意の標準AS持上げは、ある位置で dim(Rᵢ∩Tᵢ)≥2 となる。この射影的な直線は、Tᵢ内の純テンソルの二次曲線 ab+g²=0 と交わるため、非零一次矢 u∈Uᵢ、v∈Uᵢ₊₁ で uv=0 となるものが必ず存在する。従って未解決の非正規持上げは一次零因子を持つ層に限られる。これはAS性一般から整域性や一次零因子の不存在を仮定した排除ではなく、その残余層の存在を否定するものでもない。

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

を与える。最後の正規正則切断 q について a q=qσ(a) に a=q を代入して約せば σ(qᵢ)=qᵢ₊₂ となり、最終商へ二移動同型が降りる（`snr-final-quotient-period`）。最初のq₀の正規化がpencilを保たないJordan例でもこの必要条件は有効である。

今回の対角条件は、この商の周期条件より厳しい。例えば (1,2,1,2) と (1,2,−1,−2) は二平面上にあるが、非横断も含む逐次正規正則AS持上げを持たない。商S(δ)自身のKoszul性・exact graphは全δで成り立つため、商の良性から持上げの存在を推論できない。nc-p3では、四重直線商を持つ候補について二正規切断の認識を試す際、対角外をその認識経路の全体から排除できる。正規列を指定しない候補そのものの非AS性へは読み替えない。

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

数学的な確認は、四重直線の双対射影、重根を含む一切断商の左右socle消滅、全位置への零の伝播、純二変数関係の階数公式、rank 5 の重み濾過と曲率式、周期性を仮定しない全存在判定への接続の論理点検である。一般dの逐次認識、最終商の二移動周期、共通数値類の一般切断定理、非被約枝の次数保存、平方判定、二・三成分の非Koszul障害、純平方の既存適用と符号変換も保持する。HRLST09、Rees補題、双対化とKoszul降下の原典確認、およびas-decidabilityの具体模型の厳密計算は、同 repo の `research/LITERATURE.md`、`research/VALIDATION.md`、再現コードに分けて記録する。nc-p3 側では新しい係数計算、全依存監査、形式証明、TeX 本文の変更や再組版はしていない。一般AS窓の純テンソル排除には依存せず、その長い分類証明を今回再監査したともしていない。新規性は未確認である。

本ノートの構成検査として `python3 scripts/check_project.py`、`python3 scripts/check_research_structure.py`、`git diff --check` はPASS。これは入口・参照・文書構成の確認であり、数学的証明や一般消去算法の検証とは別である。

本ノートと認識モジュールの外部入力欄だけを更新し、現行 STATE、課題カード、主担当の補完incidence計算、TeX 本文、計算コードには介入しない。分類主担当は通常の再開時に必要な範囲で採用でき、外部入力の受領待ち・承認待ちを設ける必要はない。

[as28]: https://github.com/uedakazushi/as-decidability/tree/8bd589147e462f8c62c50896f090be4cd614531f
