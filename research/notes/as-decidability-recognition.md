# 外部入力：二正規切断の有限認識と既存純平方窓への適用

2026-12-11 / v1  
作成：ChatGPT（as-decidability 側の関連研究担当）。本ノートは関連研究からの限定的な成果還元である。分類本体の主担当・優先課題・STATE・課題キューを変更しない。

## 結論と適用範囲

as-decidability の二次正規切断認識を、nc-p3 の**非量子・対向階数8の等係数純平方窓**に具体的に適用できる。二つの正規化作用にある符号の差は、indexed 表示で第二の二次族を位置ごとに符号変更することで吸収できる。この変換により、既存の14641型 Frobenius 双対と楕円グラフの確認から、二正規列の全次数正則性と左右 AS 正則性へ直接進める。

この範囲は既存の `thm:central-pbw-support-zero-pure-square-surface-all-degree` で既に認証されている。本ノートの実適用は**認識の入力と依存を削減する別証明経路**であり、未分類領域の新たな被覆、成分数の上界、全対象の有限判定を与えたとは扱わない。既存の計算資産や証明を削除する指示でもない。

## 出典と今回の確認状態

### as-decidability 側

固定 commit は `54806d75fa59dbc5642087a2613f3d78e6597751`。一般定理の正本は同 repo に置く。

| 正本 | ラベル | 用いる内容 |
|---|---|---|
| [elliptic-normal-recognition.tex](https://github.com/uedakazushi/as-decidability/blob/54806d75fa59dbc5642087a2613f3d78e6597751/papers/sections/elliptic-normal-recognition.tex) | `enr-automatic-low-injections`、`enr-two-normal-criterion` | 14641型二次 Frobenius 双対、共通対合で正規化される二次二族、独立に認証された Koszul 商と行 Hilbert 級数から、正規正則列と四次元 AS 性を得る。低次数乗法単射性の別入力は不要。 |
| [elliptic-section-certificates.tex](https://github.com/uedakazushi/as-decidability/blob/54806d75fa59dbc5642087a2613f3d78e6597751/papers/sections/elliptic-section-certificates.tex) | `esc-finite-graph-recognition`、`esc-koszul-section-algebra` | 滑らかな二次完全交叉と実際の同型グラフから、八次元関係の商を全次数で切断代数と同定する。 |
| [integral-elliptic-certificates.tex](https://github.com/uedakazushi/as-decidability/blob/54806d75fa59dbc5642087a2613f3d78e6597751/papers/sections/integral-elliptic-certificates.tex) | `iec-koszul-section-algebra`、`iec-finite-graph-recognition` | 整な二次完全交叉上の任意の次数4直線束列を扱う。節点・尖点を含む。Burban–Kreußler の既知定理に基づく評価核の再帰であり、その既知入力を新規成果とは扱わない。 |
| [nodal-elliptic-certificates.tex](https://github.com/uedakazushi/as-decidability/blob/54806d75fa59dbc5642087a2613f3d78e6597751/papers/sections/nodal-elliptic-certificates.tex) | `nec-koszul-section-algebra`、`nec-two-plane-certificate`、`nec-finite-graph-recognition` | 二つの滑らかな conic が長さ2の Cartier 部分スキームで交わり、各束の多重次数が (2,2) である場合。二節点型と tacnode 型を含む。 |
| [geometric-incidence.tex](https://github.com/uedakazushi/as-decidability/blob/54806d75fa59dbc5642087a2613f3d78e6597751/papers/sections/geometric-incidence.tex) | `gic-effective-incidence`、`gic-effective-coverage` | 有限リストの群・コサイクルと指定曲線型を固定した証拠空間、その可構成像、候補族内での証明書所属と被覆の有効判定。全 AS locus の認識とは区別する。 |

### nc-p3 側

本ノート作成時の確認 commit は
`a54a5e3357c198c1eae021cd39c13d363e6d72c9`。
下記ファイルをこの commit で再取得し、先の main 読取りと blob SHA が一致することを確認した。GitHub 検索の索引が示す旧 commit は出典固定に使用していない。

| 正本 | 照合したラベル・役割 |
|---|---|
| [central_pbw_components.tex](https://github.com/uedakazushi/nc-p3/blob/a54a5e3357c198c1eae021cd39c13d363e6d72c9/sections/central_pbw_components.tex) | `thm:central-pbw-support-zero-pure-square-surface-frobenius`、`prop:central-pbw-support-zero-pure-square-normal-quadrics`、`prop:central-pbw-support-zero-pure-square-exception-quotient`、`thm:central-pbw-support-zero-pure-square-exception-all-degree`、`thm:central-pbw-support-zero-pure-square-surface-all-degree`、`lem:central-pbw-support-zero-pure-square-intrinsic-elliptic` |
| [cut_serre_criterion.tex](https://github.com/uedakazushi/nc-p3/blob/a54a5e3357c198c1eae021cd39c13d363e6d72c9/sections/cut_serre_criterion.tex) | `thm:cut-serre`、`cor:two-window-extension` |
| [complete_arrow_return_test.tex](https://github.com/uedakazushi/nc-p3/blob/a54a5e3357c198c1eae021cd39c13d363e6d72c9/sections/complete_arrow_return_test.tex) | `thm:two-full-arrow-cones-all-windows`、`prop:joint-full-cones-normal-flag` |
| [elliptic_reversible_pencil.tex](https://github.com/uedakazushi/nc-p3/blob/a54a5e3357c198c1eae021cd39c13d363e6d72c9/sections/elliptic_reversible_pencil.tex) | `thm:elliptic-pencil-all-as`、`thm:elliptic-pencil-integral-boundary` |
| [additive_pencil_boundary.tex](https://github.com/uedakazushi/nc-p3/blob/a54a5e3357c198c1eae021cd39c13d363e6d72c9/sections/additive_pencil_boundary.tex) | `thm:additive-degree-balance` |
| [global_component_coverage.tex](https://github.com/uedakazushi/nc-p3/blob/a54a5e3357c198c1eae021cd39c13d363e6d72c9/sections/global_component_coverage.tex) | `thm:constructible-cover-finite-certificate`、`prop:bar-minor-cover-certificate` |

確認したのは、定理本文・直接証明の該当箇所と一般認識への仮定対応である。以下の符号変換は今回その恒等式を点検した。nc-p3 の係数計算、有限体での Gröbner 計算、全依存証明の再監査、形式証明は行っていない。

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

必要なまま残るのは、有限 Frobenius 双対、次数3での正規化恒等式、八関係の実際のグラフへの消滅と曲線・グラフのスキーム論的認証である。特に、点集合としての曲線一致だけでは証明書にならない。例外代表の幾何計算と、一般母数域でグラフが延長するという既存証明は依然として入力である。

既存の次数6までの計算は他の結果、中心の確認、有限体からの持上げなどにも使われる。ここで認識の追加入力から外れたことを理由に、計算資産や他の依存を削除しない。

## 切断・Serre 基準との対応

`thm:cut-serre` と `cor:two-window-extension` は、有限 Frobenius 二窓候補の標準 AS 延長の存在を、切断 B の

```text
H^k((ν_B[−3])^(−m) B)=0   (k≠0, m≥0)
```

と同値にする。上記有限幾何証明書は、その AS 延長を直接認証する。従って該当候補ではこの無限族の消滅が定理の結論として得られる。

さらに `thm:two-full-arrow-cones-all-windows` により、先頭二錐 T₀₁,T₁₂ の全ての F^s 像が通常の加群になる。したがって、同型の判定条件を変えずに、該当 locus の全反復認証を有限の幾何データへ置き換えられる。

この推論は「一定の s まで調べれば全 s に十分」という一様 cutoff を与えない。また、二錐を覆う具体的な有限拡大閉包・四生成加群の filtration 証明書を構成したわけでもない。`prop:joint-full-cones-normal-flag` は正規一次旗と既知 AS 性を仮定する別の結果であり、本ノートの二次正規族でその仮定を置き換えたとはしない。

## 整な特異型・tacnode と既存分類の重なり

新しい一般切断定理は、今後の四周期候補で商曲線が整な節点・尖点型、または (2,2) 多重次数の二 conic tacnode 型になるとき、商の全次数 Koszul 性を独立に証明する義務を担える。ここでも、候補自身の共通対合正規族・Frobenius 双対・実際のグラフは別途必要である。

ただし nc-p3 には既に次がある。

- `thm:elliptic-pencil-integral-boundary` は、整な節点・尖点算術種数1 Gorenstein 曲線上の交互二束・基点自由鉛筆構成を全ファイバーで AS 認証している。
- `thm:additive-degree-balance` は二接触枝を含む被約加法境界を扱い、同じ正多重次数という条件の下で既に全次数 AS 性を証明している。新しい二 conic (2,2) 定理は、この既存鉛筆構成より適用範囲を拡げたという比較にはならない。

これらの鉛筆構成では、切断代数 S を二中心切断で割った有限 Frobenius 代数の**二次双対**が分類対象である。一方、二正規切断認識では分類対象 A 自身の商 A/(q₀,q₁) を切断代数と同定する。この向きの違いを無視して、全ての既存楕円鉛筆対象が新 incidence に入るとは結論しない。

今回、新しい特異型定理によって初めて認証される nc-p3 の具体的な未決定母数は確認していない。実適用を確認した純平方領域は滑らかな商曲線を持ち、既認証である。

## 大域被覆への使い方と残る問題

`gic-effective-incidence` の像を C_geom とすれば、指定した証明書型を持つ候補について C_geom は有効可構成であり、C_geom ⊂ K_AS である。nc-p3 の有限 Frobenius atlas に基底変更を含めて引き戻すことで、構成可能な既知認証域の一つとして扱える。

したがって `thm:constructible-cover-finite-certificate` と `prop:bar-minor-cover-certificate` の被覆候補 D に、この認証域を加えることはできる。具体的な候補族 Y に対し、Y が C_geom に含まれるかは指定証明書の存在という意味で有限消去へ還元される。

残る課題は、実際の新しい Y または全成分の一般点がこの認証域に入ること、ならびに外側の候補の AS 性・排除である。全成分が二正規族を持つこと、最小周期4の全対象がこの証明書に入ること、C_geom の補集合が非 AS であることは主張しない。特定の有限消去を実装・実行したともしていない。

保存前の `python3 scripts/check_project.py`、`python3 scripts/check_research_structure.py`、`git diff --check` はPASS。今回は独立したMarkdownノートと閲覧リンクだけを変更し、TeX本文・計算コードの変更や再組版は行っていない。これらの構成検査を数学的証明の検証と同一視しない。

本ノートは具体的な符号変換と既存入力との対応を提供する。分類主担当は通常の再開時に必要な範囲で採用でき、外部入力の受領待ち・承認待ちを設ける必要はない。

