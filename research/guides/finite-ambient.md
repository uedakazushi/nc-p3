# 有限部分の二成分と全開集合の十七成分

[論証](../../sections/finite_frobenius_ambient.tex)の対象は二隣接切断階数6、
標準有限Frobenius条件と各側の評価階数下界3を課す開集合。
正次元の辺を持つ部分は既にASである。有限部分には非AS点もあり、
それらを含めた局所環を決める。一般点が非ASである余分な成分の可能性を扱うため、
既知のAS成分で一般点が被約二十点であることだけでは足りない。

## 入力の使い分け

下の出力の各節は根、内部節点数、外部参照名数、内部ファイル数で始まる。
各行の先頭が参照先、残りは範囲内の参照元。
記号の違う同じ定理の入力や、周辺文脈から補った候補も含めてある。

* 平面型では非ASなら全中央支持4で、二次初期式がない接平面は固定旗からASになる。
  したがって追加成分では一般の反対核に関する系も、四次経路次元35からの
  [射影次元73の上界](finite-tangent-pencil.md)も使わない。純関係の排除、二元三次と長さの計算は残す。
* 重複印では有限部分の次元下界を使い、一般安定群の主張は使わない。
  AS成分用の曲線状性の代わりに、直前の平面型の議論で全局所環の曲線状性を得る。
  有限平坦性、点列、四移動、反対積の階数は有限窓で成立する。
  [局所主イデアルの定理](finite-principal-trisecant.md)で共通の長さ三の切断が排除される。
  本文の [二つのスクロール](opposite-trisecant.md) の系でも同じ切断長の上界を得る。
  反対積の小さい支持と二次式の支持長6は同じ証明の冒頭で足りる。
  接方向からの係数は上の二元三次と同様に隣接六式で計算する。
* 二印では被約性を前段から受け取る。平方の随伴、切断対合、交換子、四点の非共線性、
  四移動は有限完全交叉と有限窓の条件で成立する。前段と同じ切断長の上界が使える。
  四次補完の計算と隣接復元には [一辺での剛性](finite-edge-rigidity.md)も使える。
  線射影の節名は位置の参照である。[二辺の射影](finite-two-mark-sharp-projection.md)は二つの積と三本の非不変性だけを使う。
  一組解と反対射影の上界は辺の支持と行列の線型条件を使う。Walsh例の二定理は既知成分の特定だけに使う。

外部参照抽出では明記されない仮定を検出できない。
上の入力を使い分ける論拠、有限の点対応の用途、各段の上界の証明は原稿を参照する。
非ASでの余因子曲線の例と矛盾しない。有限部分の交叉での局所環は
二軸のAS側と非AS側で別々に証明済みであり、両方を使う。

## 再現

[依存の抽出](dihedral-recovery.md)の Python 部分の先頭から
`canonical,records,members,meta,cites,files,scripts,internal,expansion,ctx=index(ROOT)`
の行までを /tmp/routes.py に入れ、以下を続ける。
リポジトリ直下で `PYTHONPATH=scripts python3 -P /tmp/routes.py` を実行する。
冒頭の全体数の次に下記の出力を得る。数値の検査は整数の次元計算のみ。
補完と局所環に関わる計算の対象範囲は [補足検証](proof-links.md) を参照する。

```python
def side(k):
 f=paths.get(k,'')
 if f in ('finite_curvilinear_contractions','finite_long_site','finite_generic_reduced','double_site_constants'):return 'C'
 if f.startswith('finite_two_mark_') or f=='finite_two_simple_marks':return 'T'
 if f in ('finite_projected_plane_cycle','plane_kernel_incidence'):return 'P'
 return ''
for k0 in ['thm:finite-noncurvilinear-bound','thm:finite-generic-reduced','thm:two-mark-walsh-only']:
 todo=[k0];seen=set();out=collections.defaultdict(set)
 while todo:
  k=todo.pop()
  if k in seen:continue
  seen.add(k)
  for x in meta[k]|cites[k]|expansion[k]|link[k]|set(ctx.get(k,{}).get('statement_refs',[])):
   if side(x)==side(k0):todo.append(x)
   else:out[x].add(k)
 print(k0,len(seen),len(out),len(set(paths[k] for k in seen)))
 for v in sorted(out):print(v,' '.join(sorted(out[v])))
 assert (len(seen),len(out),len(set(paths[k] for k in seen)))==dict(P=(11,5,2),C=(69,12,4),T=(268,21,70))[side(k0)]
 assert not {'thm:finite-nineteen-excluded','thm:finite-generic-edge-stabilizer'} & out.keys()
 if side(k0)=='P':assert 'cor:finite-tangent-direct' in out
 else:assert 'thm:principal-trisecant' in out
for delta in [0,1]:assert 18+delta+60-4-delta==21+3+60-10==74<75
assert 75-4*5-3==52 and 52-8-8-12==24 and 53-8-12==33
assert 24<16+9<75-60+11==26
assert 156-(100-20)==76 and 156-(100-19)==75 and 77-3==74
print('dimension checks passed')
```

```text
thm:finite-noncurvilinear-bound 11 5 2
cor:finite-generic-no-opposite-zero thm:finite-noncurvilinear-bound
cor:finite-tangent-direct thm:finite-noncurvilinear-bound
thm:finite-cubic-separators thm:plane-joint-dimension
thm:tangent-binary-cubic lem:plane-triple-coefficients prop:plane-cycle-equations thm:finite-noncurvilinear-bound thm:plane-joint-dimension
thm:tangent-binary-length lem:plane-cycle-simultaneous
thm:finite-generic-reduced 69 12 4
cor:finite-as-minimal-component-unique cor:curve-contraction-dimension
cor:finite-edge-point-sequences lem:double-site-deform
cor:finite-generic-no-opposite-zero cor:curve-contraction-dimension
cor:finite-no-four-on-line prop:double-site-paired-lines
lem:finite-flat-conormals lem:double-site-deform
lem:scroll-small-support prop:double-site-paired-lines thm:curve-contraction-intersection
thm:finite-cubic-separators lem:double-site-deform
thm:finite-generic-curvilinear cor:curve-contraction-dimension prop:curve-contraction-parameters prop:long-site-jet thm:curve-contraction-intersection
thm:opposite-no-rank-two-socle thm:double-site-opposite-pair
thm:opposite-square-seven-gap thm:double-site-opposite-pair
thm:principal-trisecant cor:curve-contraction-dimension prop:double-site-paired-lines prop:long-site-jet thm:curve-contraction-intersection
thm:tangent-binary-cubic prop:curve-contraction-parameters
thm:two-mark-walsh-only 268 21 70
FINITE-CUBIC-SEPARATORS cor:two-simple-marks-exist thm:two-mark-line-triangle thm:two-mark-trisecant
FINITE-POINT-SQUARE-CHART thm:two-mark-trisecant
MARKED-POINT-COMMUTATORS lem:two-mark-localized-edge lem:two-mark-reverse-kernel lem:two-mark-seven-equations prop:two-mark-edge-defect thm:two-mark-trisecant thm:two-mark-zero-constant thm:two-simple-block-products
cor:finite-as-minimal-component-unique thm:two-mark-walsh-only
cor:finite-no-four-on-line cor:two-mark-triangle-parity
lem:edge-support-lines lem:two-mark-adjacent-base lem:two-mark-opposite-recovery
lem:opposite-image-bound thm:two-mark-four-trisecants
lem:two-mark-joint-poles lem:two-mark-pole-contact
marked_completion_quartic_kernel_defect cor:two-mark-polar-rank
prop:marked-completion-quartic-obstruction lem:two-mark-adjacent-recovery
sec:finite-two-mark-line-projection lem:two-mark-opposite-kernel prop:two-mark-neighbor-defect
thm:edge-support-split cor:two-mark-seventeen-base
thm:finite-cubic-separators cor:two-simple-marks-exist thm:two-mark-line-triangle thm:two-mark-trisecant
thm:finite-cut-point-pairings cor:two-simple-marks-exist thm:two-mark-cross-ext thm:two-mark-four-coordinates thm:two-mark-line-triangle thm:two-simple-block-products
thm:finite-generic-reduced cor:two-simple-dimension thm:two-mark-line-triangle thm:two-mark-trisecant thm:two-mark-walsh-only
thm:finite-opposite-product-gap thm:two-mark-walsh-only
thm:finite-square-chart thm:edge-interpolation-adjoint thm:two-mark-trisecant
thm:full-fifteen-component thm:two-mark-dominant-walsh thm:two-mark-walsh-only
thm:marked-point-commutators cor:two-mark-single-quadric lem:two-mark-cone-reversal lem:two-mark-no-pure-plane lem:two-mark-pair-invertible lem:two-mark-reverse-kernel lem:two-mark-seven-equations prop:two-mark-edge-defect thm:two-mark-four-coordinates thm:two-mark-trisecant thm:two-simple-block-products
thm:principal-trisecant lem:two-mark-axis-alternating lem:two-mark-singular-types thm:two-mark-axis-extension thm:two-mark-opposite-trisecants thm:two-mark-trisecant
thm:walsh-full-component lem:two-mark-walsh-pencil thm:two-mark-walsh-only
dimension checks passed
```
