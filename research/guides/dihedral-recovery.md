# 一移動と反転の軌道からの復元

[主原稿](../../sections/dihedral_class_recovery.tex)で指定する入力は、四位置の基底を除いた添字保持類を
さらに一移動と反転で割った一点である。軌道閉包どうしが交わるだけではこの入力が一致するとは限らない。
平方根の回数は添字保持類の座標を戻すのに必要な回数である。各類を表す四テンソルの選択は含まない。

## 部分群と固定ベクトル

次の計算は位数八の二面体群の全部分集合から部分群を選び、各固定群を実現する表示を確認する。
周期四の整数ベクトルで二式を解く際には平方の対が既知なので、各整数解の絶対値は二以下である。
一般の体と軌道での証明、Walshでの関数体の計算は本文にある。

```bash
python3 - <<'PY'
from itertools import product,combinations
G=list(product(range(4),range(2)))
def mul(g,h):return ((g[0]+(-1)**g[1]*h[0])%4,g[1]^h[1])
def op(g,w):
    x,y=w
    y*=(-1)**g[1]
    for i in range(g[0]):x,y=y,-x
    return x,y
subs=[set(A) for d in (1,2,4,8) for A in combinations(G,d)
      if all(mul(g,h) in A for g,h in product(A,repeat=2))]
from collections import Counter
counts=Counter()
for H in subs:
    n=next(i for i in (1,2,4) if (i%4,0) in H)
    counts[n,8//len(H)]+=1
    if n<4:
        chars=[(a,b) for a,b in product(range(2),repeat=2)
               if all((a*i+b*j)%2==0 for i,j in H)]
        assert len(chars)*len(H)==8
        assert H=={(i,j) for i,j in G if all((a*i+b*j)%2==0 for a,b in chars)}
        continue
    w=next(w for w in [(1,2),(1,0),(0,1),(1,1),(1,-1)]
           if {g for g in G if op(g,w)==w}==H)
    x,y=w
    A,B=x*x+y*y,x*x*y*y
    assert all(op(mul(g,h),w)==op(g,op(h,w)) for g,h in product(G,repeat=2))
    assert {op(g,w) for g in G}=={(p,q) for p,q in product(range(-2,3),repeat=2)
           if p*p+q*q==A and p*p*q*q==B}
assert len(subs)==10
print(sorted(counts.items()))
PY
```

```text
[((1, 1), 1), ((1, 2), 1), ((2, 2), 2), ((2, 4), 1), ((4, 4), 4), ((4, 8), 1)]
```

## 通常分類との依存の切り分け

数学版2715の監査。十座標の結論に必要な次元の仮定と、その仮定を満たすことの証明は別々に追う。
台帳、証明、命題文、展開指定のほか「前の補題」等を直前の同種の命題で補う。
掲載順は節の中にある入力も展開する。同じ主張に付いた二番目のラベルにも
暗黙の参照を移し、掲載順では一度だけ数える。現在の10376件には内側の225件を含み、ラベル数は10380である。
この方法による暗黙の参照は候補を拾うための近似であり、数学的な参照の網羅や論証の正しさは保証しない。

二十五の入口の和は2150節点、671ファイル、スクリプト名579、外部検算名ゼロ。
いずれも graded-source-totals と固定版を比較する旧証明 seventeen-distinct-as-components に達しない。
通常最大成分の証明からは [位数八の直接上界](eighth-two-bound.md) と、
他の位数の累積下界で使う eighth-stationary-total の両方に達する。
後者の次元下界は通常表示の射影安定群で証明し、
固定された鉛筆との比較を含む eighth-stationary-image は別の系にした。
通常源の成分総数を含む検算は proof-links.md の追加入口で保つ。
signed-positive-pure-count で挙げる DIRECT338 は同じ場合の内部での導出であり、
twenty-one-spectra の後の固定七型との照合もこの定理の証明外である。
class-coordinates、coordinates-incidence、ten-class-coordinates は順に1818、1819、1819節点。
出典名の検索は証明後の比較段落まで含む。primary-four-sixteen の直後の direct323、325 は
以前の帰着との比較で、intrinsic-order-eight-bound が別証明を与える。
moduli_jets と moduli_certificate は当リポジトリの検算とその入力である。
外部計算の実行や未記載の依存の排除を意味しない。

式番号などの157参照も調べた。定理等のブロック外を指す27件は14ラベルである。
内訳は式12個、指定Clifford点の模型の再掲、位数12の例である。式には関係の定義、
楕円曲線上の切断の式、標識付きテンソル、bar開集合などがある。
再掲の証明は clifford-full-miniversal-cone 自身にあり、逆向きの証明依存はない。
例の群の決定は直前の上界と全ファイバーの定理を明記して追う。
共鳴二表示の作用式は内側のファイルの同変座標の補題に戻る。
式の属するブロックが同じでも、式の使用がブロック全体を前提にするとは限らない。

定理文の参照を全て辺に入れると複数節点の強連結部分が八個できる。
下の preview は後続の強化、別証明、成分性、所属・同型判定への予告十二箇所である。
それぞれ参照先も検査集合に含めた上で、証明辺と台帳の前提には含まれないことを検査する。
例えば二成分被覆の主張末尾で所属と同型の完全判定を案内するが、被覆の成立にはどちらも使わない。
この区別と例の二辺を入れた検査で7273辺の有向グラフを順序付けられる。
このグラフは階数15などの補足計算を加えた [再計算の集合](proof-links.md) とは範囲が異なる。
下記の Python 部分だけを同ガイドの nodes97 を得た節の末尾に続けると、
二十五起点の検査に続き、外部資料を含む拡張集合でも同じ検査をする。
後者は4411節点、15942辺。式などの参照183件のうち40件は命題外の21ラベルを指す。
追加した七ラベルのうち quantum-oriented-face-values は面値の定義、 quartic-central-homotopy は中心元の左右作用の差を与える式、 exterior-edge-support は支持条件の定義、axis-path-pair は軸での二つの積の対合式である。
quantum-two-plane-even-relations は二平面層の偶根の関係式で、二平面層の全表示定理に結ぶ。
四面体量子窓の例を使う二箇所は巡回積による全ファイバーの定理にもつないだ。
walsh-veronese-fifty-four の二参照は素体53の分裂標本を指定する。補足計算で verify_veronese_rank_differential と各参照元の二計算を照合する。
例外の台帳を変えても証明・明示依存の辺は取り除かない。

拡張集合で preface に挙げる19参照は、うち17件が後続の主張の案内である。
制限階数十二の九次階数表、65次元成分の周期、共役な二表示、四母数像、八乗鉛筆、二平面、釣り合い型、
四交差とP、HとIの各所属では、先に得る局所結果と後で決める同定を分ける。
残る二件は i-free-pair-frame-open が行列 U と開条件 Ω の定義を指すもの。
同系の証明では二次ジェットで U の主Pfaffianの四次係数を求め、
二座標の一次係数と Δ の二次係数から Ω の非消失を得る。
後の線型束・底の既約性やI枠の稠密性の結論を使わず、逆に後の底の命題がこの弧を使う。
有理点への接続と標数零での別計算は[自由点対の枠の検算](as4-rational-jet.md)に分ける。


```bash
PYTHONPATH=scripts python3 -P - <<'PY'
from classification_dependencies import ENV_RE,LABEL_RE,NAMED_PROOF,PROOF,strip_tex_comment
from replay_classification import ROOT,ROOTS
import collections,itertools,re
def read(p):
 return '\n'.join(strip_tex_comment(l) for l in p.read_text().splitlines())
def parts(p):
 t=read(p)
 last=0
 for m in re.finditer(r'\\input\{([^}]+)\}',t):
  if p.parent.name=='sections':yield p,t[last:m.start()]
  y=(ROOT/'papers'/m[1]).with_suffix('.tex').resolve()
  yield from parts(y)
  last=m.end()
 if p.parent.name=='sections':yield p,t[last:]
prev=[];bodies={};owner={};outside={};eq=collections.defaultdict(set)
link=collections.defaultdict(set)
paths={}
pattern=re.compile('前(の|述の|記の|段の|二|三|四|ふたつの)?(定理|補題|命題|系)')
pos={}
for path,t in parts(ROOT/'papers/nc-p3.tex'):
 attach=collections.defaultdict(str)
 for m in NAMED_PROOF.finditer(t):attach[m[1]]+=m[0]
 t=NAMED_PROOF.sub('',t)
 ofs=[m.start() for m in ENV_RE.finditer(t)]+[len(t)]
 for name in LABEL_RE.findall(t[:ofs[0]]):outside[name]=path.stem
 for i,j in zip(ofs,ofs[1:]):
  block=t[i:j]; lab=next((k for k in LABEL_RE.findall(block) if k.startswith(('lem:','thm:','prop:','cor:'))),None)
  if not lab:
   for name in LABEL_RE.findall(block):outside[name]=path.stem
   continue
  for name in LABEL_RE.findall(block+attach[lab]):owner[name]=lab
  paths[lab]=path.stem; bodies[lab]=block+attach[lab]
  pos[lab]=len(prev)
  z='\n'.join(PROOF.findall(block+attach[lab]))
  for name in re.findall(r'\\(?:eqref|ref|pageref)\{([^}]+)\}',z+block.partition(r'\end{')[0]):
   if not name.startswith(('lem:','prop:','cor:','thm:','sec:')):eq[lab].add(name)
  for m in pattern.finditer(z):
   typ={'定理':'thm','補題':'lem','命題':'prop','系':'cor'}[m[2]]
   count={'二':2,'三':3,'四':4,'ふたつの':2}.get(m[1],1)
   for x in itertools.islice((l for l in reversed(prev) if l.startswith(typ+':')),count):
    link[lab].add(x)

  for alias in LABEL_RE.findall(block):
   if alias!=lab and alias.startswith(('lem:','prop:','thm:','cor:')):
    link[alias].update(link[lab])
    pos[alias]=pos[lab]
    paths[alias]=path.stem
    bodies[alias]=bodies[lab]
    eq[alias].update(eq[lab])
  prev.append(lab)
print(len(prev),len(paths),flush=True)
from classification_dependencies import index
canonical,records,members,meta,cites,files,scripts,internal,expansion,ctx=index(ROOT)
ROOTS=(*ROOTS,"thm:global-as-recognition","cor:global-graded-parameters","thm:ordinary-maximal-internal","thm:dihedral-generic-field","thm:class-coordinates","cor:coordinates-incidence","thm:ten-class-coordinates","thm:dihedral-square-recovery","thm:walsh-mark-splitting")

ROOTS=(*ROOTS,'COMPONENT-FIBER-BOUND','EDGE-QUADRATIC-FRAME','WALSH-OPPOSITE-FRAMES','GRADED-CHART-DEGREES','GRADED-DOMINANT-FINITE','GRADED-POLYNOMIAL-JUMP','thm:all-dominant-graded-components','thm:component-nerve')
assert all(k in paths for k in files if k.startswith(('lem:','thm:','cor:','prop:')))
r={canonical(k):1<<i for i,k in enumerate(ROOTS)}
assert len(r)==len(ROOTS)
q=collections.deque(r)
while q:
 k=q.popleft()
 for x in meta[k]|cites[k]|expansion[k]|link[k]|set(ctx.get(k,{}).get('statement_refs',[])):
    new=r[k]|r.get(x,0)
    if r.get(x,0)!=new:r[x]=new;q.append(x)
print(len(r),[sum(bool(v&1<<i) for v in r.values()) for i,k in enumerate(ROOTS)],sorted(set(r)-set(files)-set(members)-set(x for x,v in expansion.items() if v)))

assert "thm:graded-source-totals" not in r
assert 'thm:seventeen-distinct-as-components' not in r
assert 'thm:eighth-stationary-total' in r and 'cor:eighth-stationary-image' not in r
assert 'prop:eighth-two-bound' in r
assert not any(k.startswith("research/") for k in r)
flag=re.compile(r'(?i)as4|verify_external|57f6b7e|DIRECT[0-9]|MODULI_')
print('files',len({files[k] for k in r if k in files}))
for k in sorted(r):
 for line in bodies.get(k,'').replace(r'\_','_').splitlines():
    if flag.search(line):print(k,line[:110])
assert not any('verify_external_' in s for k in r for s in scripts[k])
print('script names',len({s for k in r for s in scripts[k]}))

from graphlib import TopologicalSorter
# Statement previews enter the inventory. Do not use them as proof dependencies.
preview={
    ('prop:central-pbw-support-one-ore-four-family', 'thm:central-pbw-support-one-ore-branch'),
    ('prop:central-pbw-support-zero-actual-test-kernel', 'cor:central-pbw-support-zero-actual-nil-index'),
    ('prop:central-pbw-support-zero-actual-test-kernel', 'thm:central-pbw-support-zero-socle-dimension'),
    ('thm:central-pbw-resonant-two-component-cover', 'cor:resonant-whole-fiber-indexed-classification'),
    ('thm:central-pbw-resonant-two-component-cover', 'thm:central-pbw-resonant-ore-membership'),
    ('thm:integral-apolar-alternatives', 'thm:all-conductor-pencils-excluded'),
    ('thm:isolated-length-component-filter', 'thm:sharp-isolated-length-ten'),
    ('thm:nonore-five', 'thm:nonore-generic-two'),
    ('thm:one-slot-isomorphisms', 'thm:finite-stabilizer-9600'),
    ('thm:one-slot-isomorphisms', 'thm:one-slot-sixteen'),
    ('thm:sharp-isolated-length-ten', 'thm:isolated-nine-ten-line'),
    ('thm:symmetric-presentation-product', 'thm:symmetric-open-all'),
}
context_only={
    'conj:clifford-model',
    'eq:central-pbw-support-one-first-family',
    'eq:central-pbw-support-two-eight-family',
    'eq:clifford-rules',
    'eq:even-divisor-section',
    'eq:global-coverage-bar-opens',
    'eq:marked-completion-commutators',
    'eq:marked-completion-tensor',
    'eq:nine-family',
    'eq:nine-quadratics',
    'eq:nonore-five',
    'eq:seven-family',
    'eq:triangle-pbw-seven-family',
    'ex:central-pbw-twelve-sharp',
}
assert owner['eq:nakayama-pair']=='thm:canonical-four'
assert owner['eq:finite-opposite-line-length']=='thm:principal-trisecant'
assert 'eq:finite-opposite-line-length' in eq['prop:double-site-paired-lines']
def check_network(r,preview,context_only):
    used=set()

    dag={}
    fringe=set()
    for k in r:
     base=meta[k]|cites[k]|expansion[k]|link[k]
     dag[k]=set(base)
     for x in ctx.get(k,{}).get('statement_refs',[]):
        if (k,x) in preview:
            assert x not in base
            used.add((k,x))
        else:dag[k].add(x)
     for name in eq[k]:
        if name in owner:
            x=owner[name]
            if x!=k:dag[k].add(x)
        else:
            assert outside[name]
            fringe.add((k,name))
    # Example 12 obtains the automorphism group by these two theorems.
    dag['prop:sharp-clifford-nine-dimensional-image'].update(
     ['thm:central-pbw-twelve-bound','thm:sklyanin-central-pbw-full-fiber'])
    for k,name in fringe:
     if name=='ex:quantum-tetrahedral-graded-fiber':
        dag[k].add('thm:quantum-monomial-graded-fibers')
     if name=='eq:quantum-two-plane-even-relations':
        dag[k].add('thm:quantum-two-plane-graded-fibers')
    assert used==preview
    assert {x for k,x in fringe}==context_only
    print('outside DAG',{w for v in dag.values() for w in v if w not in dag})
    assert all(w in dag for v in dag.values() for w in v)
    TopologicalSorter(dag).prepare()
    print('DAG',len(dag),sum(map(len,dag.values())),len(used),len(fringe),len(context_only))
    print('all',sum(len(eq[k]) for k in r))

    return dag

edges=check_network(r,preview,context_only)
preface={
    ('cor:excess-twelve-ninth', 'cor:veronese-conic-elimination'),
    ('cor:i-free-pair-frame-open', 'cor:negative-two-linear-fibration'),
    ('cor:i-free-pair-frame-open', 'prop:negative-two-grassmann-base'),
    ('cor:i-free-pair-frame-open', 'thm:i-carrier-image-in-walsh'),
    ('cor:i-unique-graded-fiber', 'thm:i-carrier-image-in-walsh'),
    ('thm:i-local-period-strata', 'thm:i-carrier-image-in-walsh'),
    ('prop:cy-shared-square-five-center-branch', 'thm:cy-cross-sources-in-walsh'),
    ('prop:i-grassmann-base-divisor', 'thm:i-carrier-image-in-walsh'),
    ('prop:i-rational-anchor-and-obstruction', 'thm:i-carrier-image-in-walsh'),
    ('thm:cy-cross-source-unique-components', 'thm:cy-cross-sources-in-walsh'),
    ('thm:cy-zero-p-unique-component', 'thm:cy-zero-p-in-walsh'),
    ('thm:four-fixed-walsh-anchor', 'thm:five-balanced-in-walsh'),
    ('thm:fourth-two-planes-two-point-remainder', 'prop:fourth-two-planes-x-walsh-attraction'),
    ('thm:hesse-graded-image-component', 'cor:hesse-image-in-walsh'),
    ('thm:repeated-eighth-curves-reversible', 'thm:eighth-pencil-fibers'),
    ('thm:scalar-minus-five-balanced-unique-component', 'thm:cy-zero-p-in-walsh'),
    ('thm:thirteenth-component-witness', 'prop:zero-witness-alternating-period-one'),
    ('thm:thirteenth-four-parameter-graded-image', 'thm:thirteenth-smooth-sixty-five-component'),
    ('thm:thirteenth-smooth-sixty-five-component', 'thm:thirteenth-generic-period-two'),
}

if 'nodes97' in globals():
    check_network(set(nodes97),preview|preface,
                  context_only|{'eq:quantum-oriented-face-values','eq:quartic-central-homotopy','eq:axis-path-pair','eq:exterior-edge-support','ex:quantum-tetrahedral-graded-fiber','eq:quantum-two-plane-even-relations','ex:walsh-veronese-fifty-four'})
PY
```
