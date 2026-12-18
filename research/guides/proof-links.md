# 四元群の二重被覆と証明の参照検査

## 特殊化の向き

[滑らかな完全交叉](../../sections/marked_gram_smoothing.tex)での正則性を
[第二補完](../../sections/klein_two_doublets.tex)の階数8の合流点に使う。
有限Frobenius条件と各内部次数の bar 複体を経て第二補完の幾何学的一般点が正則となる。
[階数10の有理点](../../sections/klein_doublet_boundary.tex)ではこの一般点から各次数の下界を得る。
素数1009での商の上界と中心性により全次数で一致する。
この有理点を[楕円曲線表示](../../sections/klein_elliptic_completion.tex)に移し、再び一般点を経て階数16の特殊点を処理する。

階数16の行列式だけなら後者の特殊点で直ちに検算できる。正則性の証明に必要な下界を、
この行列式や有限次数の計算だけから導くことはできない。一般点の正則性を開近傍全体の正則性に読み替えない。

## 四位置の係数

リポジトリのルートで実行する。第一の変換は $5r^4=6$ の正の実根で計算する。
多項式は2でEisensteinなので等式は共役な全根で成立する。
第二の変換は添字が最初の組に入る個数を $m$ とすると倍率が $c^{2m-4}$ となる。
奇数個の場合は総文字次数から係数が零で、偶数個の場合は $c^4=3/r^2$ だけを使う。
二つの変換の前後で全256成分を比較する。後半は有理数体で二点の符号と分母、階数、別の五係数における切断を検算する。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product
from sympy import Matrix, Rational as R, simplify, diag
from verify_klein_two_doublets import gram, other_completion, cross_blocks
from verify_klein_elliptic_completion import gram_twist, coeffs
U,V,S=map(Matrix,([[1,2],[3,5]],[[2,3],[5,7]],[[2,1],[5,3]]))
T=other_completion(S,*cross_blocks(U,V))
r=R(6,5)**R(1,4)
b=[1,2*r**2/3,1/r,r/2]
a=[1,r**2/3,1/(2*r),r/5]
def normalize(B):
    return (diag(1,R(4,15))*B*diag(2,1)).applyfunc(simplify)
A,B=normalize(S),normalize(T)
X=[(r**2/3)*Z for Z in [A,B]]
z=R(28,25)
W=gram(U,V,S,T)
Y=gram_twist(*X,z,R(1))[0]
Z=gram_twist(A,B,z,R(1))[0]
for i,j,k,l in product(range(4),repeat=4):
    c=W[4*i+j,4*k+l]*a[i]*b[j]*a[k]*b[l^1]
    assert simplify(c-Y[4*i+j,4*k+l])==0
    m=sum(v<2 for v in (i,j,k,l))
    if m%2:
        assert c==0==Z[4*i+j,4*k+l]
    else:
        assert simplify(c*(3/r**2)**(m//2-1)-Z[4*i+j,4*k+l])==0
print(A,B)
for a0,a1,v,t in [(A,B,z,1),(Matrix([[1,1],[1,2]]),Matrix([[R(-13,14),R(1,13)],[-14,R(-16,11)]]),-2,-2)]:
    a,b,c,d=a0
    e,f,g,h=a1
    (f0,f1,g0,g1,e0,e1,h0,h1),(p,m,n),(q,k,o)=coeffs(a,b,c,d,R(v),R(t))
    x=a*d-f*g
    y=e*h-b*c
    assert [f0+f1*x,g0+g1*x,e0+e1*y,h0+h1*y]==[f,g,e,h]
    s=2*p*x+m
    assert 2*q*y+k==-s and s**2==m**2-4*p*n==k**2-4*q*o
    assert x*y*a0.det()*a1.det()*p*q*s*v*t*(v**2-1)!=0
    print(a0.det(),a1.det(),x,y,p,q,s)
    if t==-2:
        opp=gram_twist(a0,a1,R(v),R(t))[1]
        assert opp.det()==R(-29506135761,19712)
    else:
        assert gram_twist(a0,a1,R(v),R(t))[1].rank()==10
a,b,c,d,z,l=map(R,[5,2,3,7,-2,1])
(f0,f1,g0,g1,e0,e1,h0,h1),(p,m,n),(q,k,o)=coeffs(a,b,c,d,z,l)
x=a*d-b*c
s=2*p*x+m
y=(-s-k)/(2*q)
print(s,e0+e1*y,h0+h1*y)
assert (s,e0+e1*y,h0+h1*y)==(1,R(1,6),R(-1,4))
PY
```

```text
Matrix([[4, 1], [8/3, 4/5]]) Matrix([[123/98, 1], [8/3, 89/44]])
8/15 -1655/12936 8/15 -1655/12936 -13065/22472 -21560/2809 -269/53
1 2430/1001 40/13 27/77 -13/2 77/2 -27/2
1 1/6 -1/4
```

## 補助起点を含む分類計画

数学版2715では八起点とスクリプト内の補助起点に次の83件を加える。
下記はルートで実行する。既定では計画の照合だけを行う。
全719群721コマンドを新規に実行する場合は、未使用の出力先を
環境変数 `NC_P3_RUN` に指定し、[再現環境](reproduction.md)を用意する。
`--extended` に起点を明示すると既定の補助起点は自動追加されないので、三組を全て渡す。
八次曲線の三つの補助モジュールは単体では計算を出力しない。呼出し元の検査を残し、
実行対象を下記の `--only` で指定する。単独実行の空ログは検証記録にならない。
初回からの全実行と過去の固定入力に対する検算の差分照合は区別する。
独立の本文走査・外部入力・記載のない依存はこの計画の保証外である。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from pathlib import Path
import os, subprocess, sys
from check_classification_replay import check, digest
from replay_classification import ROOT, ROOTS, SUPPLEMENTS, review_plan, trace
import replay_inputs
extra = '''
ORBIT-PERIOD-ENDPOINTS FINITE-JUMPS-AT-MINUS RESONANT-JUMP-COMPONENTS
DOUBLE-SITE-SIMPLE-DISCRIMINANT DOUBLE-WALSH-PERIOD LONG-SITE-TEN-GATE
LONG-SITE-SQUARE-DIM LONG-SITE-SHORT-REDUCED LONG-SITE-CONTACT-SLICE
KLEIN-EULER-THREE-FIELDS REFLECTION-CENTER-INVARIANTS WALSH-CONIC-PRINCIPAL
REFLECTION-ALL-CENTER-FACTORS WALSH-AXIS-THIN-COUNT INCIDENCE-SIGNATURES
INCIDENCE-BREADTH TWO-WINDOW-EXTENSION-SPLIT OPPOSITE-MINOR-BOUNDARY
WINDOW-TEN-TWENTY WINDOW-TWENTY-GROWTH WINDOW-TRIPLES-FINITE
TWISTED-EMBEDDED-SIX WINDOW-ONE-EDGE-EXTENSION TWISTED-DOMAIN-COMPONENTS
TWISTED-DOMAIN-LIMITS SHIFT-PROPER-POLARIZATION SHIFT-SUPPORT-CONTACT
SHIFT-SUPPORT-NINE FIXED-REDUCED-LIMIT FIXED-REDUCED-DETECTION
FIXED-CURVE-PERIOD NEGATIVE-PERIOD-TWO-GEOMETRY THIN-CENTER-DIRECTIONS
THIN-CENTER-RIGID THIN-WINDOW-FINITE GRAPH-TEST-COVERS OPPOSITE-GRAPH-SIX
OPPOSITE-GRAPH-RECOGNITION RAW-COVER-COUNT RAW-COVER-ENTRY RAW-PRODUCT-SIX
EDGE-TWELVE-RELATIVE AXIS-FIFTEEN QUARTIC-NORMAL-GRADED NEGATIVE-NORMAL-QUARTIC NEGATIVE-NORMAL-DEGREES FOURFOLD-LINE-COMPARISON NINE-SECTIONS-SKIP UNIVERSAL-SECTION-COMPRESSION FINITE-FLAG-IMMERSION FINITE-FLAG-EXCLUSIVE FLAG-OPPOSITE-ISOGENY FLAG-GRADED-SIX RANK-FIFTEEN-RELATIVE-THREE RANK-FIFTEEN-TWO-REFLECTIONS RANK-FIFTEEN-GRADED-FIBERS OPPOSITE-THIRTEEN OPPOSITE-GENERIC-SOURCES OPPOSITE-AXES-TOTAL WALSH-CENTER-SIX-QUANTUM WALSH-CENTER-ONE-TEST WALSH-CENTER-COMPARISON WALSH-SHIFTS-FIVE
'''.split()
seeds = [*ROOTS, *SUPPLEMENTS, *extra]
report, _, _ = trace(ROOT, seeds, include_statements=True)
print(report['summary'])
assert not report['summary']['cycle']
plan = review_plan(seeds, extended=True)
for suffix, caller in [('field','center'),('integral','trace_disks'),('modular','ordinary')]:
    module='rank_fifteen_octic_'+suffix
    host='verify_rank_fifteen_octic_'+caller
    assert 'from '+module+' import ' in (ROOT/plan[host][0][0]).read_text()
    plan.pop(module,None)
print(len(plan), sum(map(len,plan.values())), digest(plan))
assert digest(plan) == '808bce9037c285e68618d3cc537fbb0873ac5299df7b8b8d16f00771232bcd35'
if os.getenv('NC_P3_RUN'):
    out = Path(os.environ['NC_P3_RUN']).resolve()
    assert not out.exists()
    subprocess.run([sys.executable, 'scripts/replay_classification.py', '--extended',
                    '--bind-sources', '--run', str(out), *seeds,
                    *[a for k in sorted(plan) for a in ('--only',k)]], check=True)
    print(check(plan, [out]), replay_inputs.compare(ROOT, [out]))
PY
```

この起点列を下の見出し照合でも使うには、上の `extra` を同じブロックへ入れ、
`ROOTS+SUPPLEMENTS` を `ROOTS+SUPPLEMENTS+tuple(extra)` とする。
その範囲では2,589ラベルのうち14件が見出しによる接続を要する。

## 定理の後に別の補題が入る場合

[依存関係の抽出](../../scripts/classification_dependencies.py)は、見出しに参照のある証明を元の定理に戻す。
同じブロックにある証明か、参照で戻る証明があることを八起点と補助起点から確認する。
これは形式的な接続の検査である。参照を省略した論証や見出しの誤帰属までは排除しない。
数学版2439では2,211ラベルのうち9件は見出しによる接続を要する。
下の最後の検査では台帳の依存と証明本文での参照を区別する。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from collections import Counter
import json
from classification_dependencies import ENV_RE,LABEL_RE,NAMED_PROOF,PROOF,strip_tex_comment
from replay_classification import ROOT,ROOTS,SUPPLEMENTS,trace
r,_,_=trace(ROOT,ROOTS+SUPPLEMENTS,include_statements=True)
nodes=r['nodes']
named=Counter()
direct=set()
for p in sorted({v['source'] for v in nodes.values() if v['source']}):
    t='\n'.join(strip_tex_comment(line) for line in (ROOT/p).read_text().splitlines())
    named.update(m[1] for m in NAMED_PROOF.finditer(t))
    t=NAMED_PROOF.sub('',t)
    offsets=[0]+[m.start() for m in ENV_RE.finditer(t)]+[len(t)]
    for a,b in zip(offsets,offsets[1:]):
        if PROOF.search(t[a:b]):
            direct.update(LABEL_RE.findall(t[a:b]))
keys={k for k in nodes if k.startswith(('thm:','prop:','lem:','cor:')) and nodes[k]['source']}
print(r['summary'],len(r['context']['section_refs']))
print('labelled',len(keys),'outside direct blocks',len(keys-direct))
assert not keys-direct-named.keys(),sorted(keys-direct-named.keys())
q=json.loads((ROOT/'research/validation.json').read_text())['classification_replay']['proof_attachment_review']
for k in q['first_pass']+q['continuations']:
    assert k in keys and named[k],k
    print(k,named[k])
for a,b in [('thm:klein-elliptic-completion','lem:klein-explicit-doublet-section'),
            ('thm:klein-rational-period-four','thm:klein-two-doublets-generic'),
            ('thm:klein-two-doublets-generic','thm:smooth-apolar-complete'),
            ('prop:klein-rational-full-opposite','thm:klein-elliptic-completion'),
            ('thm:algebraic-nine','lem:elliptic-derivation'),
            ('thm:finite-marked-secant-pencil','thm:finite-marked-projection-symmetry')]:
    assert b in nodes[a]['proof_refs'],(a,b,nodes[a]['proof_refs'])
assert 'thm:klein-rational-period-four' in nodes['lem:klein-explicit-doublet-section']['declared']
assert not r['summary']['cycle']
PY
```

八起点の抽出では、標識付き射影と四元群の第二補完が新たに入る。
平行な第三長方形の証明全体を直前の補題に帰属させていたため混入した
`verify_quartic_euler_derivations` と `verify_parallel_residue_border` は拡張検査で引き続き扱う。
[拡張手順](reproduction.md)に従い、新規実行時は全群をまとめて選べる。
数学版2392の照合済み出力を再利用するときは次の一群を新しいディレクトリに作り、
照合器の従来の入力列の末尾に追加する。

```sh
python3 scripts/replay_classification.py --only verify_klein_two_doublets --bind-sources --run /tmp/ncp3-two-doublets
```

## 九つの有限切断の検算

`sections/nine_finite_sections.tex` の次数と重複度の読み方を独立に照合する。
階数6以下の次数は行列式と長方形のSchur多項式のWeyl次元積を比較する。
後半は補題の小例であり、AS成分そのものの係数展開ではない。

* 非平坦な場合には単項式環 $k[X,t,q,Y]=k[u^4,u^3v,uv^3,v^4]$ を使う。
  $tq=XY,\ t^3=X^2q,\ q^3=Y^2t$ より原点のファイバーは
  $1,t,q,t^2,q^2$ で張られ、各指数は $X,Y$ のいずれかを引くと半群を外れるので長さ5。
  標準次数の錐で射影の核は錐と原点でしか交わらない。
  一般階数は $t^4=X^3Y$ の $Y$ に関するEisenstein判定から4で、
  $t+2q$ のノルム式の零根からも重複度4を得る。
* 尖点曲線 $(r^2,r^3,0)$ と直線 $(0,0,z)$ には
  $x+a y+a^2 z=s a^3$ を施し、$x+b y+b^2 z$ で分離する。
  独立変数 $a,b,s$ 上では四根は相異なり、$s=0$ で原点への寄与は順に2と1。
  尖点曲線のもう一つの交点は除外される。

```sh
python3 - <<'PY'
from fractions import Fraction
from math import prod
import sympy as S
N = S.Matrix(10,10,lambda i,j:S.binomial(25+j-i,15)).det()
assert N == prod(Fraction(10+j-i,j-i) for i in range(1,11)
                 for j in range(11,17)) == 495184044896651882705920
X,Y,t,T,a,b,s,r = S.symbols('X Y t T a b s r')
H = S.cancel(S.resultant(t**4-X**3*Y,T-t-2*t**3/X**2,t))
assert H == T**4-8*X*Y*T**2+8*X**2*Y**2-X**3*Y-16*X*Y**3
assert H.subs({X:0,Y:0}) == T**4 and S.discriminant(H,T) != 0
F = S.resultant(r**3+r**2/a-s*a**2,T-r**2-b*r**3,r)
G = T-s*a*b**2
assert S.cancel(F.subs(s,0)-T**2*(T-1/a**2+b/a**3)) == 0
assert G.subs(s,0) == T and S.gcd(F*G,S.diff(F*G,T),T) == 1
print(N**2, 'PASS')
PY
```

## 有限辺での三次元接点の旗

[三行表示と相対閉埋込み](../../sections/finite_intrinsic_stability_test.tex)の
六次の判定を有理数上で照合する。第一例は[量子基底](../../sections/quantum_tangent_windows.tex)の
$\zeta=-1$, 全行 $(1,0,0)$、始点0であり、三次元接点は第四座標点。
第二例は既存のWalsh有理点である。十五行列式の六十偏微分を全三次単項式倍して
係数行列を作る。行ごとに分母を払っても階数は変わらない。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import combinations, combinations_with_replacement
import sympy as S
from flint import fmpq_mat
from verify_finite_rank_recognition import walsh_sample

x = S.symbols('x:4')
a,b,c,z = x
def mon(d):
    return [tuple(w.count(i) for i in range(4))
            for w in combinations_with_replacement(range(4),d)]
def rank(M,n):
    p = mon(n)
    idx = {m:i for i,m in enumerate(p)}
    rows = []
    for t in combinations(range(6),4):
        f = S.Poly(M[list(t),:].det(method='berkowitz'),*x)
        for u in x:
            g = f.diff(u)
            if g.is_zero:
                continue
            terms = g.terms()
            for v in mon(n-3):
                r = [0]*len(p)
                for e,h in terms:
                    assert h.is_Integer
                    r[idx[tuple(i+j for i,j in zip(v,e))]] = int(h)
                rows.append(r)
    return fmpq_mat(rows).rank() if rows else 0
M = S.Matrix([[b,a,0,0],[0,c,b,0],[c,0,a,0],
              [z,0,-c,-a],[-a,z,0,-b],[0,-b,z,-c]])
N = S.Matrix.vstack(*[S.Matrix([x])*v.reshape(4,4)
                      for v in walsh_sample().columnspace()])
for D,expected in ((M,83),(N,84)):
    D = D.applyfunc(S.expand)
    for i in range(6):
        den = S.lcm([S.denom(h) for f in D.row(i) for h in S.Poly(f,*x).coeffs()]+[1])
        D[i,:] *= den
    assert rank(D,6) == expected
    print('PASS', expected)
PY
```

## 掲載順による暗黙の参照候補

節の中の入力を掲載位置に展開する。一命題に二つのラベルがあるときは
どちらを参照しても同じ暗黙の依存をたどる。
[式番号を含む検査](dihedral-recovery.md)では二十五の主要な結論に絞って予告も分ける。

「前定理」などをラベルの代わりに用いた箇所を点検する。
主原稿の入力順を展開し、証明中の対象語から同じ種類の直近のラベルを取り、
明示参照の外に出る候補を起点に加えて反復する。候補は検算範囲を広げるためのものである。
特に「前節」、ラベルなしの主張、説明文中の前提、定理の一部分だけの利用はこの走査では決定できない。

* [復元](../../sections/frobenius_tensor.tex)は次数5の消滅を命題に直接つないだ。
  [有限窓の安定性](../../sections/finite_intrinsic_stability_test.tex)で三次元接点のある場合は、
  三次元接点を仮定から除いている直前の定理を使えない。旗の負重み成分の消滅から証明した。
* [平方零二母数族](../../sections/central_pbw_components.tex)では、重み別の全ブロックの命題を
  参照していた箇所を、23次小行列の行番号を指定した相対Jacobianの命題に接続した。
  逆行列は $k(a,s,h)$ 上で使う。基点では両ブロックの階数は21であり、
  延長には約分後の分母 $a^3(a^2+1)^2$ を用いる。六重みの別計算も比較用に明示して残す。
* ファイルをまたぐ候補では、階数一の曲面排除・曲線次数・五次、次数18の余因子と母線、
  階数14の幾何学的還元・境界の結論を照合する。
  滑らかな判別式の相手平面については
  [非被約基点の消去](../../sections/marked_companion_plane_reconstruction.tex)と[独立交換子](../../sections/marked_cubic_linear_system.tex)の安定束の議論と
  [可換二平面](../../sections/marked_commuting_plane_fibers.tex)が楕円曲線と二次曲線を与える。
  [二捩れの交叉](../../sections/elliptic_two_torsion_crossing.tex)で使う二成分の局所模型は
  [二元障害での交叉](../../sections/binary_component_crossing.tex)にある。

下のコマンドで八起点と補助起点を含む計画に加わる20群を検査する。
四基点の随伴行列と二元の反対行列式も独立に比較する。追加の二つの補助モジュールは指定した呼出元で実行する。
新規実行には `NC_P3_IMPLICIT` に未使用の出力先を指定する。
上の719群とこの20群のほか、実行可能な階数15の検査で残る31群を加え、
計770群772コマンドを照合する。残る31群には論理的に必須の範囲外の確認も含める。
`NC_P3_REST` を未使用の出力先に設定すると31群を実行する。
照合だけの場合は `NC_P3_REPORTS` に全実行記録のディレクトリを
`os.pathsep` で区切って渡す。群の集合とコマンドが同じなら実行時の分割順は問わない。
`check` と `replay_inputs.compare` はそれぞれ終了値・ログと入力の照合を行う。
計算の仮定と被覆の範囲は[階数15の検証](rank-fifteen-check.md)で別に確認する。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from classification_dependencies import ENV_RE,LABEL_RE,NAMED_PROOF,PROOF,strip_tex_comment
from replay_classification import ROOT,ROOTS,SUPPLEMENTS,review_plan,trace
from check_classification_replay import check,digest
import replay_inputs,os,sys,subprocess
import collections,itertools,re
s=(ROOT/'research/guides/proof-links.md').read_text().split("extra = '''")[1].split("'''")[0].split()
base=[*ROOTS,*SUPPLEMENTS,*s]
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
prev=[]
link=collections.defaultdict(set)
paths={}
pattern=re.compile('前(の|述の|記の|段の|二|三|四|ふたつの)?(定理|補題|命題|系)')
pos={}
for path,t in parts(ROOT/'papers/nc-p3.tex'):
 attach=collections.defaultdict(str)
 for m in NAMED_PROOF.finditer(t):attach[m[1]]+=m[0]
 t=NAMED_PROOF.sub('',t)
 ofs=[m.start() for m in ENV_RE.finditer(t)]+[len(t)]
 for i,j in zip(ofs,ofs[1:]):
  block=t[i:j]; lab=next((k for k in LABEL_RE.findall(block) if k.startswith(('lem:','thm:','prop:','cor:'))),None)
  if not lab:continue
  paths[lab]=path.stem
  pos[lab]=len(prev)
  z='\n'.join(PROOF.findall(block+attach[lab]))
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
  prev.append(lab)
print(len(prev),len(paths),flush=True)
added={'prop:central-pbw-support-one-ore-relative-weights','thm:marked-fixed-commutator-adjugate','thm:binary-opposite-determinant'}
while True:
 report,_,_=trace(ROOT,base+sorted(added),include_statements=True)
 nodes=report['nodes']
 unseen={(v,w) for v in nodes for w in link[v] if w not in nodes}
 assert not report['summary']['cycle'] and report['other_inputs']==['StacksCompletionExcellent']
 print(len(nodes),len(unseen),flush=True)
 if not unseen:break
 for v,w in sorted(unseen,key=lambda t:pos[t[0]]):
  print(v,w,paths[v],paths[w])
  added.add(w)

from graphlib import TopologicalSorter
TopologicalSorter({k:set(v['declared']+v['proof_refs']+v['locations'])|link[k]
                   for k,v in nodes.items()}).prepare()
seeds=base+sorted(added)
combined=review_plan(seeds,extended=True)
old=review_plan(base,extended=True)
for helper,caller in (('rank_fourteen_dual','verify_rank_fourteen_geometric_reduction'),
                      ('two_window_ext','verify_two_window_ext')):
    assert 'from '+helper+' import ' in (ROOT/combined[caller][0][0]).read_text()
    del combined[helper]
for plan in (old,combined):
    for suffix, caller in [('field','center'),('integral','trace_disks'),('modular','ordinary')]:
        module='rank_fifteen_octic_'+suffix
        host='verify_rank_fifteen_octic_'+caller
        assert 'from '+module+' import ' in (ROOT/plan[host][0][0]).read_text()
        plan.pop(module,None)
new={k:v for k,v in combined.items() if k not in old}
assert combined==old|new
print(len(added),len(new),digest(new),len(combined),digest(combined),flush=True)
assert len(new)==20 and digest(new)=='d23ef91b33c35e30ee773b7e9235afa2cd2ce56c7cc747b13d5723801b72d870'
assert len(combined)==739 and digest(combined)=='675b3be27f05997151d37182c17f734e6719dbd9cd013ab538d4b67a65922fb1'
remaining={f.stem:[['computations/'+f.name]] for f in sorted((ROOT/'computations').glob('verify_rank_fifteen_*.py'))
           if f.stem not in combined and '__main__' in f.read_text()}
assert len(remaining)==31 and digest(remaining)=='96ad766ae32a82a18128d748253321a12e61fd934de0148fdd662bd871b027e7'
all_jobs=combined|remaining
print(len(all_jobs),sum(map(len,all_jobs.values())),digest(all_jobs))
assert digest(all_jobs)=='f53f9eb9887aea1ea219d112559a40aa00cf44df63d9138b2cc0e32e40102d3b'
if os.getenv('NC_P3_IMPLICIT'):
    from pathlib import Path
    d=Path(os.environ['NC_P3_IMPLICIT']).resolve()
    assert not d.exists()
    subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                    '--workers','1','--bind-sources','--run',str(d),*seeds,
                    *[a for k in sorted(new) for a in ('--only',k)]],check=True)
    print(check(new,[d]),replay_inputs.compare(ROOT,[d]))

if os.getenv('NC_P3_REST'):
    from pathlib import Path
    import time,json
    directory=Path(os.environ['NC_P3_REST']).resolve()
    assert not directory.exists()
    plan=remaining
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

if os.getenv('NC_P3_REPORTS'):
    from pathlib import Path
    runs=[Path(x).resolve() for x in os.environ['NC_P3_REPORTS'].split(os.pathsep)]
    print(check(all_jobs,runs),replay_inputs.compare(ROOT,runs))
PY
```

## 節全体とラベルのない主張までの拡張

直前の Python ブロックの末尾（終端の PY の前）に続ける。節として参照した先で、
主張を全て追加して反復し、本文中の参照とプログラム名も再帰的に拾う。
この追加は参照の周囲の独立な主張も含む。全てを被覆定理の仮定とはしない。
四平方の同じ節にある別の系を追加起点から外す場合も比較する。
[区別の根拠](reproduction.md)に従い、両方で外部資料を要する計算を除く。
この本文走査では系を外した場合も同節本文の参照先は探索する。
追加の内部計算は両方で同じ40群であり、上の計画と合わせて810群812コマンドとなる。

新規計算では環境変数 `NC_P3_EXPAND` に未使用の出力先を指定する。
照合では `NC_P3_REPORTS` に先の770群の全記録、
`NC_P3_COMPARE` に追加40群の記録を指定する。
成功文に数学用語 socle exception を含む一群だけを全文一致で検査する。
他のログの異常語や空ログを許可しない。

```python
from classification_dependencies import index,SCRIPT
from replay_classification import jobs
import json
files=index(ROOT)[5]
def expand(seeds,omit):
 seeds=set(seeds)
 while True:
  r,_,_=trace(ROOT,sorted(seeds),include_statements=True)
  assert not r['summary']['cycle']
  sections={files[k] for k in r['context']['section_refs']}
  nextset={k for k,v in files.items() if v in sections and k.startswith(('thm:','prop:','lem:','cor:'))}-omit
  print(len(r['nodes']),len(sections),len(nextset-seeds),len(r['other_inputs']),flush=True)
  if nextset<=seeds:break
  seeds.update(nextset)
 _,_,members,meta,cites,files2,tests,_,exp,ctx=index(ROOT)
 queue=list(r['nodes'])+list(r['context']['section_refs'])
 seen=set();paths=set();total=set();nolabel=[]
 while queue:
  v=queue.pop()
  if v in seen or v in omit:continue
  seen.add(v)
  queue.extend(meta[v]|cites[v]|exp[v])
  total.update(tests[v])
  if v not in files:continue
  z=ctx[v]
  queue.extend(z['section_refs']+z['statement_refs'])
  total.update(z['block_scripts'])
  if v.startswith('sec:') and files[v] not in paths:
   p=files[v];paths.add(p)
   t=read(ROOT/p)
   queue.extend(re.findall(r'\\(?:ref|eqref)\{((?:thm|lem|prop|cor|sec):[^}]+)\}',t))
   queue.extend(re.findall(r'\\label\{((?:thm|lem|prop|cor):[^}]+)\}',t))
   total.update(SCRIPT.findall(t.replace(r'\_', '_')))
   for k,q in re.findall(r'\\begin\{(lemma|proposition|corollary|theorem)\}(.*?)\\end\{\1\}',t,re.S):
    if '\\label{' not in q:nolabel.append((p,k))
 group=jobs(dict(script_mentions=sorted(total)))
 extra={k:c for k,c in group.items() if k not in all_jobs and k.startswith('verify_') and not k.startswith('verify_external_')}
 print(len(paths),len(nolabel),len(seen),len(total),len(group),len(extra),digest(extra),flush=True)
 print(sorted(set(group)-set(all_jobs)-set(extra)))
 print(sorted(extra))
 assert all(c==all_jobs[k] for k,c in group.items() if k in all_jobs)
 return extra
thin=expand(seeds,{'cor:opposite-square-component-test'})
broad=expand(seeds,set())
assert thin.items()<=broad.items()

import os,sys,time,json,subprocess
from pathlib import Path
from check_classification_replay import check,digest,ERROR
import replay_inputs
from replay_classification import ROOT
def readplan(folder):return json.loads((folder/'plan.json').read_text())
def check_extra(plan,directory):
    assert readplan(directory)==plan
    name='verify_planar_four_pencils'
    line=b'PASS: planar length-four ideals, isotropic directions, socle exception, and re-marking bounds\n'
    assert line.strip() in (ROOT/plan[name][0][0]).read_bytes()
    for k,c in plan.items():
        assert c==[['computations/'+k+'.py']]
        assert (directory/(k+'.json')).read_text()=='[0]\n'
        data=(directory/(k+'.log')).read_bytes()
        if k==name: assert data==line
        else: assert data.strip() and not ERROR.search(data),k
    print(replay_inputs.compare(ROOT,[directory]))
def run_extra(plan,directory):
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
    check_extra(plan,directory)
assert thin==broad and len(thin)==40
assert digest(thin)=='fd806d2f069b6485d25eb58054a0e652d8e5dc6d97ad6246b09aafe645a5543b'
expanded=all_jobs|thin
assert len(expanded)==810 and sum(map(len,expanded.values()))==812
assert digest(expanded)=='eceee9c0e549cac3eb12d770340b5d209b737bf5a3cd0c6c302036133f3b05c4'
if os.getenv('NC_P3_EXPAND'):
    run_extra(thin,Path(os.environ['NC_P3_EXPAND']).resolve())
if os.getenv('NC_P3_COMPARE'):
    check_extra(thin,Path(os.environ['NC_P3_COMPARE']).resolve())
```

## 通常類の最大母数、正次元対称群と転置比較

節全体の拡張の直後に以下を続ける。全座標と固定通常分類に条件付で依存する結論と
その周辺も探索するため、外部入力を含むこの枝を別にする。
暗黙参照候補を含む閉包で循環と不足を検査し、
本文から追加した22群と、転置不変な辺、Stafford比較、Gale対などの下記の追加群を照合する。
有限部分の二成分の照合には verify_binary_failure_crossing、verify_finite_edge_residue、
verify_finite_opposite_multiplicities、verify_finite_trisecant_trace を含める。
中央対合から verify_finite_middle_pairing、一辺の判定から verify_edge_septic_contact を含める。
Stafford比較の出力先は NC_P3_STAFFORD で指定する。一移動の根の比較の出力先は NC_P3_ROOTS で指定する。純曲線と六次の4群は NC_P3_SEXTIC を使う。二次曲面の退化は NC_P3_QUADRIC を使う。Gale対の全ファイバーの参照先から加わる11群は NC_P3_GALE を使う。ここまでは851群853コマンド。[全参照の検査](manuscript-links.md)で水平族の1群を加える。新規実行又は記録との照合では
環境変数 `NC_P3_POSITIVE` にこの22群専用の出力先を与える。
転置不変な辺の一群には別の出力先を NC_P3_EDGE に指定する。
[二対二の追加曲面](balanced-edge-surfaces.md)は同じ行列生成を別の空間で使い、上記の計画とは別に検査する。
指定辺の降下の前提に verify_marked_edge_completion を含めた。
成分群の上界からの追跡で verify_walsh_spectral_fibers を含めた。
素な特殊化の検査は verify_quantum_parameter_cutoff を含む。
転置比較で追加した二つは verify_edge_linear_centers と verify_quadric_divisor_order。
[転置比較の接空間](transpose-patterns.md)の独立な計算はこの群数の外で別途行う。
`verify_terminal_orders` は内蔵の二例のみで、外部表を入力する検査は含めない。
外部検査器・固定 as4 出典の独立な検証状況は [BASELINE](../BASELINE.md) を参照。

```python
roots97=[*seeds,'GRADED-POSITIVE-FIBER-BASE','lem:four-unipotent-modality','COORDINATES-INCIDENCE','TEN-CLASS-COORDINATES','cor:ordinary-dimension-residual','ORDINARY-FIXED-CURVE-RESIDUAL','ORDINARY-NO-FIXED-CURVE','MINUS-TERNARY-RESIDUAL','MINUS-PROPORTIONAL-ONLY','ORDINARY-MAXIMAL-INTERNAL','MINIMAL-OPPOSITE-MINORS','TRANSPOSE-EDGE-SUM','TRANSPOSE-NORMAL','TRANSPOSE-UNION','RANK-SEVEN-GAP','MINIMAL-NORMAL-INCIDENCE','MINIMAL-RANK-BRANCHES','CUBIC-PI-CUTOFF','WALSH-PRIME-CENTER-CHECK','PI-CLOSED-ORBIT','DIHEDRAL-GENERIC-FIELD','GRADED-SOURCE-TOTALS','WALSH-MARK-SPLITTING','EIGHTH-STATIONARY-IMAGE','COMPONENT-FIBER-BOUND','prop:walsh-monomial-group','EDGE-QUADRATIC-FRAME','WALSH-OPPOSITE-FRAMES','GRADED-CHART-DEGREES','GRADED-DOMINANT-FINITE','GRADED-POLYNOMIAL-JUMP','GRADED-INTERSECTION-IMAGE','GRADED-MOVING-ANCHORS','FINITE-FORWARD-CHECKS','FINITE-FORWARD-CONVERSE','FINITE-CROSSING-SECANTS','FINITE-EDGE-STAR','FINITE-EDGE-DOUBLE-STAR','CW-THREE-COORDINATES','INCIDENCE-GENERIC-PERIODS','CW-EXCHANGE-ENDS','EXCHANGE-MINUS-LIFTS','EXCHANGE-ZERO-LIFTS','EXCHANGE-ORDINARY-CLOSURE','CORNER-SHIFT-CLASSES','CORNER-ORDINARY-CONTACT','NEGATIVE-ORDINARY-DIVISORS','NEGATIVE-ORDINARY-TOTAL','PERIOD-CLOSURE-RESTRICTION','TACNODE-ORBITS','TACNODE-RIBBON-CLOSED','EMBEDDED-QUARTIC-CLOSURE','THIN-SCHEME-NINE','THIN-SQUARE-ZERO-PAIR','FLAG-LARGE-ORDERS','FIBRE-ORDER-TRICHOTOMY','LARGE-ORDER-MERGERS','LARGE-MERGER-TABLE','LARGE-MERGER-QUANTUM-LIFTS','LARGE-MERGER-TWO-LIFTS','LARGE-MERGER-ONE-LIFTS','CYCLIC-MIDDLE-RELATIVE','CYCLIC-MIDDLE-ONE','MIDDLE-ARROW-130','PAIR-QUOTIENT-DUALITY','PAIR-SIMPLE-CONICS','PAIR-PROFILE-PENCILS','PAIR-CLIFFORD-TABLE','PAIR-CLIFFORD-RECOVERY','TWO-MARK-ENUMERATION','TWO-MARK-QUARTIC-BOUND','REDUCED-EDGE-TEST','QUARTIC-PLANAR-SUPPORT','PLANAR-QUARTIC-MATCHING','FINITE-FROBENIUS-ONE-TEST','SCROLL-CURVE-CONTRACTION','GRAPH-FROBENIUS-SEVENTEEN','FINITE-TRACE-DIVISOR-TEST','FINITE-DIVISORIAL-CENTER','FINITE-THIN-NO-BASEPOINT','FINITE-THIN-TRACE-TWELVE','GRAPH-OPEN-TWELVE','EDGE-TWELVE-FINITE-MODEL','EDGE-POISSON-CONES','QUADRIC-IMAGE-CONDUCTOR','QUADRIC-QUANTUM-SUPPORT','QUADRIC-SUPPORT-IDEALS','QUADRIC-FOUR-INTERSECTION','FINITE-FOUR-CODIMENSION','FINITE-FAILURE-SIX','FINITE-SHORT-INCREASE','FINITE-EIGHT-TWO','FINITE-FAILURE-PURITY','FINITE-CYCLIC-EQUATIONS','FINITE-VOLUME-GRAPH','FINITE-SMITH-EXTRA','FINITE-PRODUCT-KERNEL','ORDINARY-TOP-PROJECTION','EDGE-ORBIT-BOUND','ORBIT-LINEAR-MINIMUM','ORDINARY-LINEAR-MINIMUM','POSITIVE-FIBRE-FIVE','PERIOD-MODALITY-SHARP','PERIOD-TWO-DIVISOR-EXCESS','REFLECTION-SHORT-PATHS','AXIS-BAR-EIGHTEEN','NORMAL-THREE-COEFFICIENTS','BAR-FIFTY-ONE-RESIDUAL','FINITE-BRANCH-FORTY-NINE','FINITE-ONLY-BAR-RESIDUAL','BAR-FORTY-NINE-DETERMINANT','FINITE-INDETERMINATE-QUARTICS','OCTIC-TRACE-PURITY','HOMOTOPY-QUANTUM-CORANKS','HOMOTOPY-ALL-MINORS','HOMOTOPY-ANY-BLOCK','CENTRAL-VOLUME-ORDER','SIXTEEN-ORDERS-NORMAL-BASE','STAFFORD-UNIFORM-HZERO','STAFFORD-NORMAL-CYCLIC','STAFFORD-MARK-COLLISIONS','ELLIPTIC-GRADED-LENGTHS','ELLIPTIC-FORGETTING-INERTIA','ELLIPTIC-CLOSED-GRADED-LIFTS','ELLIPTIC-BOUNDARY-TRACE-RINGS','ELLIPTIC-GRADED-ACTUAL-LENGTHS','ELLIPTIC-TOTAL-GRADED-CLOSURE','ELLIPTIC-EDGE-NORMAL','ELLIPTIC-EDGE-POLARIZATION','ELLIPTIC-JOINT-GRAPH','GRADED-POSITIVE-BOUNDARY-COUNT','GRADED-MAXIMAL-FINITE-OPEN','GRADED-QUANTUM-DISCRIMINANT-FIBER','GRADED-QUANTUM-SIMPLE-SPECTRUM','GRADED-INTERSECTION-PRODUCT','GRADED-ACTUAL-SPECTRAL-SETS','GRADED-COLLISION-TESTS','GRADED-UNIVERSAL-TESTS','GRADED-SPECTRAL-CONDUCTORS','GRADED-PRIMITIVE-STABILITY','GRADED-PRIMITIVE-FOUR','EDGE-NORM-INTERSECTIONS','SIMULTANEOUS-EDGE-TRIANGLE','RANK-BRANCH-BITS','RANK-BRANCH-PRIMES','COMPONENT-FIELD-BITS','COMPONENT-FIELD-COUNTS','QUARTIC-ADDITIVE-DIRECTION','FIXED-DOUBLE-DIRECTION','FIXED-POINT-NEGATIVE','FIXED-POINT-DETECTOR','FIXED-CONCURRENT-LENGTHS','FIXED-SECOND-JET','FIXED-CONCURRENT-ORBITS','FIXED-SPATIAL-LIST','FIXED-LENGTH-LCI','FIXED-CONCURRENT-FIBERS','FIXED-GLOBAL-EXCEPTIONS','FIXED-ALL-CURVE-JETS','FIXED-UNIVERSAL-JETS','FIXED-TWO-ALGORITHM','FIXED-TWO-SHARP','FIXED-FIVE-BRANCH-CONTACT','FIXED-FIVE-COLLISION','FIXED-ALL-LENGTH-LCI','FIXED-FIVE-HILBERT','FIXED-FIVE-RESIDUE','FIXED-FIVE-SPATIAL-IDEAL','REFLECTED-QUADRANGLE-ORIENTATION','REFLECTED-QUADRANGLE-SIX','REFLECTED-QUADRANGLE-SURFACE','NODAL-CYCLE-MULTIPLIER','NODAL-CYCLE-LOCAL','NODAL-CYCLE-ORIENTATION','NODAL-SPATIAL-ORDER','NODAL-SPATIAL-ISOMORPHISM','NODAL-SPATIAL-TABLE','REDUCED-CYCLE-CHARACTER','ADDITIVE-CYCLE-FOUR','ADDITIVE-CYCLE-LINES','ALL-CYCLE-CHARACTER','NONREDUCED-CYCLE-CHAIN','NONREDUCED-CYCLE-TANGENT','NONREDUCED-CYCLE-CONE','DOUBLED-PAIR-CLASSIFICATION','DOUBLED-PAIR-KERNEL','DOUBLED-PAIR-REDUCTION','DOUBLED-WINDOWS-ALL','DOUBLED-WINDOWS-SPECIAL','DOUBLED-CHAIN-CLASSIFICATION','DOUBLED-CHAIN-KERNEL','DOUBLED-QUADRIC-COMPONENTS','DOUBLED-QUADRIC-ORBITS','DOUBLED-QUADRIC-WEIGHTS','SMOOTH-QUADRIC-NEARBY','SMOOTH-QUADRIC-PERIOD-DEFECT','SMOOTH-QUADRIC-FIBRE-RING','SMOOTH-QUADRIC-NEUTRAL','SMOOTH-QUADRIC-ORDINARY-CLASSES','SMOOTH-QUADRIC-ORDINARY-LENGTH','SMOOTH-QUADRIC-FORGETTING','SMOOTH-QUADRIC-ORDINARY-DIVISOR','STABLE-GRADED-JETS','STABLE-GRADED-576','STABLE-GRADED-TRANSFER','STABLE-GRADED-MERGER','STABLE-GRADED-MAP','GRADED-FIBRE-SINGULARITIES','GRADED-FIBRE-SURFACE','GRADED-FIBRE-NORMAL','QUANTUM-FIBRE-CURVES','QUANTUM-FIBRE-PIECES','cor:quantum-torus-normal-form','thm:quantum-two-plane-graded-fibers','QUANTUM-SPECTRAL-LENGTH','QUANTUM-FACE-COINVARIANT','QUANTUM-SPECTRAL-DEGREE','QUANTUM-GRADED-CONDUCTOR','QUANTUM-GRADED-RESTRICTION','QUANTUM-GRADED-BLOCKS','QUANTUM-ACTUAL-LENGTH','QUANTUM-EMBEDDED-CURVE','QUANTUM-LOG-DEFECT','FOUR-LINES-ALL-BOUND','FOUR-LINES-FIVE','FOUR-LINES-SIMPLE-SUMS','OPPOSITE-PAIR-BOUND','OPPOSITE-PAIR-EIGHT','OPPOSITE-PAIR-ALGEBRA','OPPOSITE-PAIR-TOTAL','OPPOSITE-TWO-DIRECTIONS','OPPOSITE-BASE-RATIO','FINITE-SINGLE-TRISECANT','ADJACENT-PAIR-BOUND','ADJACENT-ONE-SIDE','SINGLE-LINE-RATIO-BOUND','SINGLE-LINE-RATIO-SQUARES','SINGLE-LINE-RATIO-BASE','SINGLE-LINE-WALSH','SINGLE-LINE-UNIT-BOUND','SINGLE-LINE-UNIT-TRACES','SINGLE-LINE-UNIT-SPLIT','ADJACENT-INVERTIBLE-BOUND','ADJACENT-INVERTIBLE-PIVOTS','ADJACENT-INVERTIBLE-CHARTS','ADJACENT-UNIT-TOTAL','ADJACENT-UNIT-RANK','ADJACENT-UNIT-CHARTS','SINGLE-INVERTIBLE-BOUND','SINGLE-INVERTIBLE-BASE','SINGLE-INVERTIBLE-CENTRALIZER','SINGLE-INVERTIBLE-TRACES','SINGLE-COMMUTING-BOUND','SINGLE-COMMUTING-EXCHANGE','SINGLE-COMMUTING-RESTRICTION','SINGLE-COMPARISON-BOUND','SINGLE-COMPARISON-KERNEL','SINGLE-COMPARISON-LINE','SINGLE-COMPARISON-EXTENSION','SINGLE-COMPARISON-COST','SINGLE-COMPARISON-SPECIAL','SINGLE-COMPARISON-ROW','SINGLE-TRISECANT-UNIFORM','SINGLE-EIGENROW-BOUND','SINGLE-EIGENROW-ALTERNATIVES','SINGLE-EIGENROW-ZERO','FOUR-EDGES-PURE-BOUND','FOUR-EDGES-ONE-BASE','FOUR-EDGES-PURE-TRACE','FOUR-EDGES-EIGHTH-BOUND','FOUR-EDGES-EIGHTH-BASE','FOUR-EDGES-EIGHTH','FOUR-EDGES-UNIT-SIDES','FOUR-EDGES-UNIT-BOUND','FOUR-EDGES-UNIPOTENT-CONSTANTS','FOUR-EDGES-UNIPOTENT-DET','FOUR-EDGES-UNIPOTENT-BASE','FOUR-DISTINCT-TOTAL','FOUR-DISTINCT-GENERAL','FOUR-DISTINCT-PLANES','FOUR-DISTINCT-CONSTANTS','FOUR-DISTINCT-COUNT','THREE-UPDATE-GLOBAL','THREE-UPDATE-RANK','THREE-UPDATE-INPUT','THREE-UPDATE-PLANES','ADJACENT-FORMULA-SMALL','ADJACENT-FORMULA-DET','ADJACENT-FORMULA-BASE','ADJACENT-CROSS-TOTAL','ADJACENT-CROSS-SEVEN','ADJACENT-CROSS-INCIDENCE','ADJACENT-CROSS-INPUT','ADJACENT-EXTENSION-REDUCTION','ADJACENT-EXTENSION-TOTAL','ADJACENT-EXTENSION-COEFFICIENTS','ADJACENT-EXTENSION-LINES','ADJACENT-REVERSAL-TOTAL','ADJACENT-REVERSAL-BASE','ADJACENT-SYMMETRIC-BOUND','ADJACENT-SYMMETRIC-UPDATE','ADJACENT-SYMMETRIC-CENTER','ADJACENT-LIMIT-WALSH','ADJACENT-LIMIT-ZERO-PAIR','ADJACENT-LIMIT-TOTAL','ADJACENT-LIMIT-BOTH','ADJACENT-LIMIT-BOUND','ADJACENT-LIMIT-TWO','OPPOSITE-SPAN-EDGES','OPPOSITE-SPAN-SIMULTANEOUS','OPPOSITE-SPAN-FULL','OPPOSITE-SPAN-PAIR','INVERTIBLE-SPAN-VANISHING','INVERTIBLE-SPAN-BOUND','INVERTIBLE-SPAN-EIGHTFOLD','INVERTIBLE-SPAN-SYMMETRY','INVERTIBLE-SPAN-SCALARS','INVERTIBLE-SPAN-RANK-ONE','RANK-ONE-CONTRACTION-EXCLUDED','RANK-ONE-CONTRACTION-BOUND','RANK-ONE-CONTRACTION-NULL','RANK-ONE-CONTRACTION-SYMMETRIC','SCALAR-POLARIZATION-COMMUTE','SCALAR-POLARIZATION-PLANE','SCALAR-POLARIZATION-DIRECTION','SCALAR-POLARIZATION-TRACES','SCALAR-DISCRIMINANT-NINE','SCALAR-DISCRIMINANT-BOUND','SCALAR-DISCRIMINANT-REDUCED','SCALAR-DISCRIMINANT-UNIT','EDGE-SUPPORT-LINES','EDGE-SUPPORT-SPLIT','EDGE-SUPPORT-ISOLATED','EDGE-SUPPORT-BOUND','EDGE-SUPPORT-FAMILY','TRISECANT-PROJECTION-RANK','TRISECANT-PROJECTION-ADJACENT','TRISECANT-PROJECTION-LOSS','TRISECANT-PROJECTION-LIFT','TRISECANT-PROJECTION-MIXED','OPPOSITE-IMAGE-BOUND','OPPOSITE-TRACE-PLANE','OPPOSITE-PROJECTION-MIXED','WEIGHT-COVER-SEVENTEEN','WEIGHT-COVER-SCALING','WEIGHT-COVER-ONE','WEIGHT-COVER-EIGHT','WEIGHT-COVER-FINITE','MIXED-WEIGHT-BASE','MIXED-WEIGHT-TOTAL','MIXED-WEIGHT-WALSH','MIXED-WEIGHT-NONZERO','RADIAL-PENCILS-NODES','RADIAL-PENCILS-TEST','RADIAL-PENCILS-CURVE','RADIAL-PENCILS-ALL','MARK-ROWS-TWELVE','MARK-ROWS-TEST','MARK-ROWS-LABELS','MARK-ROWS-BALL','MARK-ROWS-SYMMETRIC','TENSOR-FLAGS-NINE','TENSOR-FLAGS-CHOICE','TENSOR-FLAGS-NORMAL','TENSOR-FLAGS-COUNT','LARGE-DIAGONAL-VOLUME','LARGE-DIAGONAL-TRIPLES','LARGE-DIAGONAL-UNIQUE','LARGE-DIAGONAL-ORDERS','LARGE-DIAGONAL-LIFTS','FINITE-TORUS-DISCRETE','FINITE-TORUS-LINEAR','FINITE-TORUS-THREE','FINITE-TORUS-CENTRALIZERS','FINITE-TORUS-TWISTS','CYCLIC-TERNARY-HESSE','CYCLIC-TERNARY-REGULAR','POISSON-DIVISORIAL-EQUATIONS','POISSON-DIVISORIAL-THREE','POISSON-DIVISORIAL-MEETS','POLYNOMIAL-SIX-RANK-OPEN','POLYNOMIAL-SIX-LIE','POLYNOMIAL-SIX-LOG','POLYNOMIAL-SIX-MODELS','TWO-MARK-SHARP-PROJECTION','TWO-MARK-SHARP-PENCIL','CONIC-CONTRACTED-VALUES','CONIC-INPUT-LENGTHS','CONIC-MARK-COUNT','POISSON-PLANE-CHERN','POISSON-SKEW-NORMAL','POISSON-LINEAR-INCIDENCE','POISSON-LINEAR-COVECTOR','POISSON-LINEAR-VECTOR','POISSON-SIX-COVER','ORBIT-FINITE-VECTORS','ORBIT-MODULE-COMPLETION','ORBIT-CARTESIAN-NEIGHBOURHOOD','POISSON-UNREDUCED-COMPLETION','POISSON-NULL-CENTRAL-GRAPH','POISSON-NULL-HIGH-SUPPORT','POISSON-NULL-FIVE','EXCEPTIONAL-CUBIC-GRAPH','EXCEPTIONAL-CUBIC-TRANSPORT','EXCEPTIONAL-CUBIC-MINIMAL','POISSON-CUBIC-COUPLING','POISSON-SIMULTANEOUS-DEGREE','TWO-MARK-JOINT-POLES','TWO-MARK-GENUS-FIVE','TWO-MARK-SINGLE-DIVISOR','TWO-MARK-FOUR-TANGENTS','TWO-MARK-DIVISOR-NORMALIZATION','WALSH-PAIR-PROJECTIVIZATION','WALSH-ORDERED-PAIR-RATIONALITY','WALSH-ORDERED-PAIR-EXAMPLE','EDGE-NORM-ONE-BRANCH','EDGE-NORM-STOP','EDGE-NORM-ADAPTIVE','EDGE-SEVENTEEN-ARCS','EDGE-NORM-QUERY','EDGE-QUADRATIC-QUERY','EDGE-FORTY-SIX-QUERIES','EDGE-FRAME-BASE','EDGE-FRAME-DEGREE','EDGE-FRAME-PROFILE','EDGE-DEGREE-BUDGET','EDGE-FOUR-POLARIZATIONS','EDGE-PLANE-PROFILE','EDGE-PLANE-SPECIALIZATION','EDGE-PLANE-LENGTH','EDGE-SPATIAL-REDUCTION','EDGE-SPATIAL-EXCEPTIONS','EDGE-SPATIAL-COVER','EDGE-PLANE-FOUR-QUADRICS','EDGE-SURFACE-RESIDUAL','EDGE-DEGREE-SPECTRUM','EDGE-THREE-SIXTHS','EDGE-GENERIC-DEGREES','EDGE-SMALL-DEGREE-COVERAGE','CLIFFORD-KOSZUL-TANGENT','CLIFFORD-KOSZUL-CONE','CLIFFORD-KOSZUL-AMBIENT','CLIFFORD-KOSZUL-SMALL','CLIFFORD-BLOCK-ALGEBRA','CLIFFORD-BLOCK-GENUS','CLIFFORD-BLOCK-STRATA','CLIFFORD-BLOCK-CENTRAL','CLIFFORD-BLOCK-SQUARE','CLIFFORD-BLOCK-INCIDENCE','CLIFFORD-MIXED-OBSTRUCTION','CLIFFORD-MIXED-RANKS','CLIFFORD-TWO-BLOCK-RING','FINITE-PLANE-LENGTH-GAP','FINITE-TANGENT-SYMBOL','FINITE-TANGENT-PLANE-PAIR','FINITE-LINE-COLON','FINITE-PENCIL-POLAR','FINITE-VERTEX-NET','FINITE-VERTEX-DIRECT','FINITE-NORMAL-CONTACT','FINITE-CURVE-CONTACT','FINITE-TEN-CONTACT','FINITE-COFACTOR-TOUCH','FINITE-COFACTOR-NO-PLANE','FINITE-PLANAR-COFACTOR-FREE','FINITE-SHORT-CONORMAL-UNIT','FINITE-SPLIT-ALL-EXCLUSION','FINITE-TWO-COLUMNS-ALL','FINITE-VERTEX-RESTRICTION','FINITE-VERTEX-INITIAL','FINITE-ALL-COFACTOR-FINITE','FINITE-GALE-ALL-ROOTS','FINITE-GALE-ALL-ORDERS','FINITE-GALE-ALL-FITTING','FINITE-GALE-THREE-ROOTS','FINITE-MIXED-EXCHANGE','FINITE-MIXED-SUPPORT-EMBEDDING','FINITE-MIXED-SUPPORT-INVOLUTION','INDEXED-CHAIN-PAIRING','INDEXED-TOP-RATIO','INDEXED-FAMILY-RECONSTRUCTION','INDEXED-FAMILY-SCALARS','RESIDUE-FIELD-WINDOW','RESIDUE-FIELD-SOCLE','RESIDUE-FIELD-ORDERED-PAIR','BINARY-PENCIL-MATRIX','BINARY-PENCIL-IMMERSION','BINARY-PENCIL-WINDOW','BINARY-PENCIL-PRIMES','BINARY-SEVEN-ANNIHILATOR','BINARY-SEVEN-EXCESS','BINARY-SEVEN-SHARP','AXIS-BINARY-EVEN','AXIS-BINARY-SEVEN','AXIS-SEVEN-RESIDUAL','AXIS-QUARTIC-END','AXIS-QUARTIC-THIRTEEN','AXIS-QUARTIC-NINE','CORRIDOR-NINE','CORRIDOR-SIX','CORRIDOR-UNLABELLED','CORRIDOR-CONTACT-RESTRICTION','CORRIDOR-SPLIT-DEFECT','CORRIDOR-NO-CUBIC-ROW','CORRIDOR-CONTACT-ROWS','CORRIDOR-CONIC-ROWS','CORRIDOR-LINE-ROWS','CORRIDOR-QUADRIC-SIX','CORRIDOR-PLANE-KERNEL','CORRIDOR-LOCAL-PENCIL','CORRIDOR-DIRECTIONS','CORRIDOR-CUBIC-PAIR','CORRIDOR-DIRECT','ENDPOINT-SEVEN-MODULE','ENDPOINT-SEVEN-GROWTH','ENDPOINT-SEVEN-AS','ENDPOINT-OPPOSITE-DIMENSION','ENDPOINT-EIGHTEEN','ENDPOINT-FOUR-LENGTHS','ENDPOINT-CURVE-FOUR-LENGTHS','ENDPOINT-THREE-LINES','ENDPOINT-NORMAL-SURFACE','ENDPOINT-POSITIVE','FINITE-SIX-AUTOMATIC','FINITE-SEVEN-LIFT','FINITE-SIX-RECOGNITION','GLOBAL-THIRTY-NINE','FINITE-TANGENT-PENCIL','FINITE-TANGENT-EDGE-DIRECT','FINITE-TANGENT-DIRECT','PRINCIPAL-SCROLL-LIFT','PRINCIPAL-TRISECANT','PRINCIPAL-FINITE-ROUTE','PUNCTURED-CASIMIR-SUMMAND','PUNCTURED-HOMOTOPY-EXTENSION','OCTIC-NINE-HOMOTOPY','FINITE-OCTIC-NINE','PUNCTURED-THREE-HOMOTOPIES','FIVE-UNCONDITIONAL-HOMOTOPIES','FINITE-EVERY-QUARTIC-LIMIT','FOUR-EARLY-ONE-LATE','FINITE-OCTIC-BASE-CURVE','PUNCTURED-NONCENTRAL-CUT','FOUR-CENTRAL-ONE-TRACE','FINITE-ALL-TRACE-LIMITS','FINITE-TRACE-AT-INFINITY','FINITE-TRACE-DEFICIENT-VERTICES','FINITE-TRACE-SINGLE-DEFECT','FINITE-TRACE-ROOT-COVER','FINITE-TRACE-THREE-FRAMES','FINITE-TRACE-DEFECT-DIMENSION','FINITE-TRACE-UNCONDITIONAL-CURVE','ORDINARY-INCIDENCE-BOUND','EDGE-SECOND-CENTER','EDGE-INCIDENCE-BOUND','EDGE-OMIT-ONE','EDGE-CENTROID','EDGE-ELEVEN','EDGE-ELEVEN-SAMPLES','SAMPLE-TOWER-AVOIDANCE','SAMPLE-DEGREE-PROBABILITY','EDGE-SAMPLE-JOIN-DEGREE','EDGE-SAMPLE-TOWER']
while True:
    r97,_,_=trace(ROOT,roots97,include_statements=True)
    assert not r97['summary']['cycle']
    nodes97=r97['nodes']
    missing=sorted({w for v in nodes97 for w in link[v] if w not in nodes97})
    print(len(nodes97),missing,flush=True)
    if not missing:break
    roots97+=missing
TopologicalSorter({k:set(v['declared']+v['proof_refs']+v['locations'])|link[k]
                   for k,v in nodes97.items()}).prepare()
print(len(nodes97),r97['other_inputs'])
p97=review_plan(roots97,extended=True)
local97={k:c for k,c in p97.items() if k.startswith('verify_') and not k.startswith('verify_external_')}
assert all(expanded[k]==c for k,c in local97.items() if k in expanded)
edge72={'verify_transpose_edge_surfaces':[['computations/verify_transpose_edge_surfaces.py']]}
assert all(local97[k]==c and k not in expanded for k,c in edge72.items())
new97={k:c for k,c in local97.items() if k not in expanded and k not in edge72}
extra84={'verify_central_pbw_support_one_hzero_stafford':[['computations/verify_central_pbw_support_one_hzero_stafford.py']]}
assert all(new97[k]==c for k,c in extra84.items())
new97={k:c for k,c in new97.items() if k not in extra84}
extra86={'verify_pure_square_graded_root_orbits': [['computations/verify_pure_square_graded_root_orbits.py']]}
assert all(new97[k]==c for k,c in extra86.items())
new97={k:c for k,c in new97.items() if k not in extra86}
extra99={'verify_pure_planar_graphs': [['computations/verify_pure_planar_graphs.py']], 'verify_sextic_cross_ratios': [['computations/verify_sextic_cross_ratios.py']], 'verify_sextic_line_overlap': [['computations/verify_sextic_line_overlap.py']], 'verify_sextic_nonreduced': [['computations/verify_sextic_nonreduced.py']]}
assert all(new97[k]==c for k,c in extra99.items())
new97={k:c for k,c in new97.items() if k not in extra99}
extra113={'verify_quadric_attraction': [['computations/verify_quadric_attraction.py']]}
assert all(new97[k]==c for k,c in extra113.items())
new97={k:c for k,c in new97.items() if k not in extra113}
extra190={'verify_common_cubic_walsh': [['computations/verify_common_cubic_walsh.py']], 'verify_double_sextic_walsh': [['computations/verify_double_sextic_walsh.py']], 'verify_edge_partial_transpose': [['computations/verify_edge_partial_transpose.py']], 'verify_finite_cut_point_pairings': [['computations/verify_finite_cut_point_pairings.py']], 'verify_finite_edge_projection_examples': [['computations/verify_finite_edge_projection_examples.py']], 'verify_finite_nodal_cuspidal_marks': [['computations/verify_finite_nodal_cuspidal_marks.py']], 'verify_opposite_root_triple_octics': [['computations/verify_opposite_root_triple_octics.py']], 'verify_tangent_determinantal_octics': [['computations/verify_tangent_determinantal_octics.py']], 'verify_three_exterior_spaces': [['computations/verify_three_exterior_spaces.py']], 'verify_veronese_rank_differential': [['computations/verify_veronese_rank_differential.py']], 'verify_veronese_scalar_pencils': [['computations/verify_veronese_scalar_pencils.py']]}
assert all(new97[k]==c for k,c in extra190.items())
new97={k:c for k,c in new97.items() if k not in extra190}
assert digest(new97)=='a8299be6fbd2631ed27e8415e26abcef0ecb4540cd05733b088e0129bdac7c3d'
all_jobs=expanded|new97|edge72|extra84|extra86|extra99|extra113|extra190
assert digest(expanded|new97)=='3d7f362208af6625e196ce9da23a7c67727bff889766fbe1fa5c69a1f58c6be6'
assert digest(all_jobs)=='8e9e143c5285a8829be70dfa4bca9b8da0f83525376592fd825a4a1d9c098f63'
assert not expand(roots97,set())
if os.getenv('NC_P3_POSITIVE'):
    out97=Path(os.environ['NC_P3_POSITIVE']).resolve()
    if not out97.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out97),*roots97,
                        *[a for k in sorted(new97) for a in ('--only',k)]],check=True)
    assert readplan(out97)==new97
    print(check(new97,[out97]),replay_inputs.compare(ROOT,[out97]))
if os.getenv('NC_P3_EDGE'):
    out72=Path(os.environ['NC_P3_EDGE']).resolve()
    if not out72.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out72),'PERIOD-TWO-DIVISOR-EXCESS',
                        '--only','verify_transpose_edge_surfaces'],check=True)
    assert readplan(out72)==edge72
    print(check(edge72,[out72]),replay_inputs.compare(ROOT,[out72]))

if os.getenv('NC_P3_STAFFORD'):
    out84=Path(os.environ['NC_P3_STAFFORD']).resolve()
    if not out84.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out84),*roots97,
                        '--only',*extra84],check=True)
    assert readplan(out84)==extra84
    print(check(extra84,[out84]),replay_inputs.compare(ROOT,[out84]))
if os.getenv('NC_P3_ROOTS'):
    out86=Path(os.environ['NC_P3_ROOTS']).resolve()
    if not out86.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out86),*roots97,
                        '--only',*extra86],check=True)
    assert readplan(out86)==extra86
    print(check(extra86,[out86]),replay_inputs.compare(ROOT,[out86]))
if os.getenv('NC_P3_SEXTIC'):
    out99=Path(os.environ['NC_P3_SEXTIC']).resolve()
    if not out99.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out99),*roots97,
                        *[a for k in sorted(extra99) for a in ('--only',k)]],check=True)
    assert readplan(out99)==extra99
    print(check(extra99,[out99]),replay_inputs.compare(ROOT,[out99]))
if os.getenv('NC_P3_QUADRIC'):
    out113=Path(os.environ['NC_P3_QUADRIC']).resolve()
    if not out113.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out113),*roots97,
                        *[a for k in sorted(extra113) for a in ('--only',k)]],check=True)
    assert readplan(out113)==extra113
    print(check(extra113,[out113]),replay_inputs.compare(ROOT,[out113]))
if os.getenv('NC_P3_GALE'):
    out190=Path(os.environ['NC_P3_GALE']).resolve()
    if not out190.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out190),*roots97,
                        *[a for k in sorted(extra190) for a in ('--only',k)]],check=True)
    assert readplan(out190)==extra190
    print(check(extra190,[out190]),replay_inputs.compare(ROOT,[out190]))
```

## 三次元接点の反対階数と二次商

[位数4の基底](../../sections/flag_opposite_net.tex)について重み0の全巡回軌道を生成し、
隣接商の全行と反対切断を照合する。他の二重みは変数の巡回置換で得る。
積の条件は有理関数体上の多項式剰余で検査し、割るのは本文で零を除いた数式だけである。
特に平方係数では割らない。最後は滑らかな場合の二次商の式を検査する。
出力は `PASS cyclic blocks, net and quotient` である。

```sh
python3 - <<'PY'
import sympy as s
from itertools import product
from collections import defaultdict
I=range(3)
b=s.symbols('b')
C=s.symbols('c:3')
def matrices(b,C,k):
  K=defaultdict(list)
  for v in product(I,repeat=4):
    if sum(v)%3==k:
      K[min(v[l:]+v[:l] for l in range(4))].append(v)
  rows=[(i,j,l,m)for i,j,l,m in product(I,repeat=4) if (j-i)%3!=1 and (m-l)%3!=1 and (i+j+l+m)%3==k]
  def red(i,j):
    if (j-i)%3!=1:return {(i,j):s.S.One}
    k=(i+2)%3
    return {(j,i):-b,(k,k):-C[k]}
  def dual(i,j):
    return (1+b) if i==j else -C[(-i-j)%3]
  labels=sorted(K.keys())
  Q=s.zeros(len(rows),len(K));A=s.zeros(3,len(K))
  for i,w in enumerate(labels):
    for v in K[w]:
      a,c,d,e=v
      for p,f in red(a,c).items():
        for q,g in red(d,e).items():
          Q[rows.index(p+q),i]+=f*g
      A[(-a-d)%3,i]+=dual(a,d)*dual(c,e)
  return labels,Q,A
labels,Q,A=matrices(b,C,0)
assert [''.join(map(str,l)) for l in labels]=='0000 0012 0021 0102 0111 0222 1122 1212'.split()
c,d,e=C
a=s.symbols('a:8')
v=s.Matrix(a)
v[1]=0
p,q,r,t,h,j,z=[v[i] for i in (0,2,3,4,5,6,7)]
assert set(map(s.expand,Q*v))==set(map(s.expand,[
 p+c*c*z,q-c*j+b*c*z,q-2*b*r,(1-b)*h-e*r,(1-b)*t-d*r,
 j-e*t-d*h,(1+b*b)*z-2*b*j]))
u=b*(1+b*b)/(1+b)
r=c*(1-b*b)/(4*b*b)
v=s.Matrix([-c*c,0,2*b*r,r,d*r/(1-b),e*r/(1-b),(1+b*b)/(2*b),1])
def reduce_u(f):
    return s.Poly(s.together(f).as_numer_denom()[0],c,d,e,domain=s.QQ.frac_field(b)).rem(
        s.Poly(c*d*e-u,c,d,e,domain=s.QQ.frac_field(b))).is_zero
fac=-(b-1)**2*(b*b+b+1)/b
assert all(map(reduce_u,Q*v)) and all(map(reduce_u,A*v-fac*s.Matrix([c*c/b,1,1])))
R=u**2/b**3
w=(1+b**3+u)/b
x=s.symbols('x')
z=b*(b+1)/((b-1)**2*(b*b+4*b+1))
assert s.factor(z+(b+1)/(6*b-w*(b+1)))==0
f=-1+6*w*x-9*w*w*x**2+4*(w**3-27*u)*x**3
a,h,j,n=map(s.factor,s.Poly(f.subs(x,x+z),x).all_coeffs())
L=(b-1)**6*(b+1)**2*(b*b+1)*(b*b+4*b+1)**3/(16*b**2*(b*b+b+1)**6)
K=(R+2)**3/R
assert n==0 and s.factor(h*h/(a*j)-4-L)==0
assert s.factor(K*(K+216)**3/(K-27)**3-16*(L+16)**3/L**2)==0
assert s.factor((1+b**3+u)**3-27*b**3*u-
    (b-1)**2*(b*b+b+1)**4*(b*b+4*b+1)/(b+1)**3)==0
print('PASS cyclic blocks, net and quotient')
PY
```

## 位数2の反対階数と例外の指標

[周期一の成分](../../sections/flag_period_planes.tex)で使う隣接商と反対切断を
重み0で平方係数の多項式として検算する。続いて位数4作用のある一つの
Weierstrass模型で全81語を生成し、巡回軌道ごとの列を有理数上で掃き出す。
出力は巡回符号、重み、列数、階数、挿入を除いた次元の順であり、
最終列は上から 0,1,1,1,2,1,1,2 となる。

```sh
python3 - <<'PY'
import sympy as s
from itertools import product
C=s.symbols('c:3')
def red(i,j):
 if (j-i)%3!=1:return {(i,j):1}
 k=(i+2)%3
 return {(j,i):-1,(k,k):-C[k]}
def make(sign):
 words=[w for w in product(range(3),repeat=4) if sum(w)%3==0]
 ro=lambda w,k:w[k:]+w[:k]
 rows=[w for w in words if (w[1]-w[0])%3!=1 and (w[3]-w[2])%3!=1]
 labels=[w for w in words if min(ro(w,i) for i in range(4))==w]
 v=list(s.symbols("a:8"))
 if sign==-1:v[0]=0
 else:v[1]=0
 Q=s.zeros(12,1);A=s.zeros(12,1)
 for w in words:
  l=min(ro(w,i)for i in range(4))
  c=sign**next(i for i in range(4)if ro(w,i)==l)*v[labels.index(l)]
  i,j,k,h=w
  for M,(u,t,y,z) in [(Q,w),(A,(i,k,j,h))]:
   for a,p in red(u,t).items():
    for b,q in red(y,z).items():M[rows.index(a+b)]+=p*q*c

 X,Y,Z=s.symbols('X Y Z')
 if sign==1:
  l=C[2]*X+C[1]*Y
  coeff=[-l*C[0]**2,0,0,0,X,Y,l,l]
  target=s.zeros(12,1)
 else:
  l=C[0]*Z/2
  coeff=[0,l,-l,0,-C[1]*l/2,C[2]*l/2,0,Z]
  target=s.zeros(12,1)
  target[rows.index((1,1,2,2))]=Z*(1-s.prod(C))
  target[rows.index((2,2,1,1))]=-Z*(1-s.prod(C))
 sub=dict(zip(s.symbols('a:8'),coeff))
 assert Q.subs(sub).applyfunc(s.expand)==s.zeros(12,1)
 assert (A.subs(sub)-target).applyfunc(s.expand)==s.zeros(12,1)
for sign in [1,-1]:make(sign)
from collections import defaultdict, Counter
I=range(3)
def q(i,j):
 return {(0,0):{(1,1):-1},(0,1):{(1,0):-1,(2,2):-1},(1,2):{(2,1):-1}}.get((i,j),{(i,j):1})
def wt(w):return sum((0,2,1)[i] for i in w)%4
for sign in [-1,1]:
 cols=defaultdict(list)
 for w in product(I,repeat=4):
  c=[w[i:]+w[:i] for i in range(4)]
  if w!=min(c) or (sign==-1 and len(set(c))==1):continue
  p=Counter()
  for l,(i,j,k,m) in enumerate(c):
   for a,x in q(i,j).items():
    for b,y in q(k,m).items():p[a+b]+=sign**l*x*y
  cols[wt(w)].append(p)
 for j in range(4):
  v=cols[j]
  A=s.Matrix([[p[k] for p in v] for k in sorted(set().union(*v))])
  r=A.rank()

  pair=([5,5,6,5],[4,3,4,4]) if sign<0 else ([8,5,6,5],[5,3,4,3])
  assert (len(v),r)==(pair[0][j],pair[1][j])
  print(sign,j,len(v),r,len(v)-r-(j!=3))
PY
```

## 三角形の全有限台と対角安定群

[通常ファイバーの上界](../../sections/flag_period_planes.tex)の三角形の場合を
別の方法で照合する。各行の非空な台は7通りで、三つの頂点の有限条件を課す。
非零の各係数を固定する対角群は重み格子の余核の双対であり、
重みの和が各行で1なので共通スカラーを一意に調整した射影安定群の対角部分に一致する。
三行小行列式の最大公約数で位数を求める。位数1が172通り、3が6通り、7が2通りである。
交換が安定する条件と周期条件は別途係数を比較する。

```sh
python3 - <<'PY'
from itertools import product,combinations
from math import gcd
from collections import Counter
I=range(3)
def weight(a,s):
 v=[0]*3
 v[a]=-1
 v[(a+1)%3]=s
 v[(a+2)%3]=2-s
 return v
def det(a,b,c):
 return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in I)
counts=Counter()
for rows in product(range(1,8),repeat=3):
 supp={(a,s) for a in I for s in I if rows[a]&(1<<s)}
 if any(((j-1)%3,2) not in supp and ((j-2)%3,0) not in supp for j in I):continue
 d=gcd(*(det(*cols) for cols in combinations([weight(*x) for x in supp],3)))
 assert d in (1,3,7)
 if d==7:assert any(supp=={(a,s) for a in I} for s in [0,2])
 if d==3:
  assert any({(a,0),((a+1)%3,2),((a+2)%3,2),((a+2)%3,0)}<=supp
    <= {(a,0),((a+1)%3,2)}|{((a+2)%3,s) for s in I} for a in I)
 counts[d]+=1
print(sorted(counts.items()))
PY
```

## 再計算の入力と原稿の追加照合

[全参照の検査](manuscript-links.md)で852群の all_jobs を作った後に続ける。計算とスクリプト等の2446ファイルの外にある
五次曲線の証明書もここで照合する。三つの原稿との比較は引数なしの通常計算に含まれず、
[交叉の照合手順](incidence.md)の追加検査である。
以下の静的探索は先頭の実行ファイルから computations 内の同名モジュールへの明示的な import を追う。
動的な読込みや外部プログラムを全て記録するものではない。
929ファイルで26通りの読込み候補がある。矩形の因子表の読込みは直接実行の分岐だけにあり、
この計画では同モジュールの関数だけを使う。引数 CERT は同じ群の先行コマンドの出力である。
五次曲線では四組の各86ピボット、交叉では空集合を除く131071部分集合まで確認する。

~~~python
from pathlib import Path
import ast,hashlib,subprocess,sys
assert __debug__
q={c[0] for commands in all_jobs.values() for c in commands}
assert 'computations/verify_rectangular_surface_cut_charts.py' not in q
assert all_jobs['verify_higher_incidence']==[['computations/verify_higher_incidence.py']]
assert all_jobs['verify_uniform_positive_quintics']==[['computations/verify_uniform_positive_quintics.py']]
seen=set()
reads=set()
while q:
    file=q.pop()
    if file in seen:continue
    seen.add(file)
    tree=ast.parse(Path(file).read_text())
    for n in ast.walk(tree):
        if isinstance(n,(ast.Import,ast.ImportFrom)):
            for name in ([n.module] if isinstance(n,ast.ImportFrom) else [p.name for p in n.names]):
                other='computations/'+name+'.py'
                if Path(other).is_file():q.add(other)
        if isinstance(n,ast.Call):
            name=n.func.attr if isinstance(n.func,ast.Attribute) else getattr(n.func,'id','')
            if name in ('read_text','read_bytes','open','load','exec','import_module','__import__'):
                reads.add((file,ast.unparse(n)))
        if isinstance(n,ast.Assert):
            assert not isinstance(n.test,(ast.Tuple,ast.List,ast.Constant))
print('static',len(seen),len(reads))
print(*sorted(reads),sep='\n')
bound_files=['research/fixed_quintic_pivot_certificate.json',
             'sections/global_as_orbits.tex','sections/negative_walsh.tex',
             'sections/higher_incidence.tex','computations/verify_higher_incidence.py',
             'computations/verify_uniform_positive_quintics.py']
def fingerprint():
    return {p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in bound_files}
fingerprints=fingerprint()
print(fingerprints,flush=True)
for args in (['computations/verify_higher_incidence.py','--tables'],
             ['computations/verify_uniform_positive_quintics.py']):
    subprocess.run([sys.executable,*args],check=True)
assert fingerprints==fingerprint()
print('PASS supplementary inputs')
~~~
