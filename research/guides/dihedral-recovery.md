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

数学版2511の監査。全通常成分の集計を比較用の独立した入力に移し、
三箇所の条件付き結論では必要な最大次元・最大成分数だけを仮定する。
十座標の結論に必要な次元の仮定と、その仮定を満たすことの証明は別々に追う。
台帳、証明、命題文、展開指定のほか「前の補題」等を直前の同種の命題で補う。
最後は候補を拾うための近似であり、数学的な参照の網羅や論証の正しさは保証しない。

次の十六の入口からは共通して graded-source-totals に達しない。
ordinary-maximal-internal だけが seventeen-distinct-as-components と固定版の個別結果に達する。
実際に ordinary-dimension-internal、ordinary-dimension-residual、
nonscalar-ordinary-dimension、eighth-stationary-total を通り、
位数八の鉛筆の比較等に及ぶ。この入口に外部検算名57件がある。
最大二成分の証明が全通常成分表を仮定しないことから、固定出典全体からの独立は導かない。

残り十五入口の和は2200節点、694ファイル、スクリプト名620、外部検算名ゼロ。
class-coordinates、coordinates-incidence、ten-class-coordinates は順に2173、2174、2174節点。
出典名の検索は証明後の比較段落まで含む。primary-four-sixteen の直後の direct323、325 は
以前の帰着との比較で、intrinsic-order-eight-bound が別証明を与える。
moduli_jets と moduli_certificate は当リポジトリの検算とその入力である。
外部計算の実行や未記載の依存の排除を意味しない。

```bash
PYTHONPATH=scripts python3 -P - <<'PY'
from classification_dependencies import ENV_RE,LABEL_RE,NAMED_PROOF,PROOF,strip_tex_comment
from replay_classification import ROOT,ROOTS
import collections,itertools,re
def read(p):
 return '\n'.join(strip_tex_comment(l) for l in p.read_text().splitlines())
def parts(p):
 for x in re.findall(r'\\input\{([^}]+)\}',read(p)):
  y=(ROOT/'papers'/x).with_suffix('.tex').resolve()
  if y.parent.name=='sections':yield y
  else:yield from parts(y)
prev=[];bodies={}
link=collections.defaultdict(set)
paths={}
pattern=re.compile('前(の|述の|記の|段の|二|三|四|ふたつの)?(定理|補題|命題|系)')
pos={}
for path in parts(ROOT/'papers/nc-p3.tex'):
 t=read(path)
 attach=collections.defaultdict(str)
 for m in NAMED_PROOF.finditer(t):attach[m[1]]+=m[0]
 t=NAMED_PROOF.sub('',t)
 ofs=[m.start() for m in ENV_RE.finditer(t)]+[len(t)]
 for i,j in zip(ofs,ofs[1:]):
  block=t[i:j]; lab=next((k for k in LABEL_RE.findall(block) if k.startswith(('lem:','thm:','prop:','cor:'))),None)
  if not lab:continue
  paths[lab]=path.stem; bodies[lab]=block+attach[lab]
  pos[lab]=len(prev)
  z='\n'.join(PROOF.findall(block+attach[lab]))
  for m in pattern.finditer(z):
   typ={'定理':'thm','補題':'lem','命題':'prop','系':'cor'}[m[2]]
   count={'二':2,'三':3,'四':4,'ふたつの':2}.get(m[1],1)
   for x in itertools.islice((l for l in reversed(prev) if l.startswith(typ+':')),count):
    link[lab].add(x)

  prev.append(lab)
print(len(prev),len(paths),flush=True)
from classification_dependencies import index
canonical,records,members,meta,cites,files,scripts,internal,expansion,ctx=index(ROOT)
ROOTS=(*ROOTS,"thm:global-as-recognition","cor:global-graded-parameters","thm:ordinary-maximal-internal","thm:dihedral-generic-field","thm:class-coordinates","cor:coordinates-incidence","thm:ten-class-coordinates","thm:dihedral-square-recovery")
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
mask=1<<ROOTS.index("thm:ordinary-maximal-internal")
assert r["thm:seventeen-distinct-as-components"]==mask
assert all(v==mask for k,v in r.items() if k.startswith("research/"))
external={s for k in r for s in scripts[k] if "verify_external_" in s}
print("ordinary comparison",len(external))
assert len(external)==57
r={k:v for k,v in r.items() if v&~mask}
print("remaining",len(r))
flag=re.compile(r'(?i)as4|verify_external|57f6b7e|DIRECT[0-9]|MODULI_')
print('files',len({files[k] for k in r if k in files}))
for k in sorted(r):
 for line in bodies.get(k,'').replace(r'\_','_').splitlines():
    if flag.search(line):print(k,line[:110])
assert not any('verify_external_' in s for k in r for s in scripts[k])
print('script names',len({s for k in r for s in scripts[k]}))
PY
```
