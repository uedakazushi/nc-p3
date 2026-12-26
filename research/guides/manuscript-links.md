# 主原稿と台帳の参照網

[計算計画](proof-links.md)の851群の構築、[式の所属](dihedral-recovery.md)の二通りの検査に続けて同じ Python プロセスで下を実行し、計算計画の「入力」検査に戻る。
NC_P3_PARALLEL に新規出力先の絶対パスを与えると水平族の1群を実行し、既存の記録なら再照合する。852群854コマンドの計画の SHA-256 は
`8b43f68ed26f44d4efbe550e6c89523f3ef2235b6e68599f04055b5baba187f5`。

## 数え方と範囲

数学版3271でラベル付き10368ブロック、10372ラベル。台帳の正規化した識別子と複合参照先を併せた11578節点に、
65ファイルの無標識の71件を加える。ファイル全体を参照する記録からはその無標識の結果にも辺を引く。
定理・補題・命題・系の出現順を保ち、「前系」などに対して同種の直近の候補も加える。
表明中に後続結果を予告する場合や定義を指定する場合の40対を除いた。追加9対は尖点、節点、円錐、交代形、鉛筆の各結果で、
証明内にも同じ参照があれば検査を止める。計11649節点の出辺35457本について位相整列が通る。
端点60個は別に数え、式で所属先がある場合は所属先への辺も確認する。

25起点から2177節点、拡張起点から4442節点に届く。検出したローカルの verify_ 群は順に562、810。
水平族の追加は、十七成分被覆、低次数被覆、楕円曲線、水平矩形、第一の矩形の枠、同じファイルの無標識の系を通って
定理 thm:parallel-horizontal-moduli に至る参照が契機。水平族の検査は一般点での同型検査である。
ファイル単位の参照と近接候補には余分な辺があり得る。各辺が必須という主張、文章だけの暗黙の依存の網羅、
全原稿中の全計算の再実行、外部出典や数学的証明の正しさはこの検査の範囲外。

四つの起点自身と外の端点を含め、`gather` の大きさと `shortest` による最短経路を
[検証台帳](../validation.json) の `manuscript_links` に記す。改稿前には、有限二成分の補題と
Walsh交叉の必要性を経る別々の経路があった。現行の経路は
[接平面](finite-tangent-pencil.md)と[局所主切断](finite-principal-trisecant.md)の検査も続けて照合する。
旧版を調べるときはその版の参照網を作り、下の `shortest` から `print('focus',...)` までを使う。
引き続く表明は現行の経路についての検査である。

## 数学版2573で対応を修正した箇所

十五印で第二射影の中心を与える系を明示した。十四支持の階数十一には現在[単純印の二つの和](finite-principal-trisecant.md)を用いる。
負の階数に関する予告と正規性からの独立性を明確化した。三次スクロールの九つの型の系を別に参照できるようにした。
長い印の系、双対称閉包の三箇所、対称 Frobenius 座標、部分対称化、三変数の枠、単独の正の証人を含め、
台帳では11件の依存・証明先のみを訂正した。

```python
announce={
('thm:f2-cuspidal-simple-joint-profiles','cor:f2-cuspidal-two-simple-joints-excluded'),
('thm:f2-joint-nodal-simple-profiles','thm:f2-nodal-t-two-excluded'),
('thm:sectional-seventeen-cubic-cone-genus-two-hyperelliptic-balance','thm:sectional-seventeen-cubic-cone-genus-two-vertical-clusters'),
('prop:single-negative-linear-complex','cor:single-negative-ranks-three'),
('cor:single-negative-ranks-three','thm:partially-alternating-three-forms'),
*((k,'cor:fdc-all-indexed-smooth') for k in ['prop:fdc-global-reduced-pencils','cor:fdc-full-pencil-finite-base-test','thm:fdc-all-ordinary-cy-smooth','cor:fdc-indexed-two-block-test'])}
omit=preview|preface|announce
assert all(b in ctx[a]['statement_refs'] for a,b in omit)
assert not any(b in meta[a]|cites[a]|link[a]|expansion[a] for a,b in omit)
alldag={}
top=set(paths)|{canonical(k) for k in records}|{k for k,v in expansion.items() if v}
other=set()
for k in top:
 targets=meta[k]|cites[k]|link[k]|expansion[k]
 targets.update(x for x in ctx.get(k,{}).get('statement_refs',[]) if (k,x) not in omit)
 for name in eq[k]:
  if name in owner:
   if owner[name]!=k:targets.add(owner[name])
  else:other.add((k,name))
 alldag[k]=targets
alldag['prop:sharp-clifford-nine-dimensional-image'].update(['thm:central-pbw-twelve-bound','thm:sklyanin-central-pbw-full-fiber'])
for k,name in other:
 if name=='ex:quantum-tetrahedral-graded-fiber':alldag[k].add('thm:quantum-monomial-graded-fibers')
print('all',len(top),sum(map(len,alldag.values())),len(omit),len(other))
fringe=set().union(*alldag.values())-top
print('fringe',len(fringe),len(set(x for k,x in other)))
# In the theorem/lemma/proposition/corollary inventory, also read
# declarations with no such public label, keeping manuscript order.
primary={'theorem':'thm','corollary':'cor','proposition':'prop','lemma':'lem'}
types={'定理':'thm','補題':'lem','命題':'prop','系':'cor'}
virtual=collections.defaultdict(list)
physical=collections.defaultdict(list)
prior=[]
matches=collections.defaultdict(set)
aliases={}
for p,part in parts(ROOT/'papers/nc-p3.tex'):
 named=collections.defaultdict(str)
 for m in NAMED_PROOF.finditer(part):named[m[1]]+=m[0]
 t=NAMED_PROOF.sub('',part)
 ofs=list(ENV_RE.finditer(t))
 for j,m in enumerate(ofs):
  if m[1] not in primary:continue
  block=t[m.start():ofs[j+1].start() if j+1<len(ofs) else len(t)]
  names=[v for v in LABEL_RE.findall(block) if v.startswith(('lem:','prop:','thm:','cor:'))]
  if names:
   k=names[0]
   for a in names:aliases[a]=k
  else:
   k='@'+primary[m[1]]+':'+p.stem+':'+str(len(virtual[p]))
   virtual[p].append(k)
   alldag[k]=set()
  physical[p.relative_to(ROOT).as_posix()].append(k)
  if not names:bodies[k]=block
  z='\n'.join(PROOF.findall(block+''.join(named[a] for a in names)))
  if not names:
   for ref in re.findall(r'\\(?:ref|eqref|pageref)\{([^}]+)\}',z+block.partition(r'\end{')[0]):
    if ref in paths:alldag[k].add(ref)
    elif ref in owner:alldag[k].add(owner[ref])
    else:other.add((k,ref))
  for h in pattern.finditer(z):
   num={'二':2,'三':3,'四':4,'ふたつの':2}.get(h[1],1)
   for x,typ in itertools.islice(((x,t) for x,t in reversed(prior) if t==types[h[2]]),num):
    matches[k].add(x)
  prior.append((k,primary[m[1]]))
for k,v in matches.items():alldag[k].update(v)
for label,k in aliases.items():
 if label!=k:alldag[label].update(alldag[k]-{label})
for key,rec in records.items():
 if rec['proof'] in physical and virtual.get(ROOT/rec['proof']):
  alldag[canonical(key)].update(virtual[ROOT/rec['proof']])
print('virtual',sum(map(len,virtual.values())),len(virtual),'nearest',sum(map(len,matches.values())))
print('full',len(alldag),sum(map(len,alldag.values())),len(set().union(*alldag.values())-set(alldag)))
assert not any(x.startswith('sections/') or x=='LONG-SITE-AT-LEAST-THREE' for x in fringe)
TopologicalSorter(alldag).prepare()
def gather(seed):
 seen=set();q=list(seed)
 while q:
  k=q.pop()
  if k in seen:continue
  seen.add(k);q.extend(alldag.get(k,()))
 return seen
for v in ['thm:class-coordinates','thm:seventeen-global-cover','thm:period-modality-sharp','thm:nontrivial-inertia-thirteen','cor:fifteen-noncurvilinear-finite-marks']:
 sel=gather([v])
 print("route",v,len(sel),len(sel&fringe),len([k for k in sel if k.startswith('@')]))
# Compare with the clean source indicated by manuscript_links in research/validation.json.
def shortest(source,target):
 queue=collections.deque([[source]])
 seen={source}
 while queue:
  route=queue.popleft()
  if route[-1]==target:return route
  for nxt in sorted(alldag.get(route[-1],())):
   if nxt not in seen:
    seen.add(nxt)
    queue.append(route+[nxt])
focus=['lem:finite-pair-direct','thm:global-as-recognition',
       'thm:seventeen-global-cover','thm:class-coordinates']
old='thm:finite-nineteen-excluded'
for start in focus:
 print('focus',start,len(gather([start])),shortest(start,old))
assert all(old not in gather([start]) for start in focus)
negative='lem:negative-character-determinants'
assert negative in gather([focus[-1]])
assert {'thm:full-fifteen-component','thm:walsh-full-component'} <= alldag[negative]
assert not {'thm:finite-generic-edge-stabilizer','thm:reflection-half-turn-neighborhood'} & gather([negative])
for start in ('lem:all-isom-projective-four','thm:finite-projective-graded-fiber'):
 assert not {'thm:universal-edge-extension','thm:seventeen-global-cover'} & gather([start])
from classification_dependencies import SCRIPT
from replay_classification import jobs
assert all(owner[x] in vs or owner[x]==k for k,vs in alldag.items() for x in vs & fringe if x in owner)
def audit_runs(sel):
 terms=set().union(*(scripts[k]|set(ctx.get(k,{}).get('block_scripts',())) for k in sel))
 terms.update(t for k in sel if k in bodies for t in SCRIPT.findall(bodies[k].replace(r'\_','_')))
 calc=jobs(dict(script_mentions=sorted(terms)))
 direct={k:c for k,c in calc.items() if k.startswith('verify_') and not k.startswith('verify_external_')}
 extra={k:c for k,c in direct.items() if k not in all_jobs}
 assert all(all_jobs[k]==c for k,c in direct.items() if k in all_jobs)
 assert extra=={'verify_parallel_horizontal_moduli':[['computations/verify_parallel_horizontal_moduli.py']]}
 print('reachable',len(sel),len(direct),len(extra))
 return extra
added73=audit_runs(gather(r))
assert audit_runs(gather(nodes97))==added73
all_jobs=all_jobs|added73
assert len(all_jobs)==852 and sum(map(len,all_jobs.values()))==854
print('combined',digest(all_jobs))
if os.getenv('NC_P3_PARALLEL'):
    out73=Path(os.environ['NC_P3_PARALLEL']).resolve()
    if not out73.exists():
        subprocess.run([sys.executable,'scripts/replay_classification.py','--extended',
                        '--bind-sources','--run',str(out73),'HORIZONTAL-K3-MODULI',
                        '--only','verify_parallel_horizontal_moduli'],check=True)
    assert readplan(out73)==added73
    print(check(added73,[out73]),replay_inputs.compare(ROOT,[out73]))
```
