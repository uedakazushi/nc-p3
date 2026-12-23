# 有限辺の証明と二つの接平面

[主原稿](../../sections/finite_tangent_reduction.tex)。[四辺有限の被覆](core-routes.md)に使うのは、平面切断の補題から[一辺の次元](finite-tangent-pencil.md)を抑える証明である。別に、固定接平面の二つの入力には次の局所証明が使える。

* 補題 lem:fixed-tangent-alternation の第二条件から第一条件への向きでは両点評価核の二式の消去だけが要る。定理 thm:edge-moving-tangent の安定性からの結論は使わない。逆向きの四位置での交代性には固定性を維持する。
* 定理 thm:fixed-tangent-cubics の末尾では三行列式の結論だけを使う。補題 lem:quartic-plane-test にある成分所属は要らない。二次核の議論にも平面三次を認める場合にも同じ局所証明が使える。

[本文の参照網](manuscript-links.md)の alldag と gather を用いる。固定接平面の定理を起点に、次の二つの参照だけを差し替えた場合の網を検査する。実際の被覆で使う補題も別に確認する。最後は coverage 台帳の要再点検指定件数と、その証明ラベルが有限辺の被覆および全類の座標から到達できる件数である。零は明示参照の性質に限られ、再点検指定は維持する。

```python
from graphlib import TopologicalSorter
from pathlib import Path
import json
local={
 'lem:fixed-tangent-alternation':
     ('thm:edge-moving-tangent','lem:finite-tangent-symbol'),
 'thm:fixed-tangent-cubics':
     ('lem:quartic-plane-test','lem:finite-plane-length-gap')}
start='thm:fixed-tangent-cubics'
whole=gather([start])
alternate={k:set(v) for k,v in alldag.items()}
for k,(old,new) in local.items():
    assert k in whole and old in alternate[k] and not alternate[new]
    alternate[k].remove(old)
    alternate[k].add(new)
TopologicalSorter(alternate).prepare()
short=set()
q=[start]
while q:
    k=q.pop()
    if k not in short:
        short.add(k)
        q.extend(alternate.get(k,()))
print('local',len(short),sum(len(alternate.get(k,())) for k in short))
assert short-whole=={new for old,new in local.values()}
assert set(local)<=short
assert not any('central-pbw-' in k for k in short)
assert not short & {'thm:universal-edge-extension','thm:septic-component-closure',
                    'thm:edge-moving-tangent','lem:quartic-plane-test'}
print('removed',len(whole-short),'added',len(short-whole))
finite=gather(['lem:finite-pair-direct'])
assert not finite & set(local)
assert 'lem:finite-plane-length-gap' in alldag['thm:finite-tangent-edge-direct']
assert 'thm:finite-tangent-edge-direct' in finite
R=json.loads(Path('research/results/coverage.json').read_text())['results']
check=[x['proof'].split(':',1)[1] for x in R if x['status']=='proof_review_required']
print('review',len(check),len(set(check)&finite),len(set(check)&gather(['thm:class-coordinates'])))
```

```text
local 249 456
removed 716 added 2
review 162 0 0
```
