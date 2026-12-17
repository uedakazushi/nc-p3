# 有限辺の証明と二つの接平面

[主原稿](../../sections/finite_tangent_reduction.tex)。[主経路](core-routes.md)の入口3の証明を短くする。元の参照網も検証用に残す。

* 補題 lem:fixed-tangent-alternation の第二条件から第一条件への向きでは両点評価核の二式の消去だけが要る。定理 thm:edge-moving-tangent の安定性からの結論は使わない。逆向きの四位置での交代性には固定性を維持する。
* 定理 thm:fixed-tangent-cubics の末尾では三行列式の結論だけを使う。補題 lem:quartic-plane-test にある成分所属は要らない。二次核の議論にも平面三次を認める場合にも同じ局所証明が使える。

主経路の Python 本体に以下を連結して同じ環境で実行する。新しい二補題は他のラベルへの依存を持たない。1762節点5121辺から489節点を外し、二補題を加えて1275節点3588辺となる。新経路に中央PBWの接頭辞を持つ結果はない。最後の行は coverage 台帳の要再点検指定件数と、その証明ラベルが元の経路3および13に現れる件数である。零という結果はこの明示参照網の性質であり、暗黙の依存の不在、残りの節点の正しさ、再点検指定の解除を意味しない。

```python
# Append to the core-routes check
from pathlib import Path
import json
local={
 'lem:fixed-tangent-alternation':
     ('thm:edge-moving-tangent','lem:finite-tangent-symbol'),
 'thm:fixed-tangent-cubics':
     ('lem:quartic-plane-test','lem:finite-plane-length-gap')}
def direct():
    seen=set()
    q=[key[3]]
    number=0
    while q:
        k=q.pop()
        if k in seen:
            continue
        seen.add(k)
        targets=set(edges.get(k,()))
        if k in local:
            old,new=local[k]
            targets.remove(old)
            targets.add(new)
        if k not in edges:
            assert k in {new for old,new in local.values()}
        q.extend(targets)
        number+=len(targets)
    print('direct',len(seen),number)
    return seen
whole=closure(key[3])
short=direct()
assert short-whole=={new for old,new in local.values()}
assert set(local)<=short
assert not any('central-pbw-' in k for k in short)
assert not short & {'thm:universal-edge-extension','thm:septic-component-closure',
                    'thm:edge-moving-tangent','lem:quartic-plane-test'}
print('removed',len(whole-short),'added',len(short-whole))
R=json.loads(Path('research/results/coverage.json').read_text())['results']
check=[x['proof'].split(':',1)[1] for x in R if x['status']=='proof_review_required']
print('review',len(check),len(set(check)&whole),len(set(check)&closure(key[13])))
```

```text
direct 1275 3588
removed 489 added 2
review 162 0 0
```
