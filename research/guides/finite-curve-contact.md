# 有限辺の全印と曲線の交叉長

[主原稿](../../sections/finite_curve_contact.tex)。[二つの接平面](finite-tangent-reduction.md)の短縮に続き、lem:finite-ten-nonreduced を cor:finite-ten-contact で置換する。両者とも四辺有限かつ両反対非同定のAS窓を扱う。反対変換の階数一の曲線は cor:ten-excluded によって制限される。この入力は維持する。既存の被約な九印排除の引用と、その引用で台帳から到達していた低次数密度の一括記録は使わない。

[主経路](core-routes.md)末尾の Python 本体に以下を連結して実行する。計算結果は短縮した入口3の参照節点数と辺数、その後は次数 d、三倍、正規化上の次数評価の順。五次と六次で二次曲面上にある場合は別に原稿で処理する。グラフは明示的な依存の検査である。正規化で各枝の位数を足す操作、あるいは重複成分を除く際の直線束の議論を単純な集合の点数比較に置き換えてはいけない。

```python
# Append to the core-routes check
from pathlib import Path
import re
newtext=Path('sections/finite_curve_contact.tex').read_text()
def proof_targets(label):
    block=newtext.split('\\label{'+label+'}')[1].split('\\end{proof}')[0]
    return set(re.findall(r'\\ref\{([^}]+)\}',block))
extra={k:proof_targets(k) for k in ('lem:finite-normal-contact',
       'thm:finite-curve-contact','cor:finite-ten-contact')}
extra.update({'lem:finite-plane-length-gap':set(),'lem:finite-tangent-symbol':set()})
def route():
    dag={k:set(v) for k,v in edges.items()}
    dag.update(extra)
    for k,old,new in [
      ('lem:fixed-tangent-alternation','thm:edge-moving-tangent','lem:finite-tangent-symbol'),
      ('thm:fixed-tangent-cubics','lem:quartic-plane-test','lem:finite-plane-length-gap')]:
        dag[k].remove(old)
        dag[k].add(new)
    for v in dag.values():
        if 'lem:finite-ten-nonreduced' in v:
            v.remove('lem:finite-ten-nonreduced')
            v.add('cor:finite-ten-contact')
    seen=set()
    q=[key[3]]
    while q:
        k=q.pop()
        if k not in seen:
            seen.add(k)
            q.extend(dag[k])
    from graphlib import TopologicalSorter
    TopologicalSorter({k:dag[k] for k in seen}).prepare()
    assert set(extra)<=seen
    assert not seen & {'lem:finite-ten-nonreduced','thm:finite-twisted-cubic-nine-marks',
                       'finite_ten_mark_quadric_net_and_low_degree_density'}
    print('direct',len(seen),sum(len(dag[k]) for k in seen))
route()
for d in range(3,7):
    e=2 if d<5 else 3
    print(d,3*d,4*d-2*e)
    assert 4*d-2*e<=3*d
```

```text
direct 1182 3390
3 9 8
4 12 12
5 15 14
6 18 18
```
