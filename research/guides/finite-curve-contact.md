# 有限辺の全印と曲線の交叉長

[主原稿](../../sections/finite_curve_contact.tex)。[次数19の頂点評価](../../sections/finite_nineteen_hilbert_burch.tex)で使う lem:finite-ten-nonreduced は cor:finite-ten-contact で置換できる。四変数の二次式は十次元なので、消える二次式が二次元以下であることと評価階数が8以上であることは同値である。両者とも四辺有限かつ両反対非同定のAS窓を扱う。反対変換の階数一の曲線は cor:ten-excluded によって制限される。この入力は維持する。既存の被約な九印排除の引用と、その引用で台帳から到達していた低次数密度の一括記録は使わない。

[本文の参照網](manuscript-links.md)の alldag と gather を用いる。頂点評価の当該入力を置き換えた場合の節点数と辺数を求める。四辺有限の直接被覆にはこの置換を要しない。以降の出力は次数 d、三倍、正規化上の次数評価の順。五次と六次で二次曲面上にある場合は別に原稿で処理する。グラフは明示的な依存の検査である。正規化で各枝の位数を足す操作、あるいは重複成分を除く際の直線束の議論を単純な集合の点数比較に置き換えてはいけない。

```python
from graphlib import TopologicalSorter
from pathlib import Path
import re
newtext=Path('sections/finite_curve_contact.tex').read_text()
def proof_targets(label):
    block=newtext.split('\\label{'+label+'}')[1].split('\\end{proof}')[0]
    return set(re.findall(r'\\ref\{([^}]+)\}',block))
extra={k:proof_targets(k) for k in ('lem:finite-normal-contact',
       'thm:finite-curve-contact','cor:finite-ten-contact')}
assert all(alldag[k]==v for k,v in extra.items())
vertex='lem:finite-nineteen-vertex'
original='lem:finite-ten-nonreduced'
contact='cor:finite-ten-contact'
assert alldag[vertex]=={original}
assert not {vertex,original,contact} & gather(['lem:finite-pair-direct'])
seen=gather([contact])
assert set(extra)<=seen and 'cor:ten-excluded' in seen
assert not seen & {vertex,original,'thm:finite-twisted-cubic-nine-marks',
                  'finite_ten_mark_quadric_net_and_low_degree_density'}
alternate={k:alldag.get(k,set()) for k in seen}
alternate[vertex]={contact}
TopologicalSorter(alternate).prepare()
print('vertex',len(alternate),sum(map(len,alternate.values())))
for d in range(3,7):
    e=2 if d<5 else 3
    print(d,3*d,4*d-2*e)
    assert 4*d-2*e<=3*d
```

```text
vertex 592 1302
3 9 8
4 12 12
5 15 14
6 18 18
```
