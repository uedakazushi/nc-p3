# 有限辺の全点でのGale対と順序

[主原稿](../../sections/finite_gale_all_fibres.tex)。[全点の有限性](finite-cofactor-quadric-exclusion.md)から両側で他方の根を最左写像で復元する。[一辺定理](../../sections/quartic_two_sites.tex)で同じ第一辺からの反転列を除き、[共通交叉](../../sections/finite_four_square_intersection.tex)で形式像を確認する。四次鉛筆が全ての特殊点で二次元との主張は使わない。

Python 3 で正方形の二面体群の全ての部分集合から部分群を列挙する。先頭位置と反対位置を保存する二組への作用、標識を忘れた順序の個数、第一射影を指定した場合の逆転の一致条件、四順序の各々で最小周期式を検査する。出力は第一平方配置あたりの類数、最小周期、該当部分群数である。各部分群が実現するとは仮定しない。

```python
from itertools import product, permutations
from collections import Counter
id4=(0,1,2,3)
rho=(1,2,3,0)
def mul(p,q):return tuple(p[j] for j in q)
r2=mul(rho,rho)
D=[p for p in permutations(range(4)) if (p[0]-p[2])%4==2]
F=[p for p in D if p[0]%2==0]
assert len(D)==8 and len(F)==4
groups=Counter()
for bits in product([0,1],repeat=8):
    J={p for p,b in zip(D,bits) if b}
    if id4 not in J or any(mul(p,q) not in J for p in J for q in J):continue
    J0=J.intersection(F)
    orbits={frozenset(mul(g,p) for g in J0) for p in F}
    assert len(orbits)*len(J0)==4
    first=[p for p in F if p[0]==0]
    assert len(first)==2
    assert (any(set(first)<=o for o in orbits))==((0,3,2,1) in J0)
    periods=set()
    for p in F:
        periods.add(min(d for d in [1,2,4] if tuple(p[(i+d)%4] for i in range(4)) in
                        {mul(g,p) for g in J}))
    d=1 if rho in J else 2 if r2 in J else 4
    assert periods=={d}
    groups[len(orbits),d]+=1
print('subgroups',sum(groups.values()))
for k,v in sorted(groups.items()):print(*k,v)
```

```text
subgroups 10
1 1 1
1 2 1
2 1 1
2 2 2
2 4 2
4 4 3
```
