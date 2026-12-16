# 非安定なPI点

[両端からの証明](../../sections/torus_pi_descent.tex)では、折り畳みの任意次元の単純を扱う。
重みは各位置で総和零としてから揃える。符号を反転するとき交換関係の重みも反転する。
以下は最小重みを0に移し最大8まで、重複度2までの全列で内側の傾きを確認する。
二重の傾きでは幅32まで両端からの列を比較する。さらに一段下がり一段上がる
合成の全射による四位置の制約を、各位置の次元0から4、幅1から8段で検算する。
特に奇数位置と偶数位置の次元が異なる場合も許しており、全位置一様性は仮定しない。
無制限の証明は本文にある。三重の既知入力は [BASELINE](../BASELINE.md) に記載した。

```bash
python3 - <<'PY'
from itertools import combinations_with_replacement,product
from collections import Counter
def profile(weights):
    return tuple(Counter(weights).values())
profiles=set()
for w in combinations_with_replacement(range(9),4):
    if w[0] or max(profile(w))>2:continue
    for c in set(w[1:3])-set([0,w[-1]]):
        negative=[c-x for x in w if x<c]
        positive=[x-c for x in w if x>c]
        sign=-1 if len(negative)>1 else 1
        if sign<0:negative,positive=positive,negative
        assert len(negative)==1
        a=negative[0]
        assert sum(x+y==2*c-sign*a for i,x in enumerate(w) for y in w[i+1:])==w.count(c)
        if w.count(c)==2:
            b,=positive
            for H in range(1,33):
                down=set(range(H,-1,-a))
                up=set(range(0,H+1,b))
                if down==up:assert a==b and H%a==0
        profiles.add((profile(w),w.count(c)))
print(sorted(profiles))
cases=0
for r in range(1,9):
    for v in product(range(5),repeat=4):
        f=lambda j:tuple(v[(i-j)%4] for i in range(4))
        if all(x>=y for x,y in zip(f(2),v)):
            assert f(2)==v and f(2*r)==v
            cases+=1
print('two-sided surjections, four sites:',cases)
PY
```

```text
[((1, 1, 1, 1), 1), ((1, 1, 2), 1), ((1, 2, 1), 2), ((2, 1, 1), 1)]
two-sided surjections, four sites: 200
```
