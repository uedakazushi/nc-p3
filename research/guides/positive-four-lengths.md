# 正次元辺の四経路長判定

[主原稿](../../sections/positive_four_lengths.tex)では全始点で長さ9、16、41、49の上界を仮定する。[長方形による下界](rectangle-paths.md)の後は、両側の一次近傍を独立に動かし、曲面では平面上の複体と三次重なり、曲線では帰路を含む長さ4の商と次数和7を使う。有限体での標本は使わない。

## 整数列挙

リポジトリ直下で次を実行する。入力の必要性は[元の次数条件](../../sections/unrestricted_corridor_exclusion.tex)と主原稿の移行証明を併読する。全配置のうち、全列が二直線、全列が131で二本または四本の三種類は別に排除する。出力はその三種類を除いたもの。

```sh
python3 computations/verify_unrestricted_corridors.py
```

```text
((0, (1, 1), 3), (1, (1, 1), 0), (2, (1, 3, 1), 2))
((0, (1, 1), 3), (1, (1, 2, 2, 1), 2), (2, (1, 1), 1), (3, (1, 2, 2, 1), 0))
((0, (1, 2, 1), 0), (1, (1, 2, 1), 1), (2, (1, 2, 1), 2), (3, (1, 2, 1), 3))
((0, (1, 2, 1), 0), (1, (1, 2, 3, 2, 1), 3), (2, (1, 3, 1), 2))
PASS: four unrestricted corridor configurations up to notation rotation
```

## 除外前の照合

次のコードを一時ファイルに保存し、PYTHONPATH=computations python3 -P にファイル名を渡す。列挙関数は本検証と共通で、最後の分類フィルタを通す前に数え直す。整数は任意精度。中心数の二列だけを同時巡回で最小化するので各図形の件数は軌道数ではない。出力末尾は反復回数、長さ、一次近傍の下界、標準次元の順である。

```python
from math import comb
from itertools import product
from collections import Counter
from verify_unrestricted_corridors import enumerate_graph,incidence_possible,paired_cubic_obstruction,shape
counts=Counter()
types=Counter()
for f in product(range(3),repeat=4):
    if f.count(0)>2:continue
    for b in product(range(3),repeat=4):
        if b.count(0)>2 or sum(f)!=sum(b):continue
        if any((f[k:]+f[:k], b[k:]+b[:k])<(f,b) for k in (1,2,3)):continue
        for row in enumerate_graph(f,b):
            if not incidence_possible(row,f,b):continue
            counts[paired_cubic_obstruction(row)]+=1
            if paired_cubic_obstruction(row):continue
            types[shape(row)]+=1
            if all(d==(1,3,1) for _,d,_,_,_ in row):
                assert f==b and f[0]==f[2] and f[1]==f[3] and min(f)==0
                assert len(row)==2 or (len(row)==4 and all(e==h==3 for _,_,_,e,h in row))
print(counts)
for k in sorted(types):print(k,types[k])
for m in (4,7,12):
    print(m,4*m+1,3**(m+1),comb(4*m+4,3))
assert 3**13>comb(52,3)
```

```text
Counter({False: 776, True: 55})
((0, (1, 1), 3), (1, (1, 1), 0), (2, (1, 1), 1), (3, (1, 1), 2)) 256
((0, (1, 1), 3), (1, (1, 1), 0), (2, (1, 3, 1), 2)) 256
((0, (1, 1), 3), (1, (1, 2, 2, 1), 2), (2, (1, 1), 1), (3, (1, 2, 2, 1), 0)) 2
((0, (1, 2, 1), 0), (1, (1, 2, 1), 1), (2, (1, 2, 1), 2), (3, (1, 2, 1), 3)) 1
((0, (1, 2, 1), 0), (1, (1, 2, 3, 2, 1), 3), (2, (1, 3, 1), 2)) 1
((0, (1, 3, 1), 0), (0, (1, 3, 1), 0), (2, (1, 3, 1), 2), (2, (1, 3, 1), 2)) 4
((0, (1, 3, 1), 0), (2, (1, 3, 1), 2)) 256
4 17 243 1140
7 29 6561 4960
12 49 1594323 22100
```
