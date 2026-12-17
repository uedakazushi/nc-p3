# 五中心が同時に消える薄い指標の排除

[原稿](../../sections/finite_thin_basepoints.tex)では
[五中心の延長](finite-trace.md)を有限点グラフ上の各点で調べる。
一般の薄い単純とその中心指標上のもう一つの単純を使う。
特殊点で同じ中心の有限性や同じ二種類の単純を仮定すると循環する。

## 付値と向き

* 次元ベクトルの各成分が3以下の絶対単純で四文字跡が整なら、
  全ての跡が整となる。極があれば有限生成系で最悪の傾きを取り、
  矢を一様に縮めた後に安定格子を取る。非頂点因子が必要だが四文字跡が零になって矛盾する。
* 強連結性には特殊表現の半単純性は不要である。
  一方向に矢のない分割から組成列の順を調整し部分表現を持ち上げる。
* 基点での跡の打消しに異なる二台点が必要なら、
  三因子のうち二つは同じ台点上で逆符号となる。
  この二頂点を結ぶ矢はない。両方から残りの頂点への矢が必要となるが、
  非AS点では切断の拡張が高々一次元で、有向の倍率の一意性に反する。
* 全因子が同じ台点なら、もとの薄い単純と異なる一倍率に集中する。
  元の二単純の間の第一拡張の非消滅を特殊化すると矛盾する。

## 有限な場合分け

下を /tmp/scales.py に置き、python3 -P /tmp/scales.py を実行する。
整数上で混合次元の階数下界、三因子までの台の分割と、
逆符号の二頂点間の矢を除く有向グラフを全列挙する。
自己ループは強連結性に影響しない。倍率そのものは標数零の体上の式で扱う。
非薄な単純の判定と付値に関する議論は原稿を参照する。

```python
from itertools import product,combinations
for a,b in product((2,3),repeat=2):
 if min(a,b)==2: assert 2*(a+b-1)-a*b==2
assert 2+2>3 and 4-1>1
def partitions(n,cap):
 if n==0:yield ()
 for i in range(1,min(n,cap)+1):
  for r in partitions(n-i,i):yield (i,)+r
for d in (1,2,3):
 zero=[r for r in partitions(d,d) if min(r)>=2]
 assert zero==([] if d==1 else [(d,)])
 print('zero',d,zero)
for d in (2,3):
 sizes=[(a,)+r for a in range(1,d+1) for r in partitions(d-a,d-a) if all(b>=2 for b in r)]
 print('thin',d,sizes)
 assert sizes==([(2,)] if d==2 else [(1,2),(3,)])
 assert -(4-d)!=d
def strong(edges):
 for start in range(3):
  reached={start}
  for _ in range(2):reached|={b for a,b in edges if a in reached}
  if len(reached)!=3:return False
 return True
possible=[(0,1),(0,2),(1,0),(2,0)]
graphs=[set(e) for n in range(5) for e in combinations(possible,n)]
assert all({(1,0),(2,0)}<=g for g in graphs if strong(g))
print('strong',sum(map(strong,graphs)),'of',len(graphs))
```

```text
zero 1 []
zero 2 [(2,)]
zero 3 [(3,)]
thin 2 [(2,)]
thin 3 [(1, 2), (3,)]
strong 1 of 16
```
