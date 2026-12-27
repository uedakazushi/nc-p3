# 30節点四次三様体型の有限辺部分の非AS成分の余次元

[原稿](../../sections/finite_failure_codimension.tex)では非AS集合の既約成分の一般点で局所化する。
穴を除いた局所スペクトルの全点がASであることが必要。既知因子の中にある高余次元の点には適用しない。
標準五中心から四元で有限商が取れる場合の上限は5。余次元7以上では五中心上有限かつGK次元5に限られる。6は別に残る。
次は五中心Koszul複体の長さ n と 16−n の積を穴の上から延長し、特殊化で生じる核を調べる。

## 検算

以下を Python 3 で実行する。整数演算で経路加群の射影次元の帰納上界、
相補次数の和、正則列で切ったときの各始点のHilbert関数、
AS点での二つの複体のEuler標数を照合する。特殊点での完全性は原稿の深さの議論を使う。

```python
from math import comb
from itertools import product
a=[0]*5+[1,2]
for n in range(7,13):
 a.append(max(a[n-i]+i-1 for i in range(1,5)))
assert a==[0,0,0,0,0,1,2,3,3,4,5,6,6]
assert max(a[n]+a[12-n] for n in (4,5,6))==4
assert max(a[12-4*i]+i-1 for i in (1,2,3))==3
assert all(max(a[n-4*i]+i for i in range(1+n//4))==a[n] for n in range(5,9))
D=[sum(sum(t)==n for t in product(range(4),repeat=4)) for n in range(13)]
def ranks(n):
 return [comb(5,i)*comb(n-4*i+3,3) for i in range(n//4+1)]
def euler(q):return sum((-1)**i*n for i,n in enumerate(q))
assert D[4]==31 and D[6]==44 and D[7]==40
assert euler(ranks(12))==-30 and euler(ranks(16))==-1
print('bounds',a)
print('per vertex',D)
for n in (12,16):print(n,ranks(n),euler(ranks(n)))
```

```text
bounds [0, 0, 0, 0, 0, 1, 2, 3, 3, 4, 5, 6, 6]
per vertex [1, 4, 10, 20, 31, 40, 44, 40, 31, 20, 10, 4, 1]
12 [455, 825, 350, 10] -30
16 [969, 2275, 1650, 350, 5] -1
```
