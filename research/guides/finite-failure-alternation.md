# 五中心の交代サイクルと余次元上限

[四中心と五中心の切断](finite-failure-codimension.md)で残った余次元7以上を
[原稿](../../sections/finite_failure_alternation.tex)で全て排除する。
対象は30節点四次三様体型の有限辺部分の非AS集合の既約成分。既知因子内の点の余次元には制限を付けない。

* 五元が可換な段階でbar複体を比較する。特殊点で行列値微分形式の跡を取る。特殊点で両側分解が完全と仮定すると循環する。
* 長さ8の自己双対を延ばした後、標準複体を逆に読み、7と9、5と11、6と10、4と12の順に比較する。
* 13以上は五中心上の極小分解で次数帰納する。16までは位置1の束を延ばす。17以上は穴の上で完全なので写像の持上げは不要。
* 余次元6では最初の錐の長さと深さが一致し得る。長さ8の経路加群の第三Tor、長さ7の第三Torと片側ソクルを比較する。

## 検算

Python 3 の整数演算で上界の更新と、五次交代和のHochschild境界の全項を検査する。
係数に掛けた変数と内部の積を区別し、可換な積の二添字だけを整列する。
微分形式への像では交代符号が外積の符号と相殺して120倍となる。

```python
from math import factorial
from itertools import permutations
a=[0]*5+[1,2]
def forward(n):return max(a[n-i]+i-1 for i in range(1,5))
for n in range(7,13):a.append(forward(n))
def b(n):return 0 if n==4 else max(a[n-4*j]+j for j in range(n//4+1))
def reverse(n):
 a[n-1]=min(a[n-1],max([a[n]-1]+[a[n-i]+i-2 for i in (2,3,4)]))
def pair(n):
 m=16-n
 print((n,m),b(n),b(m))
 assert b(n)+b(m)<7
 for i in {n,m}:
  a[i]=min(a[i],max([1]+[a[i-4*j]+j for j in range(1,i//4+1)]))
pair(8)
reverse(8)
pair(7)
a[11]=min(a[11],forward(11))
pair(5)
reverse(11)
pair(6)
pair(4)
assert max(1+3,1+5)<7 and 2+4<7
acc={}
for p in permutations(range(5)):
 sign=(-1)**sum(i>j for t,i in enumerate(p) for j in p[t+1:])
 for j in range(6):
  if j==0: term=((p[0],),p[1:])
  elif j==5:term=((p[-1],),p[:-1])
  else:term=((),p[:j-1]+(tuple(sorted(p[j-1:j+1])),)+p[j+1:])
  acc[term]=acc.get(term,0)+(-1)**j*sign
assert not any(acc.values())
print('boundary zero',len(acc),'volume coefficient per rank',factorial(5))
```

```text
(8, 8) 3 3
(7, 9) 2 4
(5, 11) 1 5
(6, 10) 2 3
(4, 12) 0 6
boundary zero 360 volume coefficient per rank 120
```
