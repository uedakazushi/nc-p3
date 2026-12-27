# 余次元と短い経路の増加

[交代サイクルによる上限](finite-failure-alternation.md)と
[原稿](../../sections/finite_failure_short.tex)を使う。
30節点四次三様体型の有限辺部分の非AS集合の既約成分で、余次元4、5、6ならそれぞれ長さ8、7、6までに
一般階数より大きい経路次元がある。対応する小行列式の閉条件は成分全体で保たれる。
従って長さ8まで変化しない開集合で非AS集合を決めるには、余次元1から3を調べればよい。
各成分の一般点以外で射影次元の帰納をやり直す必要はない。

* 五中心上の関係を長さ12まで取り、残りを穴を除いた上で延ばす。
* 延長代数と特殊点で一致するのは証明上は長さ12まで。五中心の独立性は延長代数で排除する。
* 余次元6で長さ5に増加がないなら、長さ6で射影次元2が必要になる。
  次は特殊点の第三Koszulホモロジーと三文字評価の核を比較する。

## 検算

Python 3 で以下を実行する。各余次元で初期値を2×3×4×4通り全て取り、
証明の三巡で全ての上界が1以下となる組のうち、成分ごとの順序で極大なものを印字する。
各行の後半は一巡目の長さ7から12までと三巡目の最大値。inf は未決を表し、
有限値は整数である。最後に両側複体の比較に使う四つの上界を調べる。
この手順で矛盾を得なかった組が実現するかは別問題である。

```python
import itertools
def close(c,a):
 p=list((0,)*5+a+(float("inf"),)*4)
 def b(n):return max([p[n]]+[p[n-4*j]+j for j in range(1,1+(n-1)//4)]) if n>4 else 0
 def cut(n):return max([1]+[p[n-4*j]+j-1 for j in range(1,1+(n-1)//4)])
 for loop in range(3):

  for n in range(7,13):
   r=max(p[n-i]+i-1 for i in range(1,5))
   if r<=c:
    p[n]=min(p[n],r)
    p[n-1]=min(p[n-1],max(p[n]-1,*[p[n-i]+i-2 for i in (2,3,4)]))
  for n in range(4,9):
   if b(n)+b(16-n)<c:
    for j in (n,16-n):p[j]=min(p[j],cut(j))
  if loop==0:first=tuple(p[7:])
 return first,max(p)
for c in (4,5,6):
 ps=[a for a in itertools.product(range(2),range(3),range(4),range(4)) if close(c,a)[1]<=1]
 for a in ps:
  if not any(a!=b and all(x<=y for x,y in zip(a,b)) for b in ps):
   print(c,a,close(c,a))
def u(n):return min(2,n//5)
assert [max(u(4*j-i)+i-j+1 for i in range(j-1,5)) for j in range(2,6)]==[3,3,3,2]
```

```text
4 (1, 0, 0, 0) ((0, 0, 3, 3, 4, inf), 1)
5 (0, 1, 1, 3) ((1, 1, 1, 1, 4, 5), 1)
5 (1, 1, 1, 2) ((1, 1, 1, 1, 4, 5), 1)
6 (0, 1, 3, 3) ((1, 1, 1, 1, 2, 2), 1)
6 (1, 1, 3, 2) ((1, 1, 1, 1, 2, 2), 1)
6 (1, 2, 1, 2) ((1, 1, 1, 4, 5, 6), 1)
```
