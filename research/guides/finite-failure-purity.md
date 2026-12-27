# 30節点四次三様体型の有限辺部分の三検査と純性

[原稿](../../sections/finite_failure_purity.tex)では[長さ8の開集合](finite-failure-corner.md)を
次の検査で絞る。全てのAS点が残る。

1. 正の長さ12まで経路は標準次元で左右の標準複体が完全。
2. 四次中心は五次元で、これによる商は長さ12で零。
3. 一般の四次中心四元で割った長さ8の商は各始点で31次元。

この開集合では非AS集合は空または純余次元1。余次元2では経路の捩れを割った代数で
交代和の比較を行う。第三検査から低次数で四元のKoszul関係を制御し、
一様な四元を使って中央の対合を延ばす。三検査だけでASとは結論しない。

残る問題は開集合上の因子の同定と、検査で除かれた閉集合の被覆である。
一般四元を固定して中央対合の退化を調べる場合は、
四元の選択が悪く有限商を与えないAS点を区別する。

## 検算

以下を Python 3 で実行する。四元に期待する各始点の長さ4から8の次元と、
外積の五つの生成次数で使う両側複体の外側の経路の長さの和を照合する。
前半三つは複体全体、残り二つは必要な末端だけを書く。

```python
from math import comb
def b(n):return comb(n+3,3)
for n in range(4,9):
 d=b(n)-4*b(n-4)+(6 if n==8 else 0)
 print(n,b(n),d)
 assert d==[31,40,44,40,31][n-4]
assert b(8)-3*b(4)>31
for j in range(1,6):
 sums=[4*j-i for i in range(4,j-2,-1)]
 assert max(sums)<=16
 assert all(min(a,n-a)<=12 for n in sums for a in range(n+1))
 print('exterior',j,sums)
assert 16-4==12
```

```text
4 35 31
5 56 40
6 84 44
7 120 40
8 165 31
exterior 1 [0, 1, 2, 3, 4]
exterior 2 [4, 5, 6, 7]
exterior 3 [8, 9, 10]
exterior 4 [12, 13]
exterior 5 [16]
```
