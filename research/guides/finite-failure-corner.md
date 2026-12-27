# 長さ8まで標準次元の開集合

[原稿](../../sections/finite_failure_corner.tex)は[短い経路の増加](finite-failure-short.md)で残った
余次元3を扱う。30節点四次三様体型の有限辺部分の各始点で長さ5から8までの経路次元が順に
56、84、120、165なら、この開集合内の非AS集合の既約成分は余次元1か2に限られる。
この次元検査だけをAS判定には使わない。

* 余次元3の局所環から閉点を除いた上で、まず四の倍数の経路の表示を作る。
  位置1の長さ12と16の基底の持上げに第一コホモロジーの消滅を使う。
* 全ての経路の切断が五中心上有限となり、交代和で中心像の次元を制限できる。
  正方表示の特殊化から隅での四元の正則性を得る。
* 長さ12で隅の関係を使い、低次数の余分な関係を二文字の評価で排除する。
  特殊点で元の経路と切断を同一視するのは長さ8までで足りる。

次は余次元2での二段の持上げ障害、または四中心を直接使う方法を検討する。
短い経路次元が増える閉集合と非AS因子全体の決定も残る。

## 検算

Python 3 で次を実行する。長さ4までの二射影の次元の組、交代和の後半三段で
最後の位置に残る深さの下界、四元で切ったHilbert関数を整数演算で照合する。
四元の正則性の証明は各隅だけで先に行う。

```python
from math import comb
for l in range(1,5):
 m=min(2,l)
 print(l,[(u,v) for u in range(m,l+1) for v in range(m,l+1) if u+v<=l])
for j in range(3,6):
 depth=3
 for i in range(4,j-2,-1):
  t=4*j-i
  assert t<=16
  d=3 if t<=8 else 2
  depth=min(d,depth-1) if i<4 else d
  assert depth>=1
 print('lift',j,depth)
def B(n):return comb(n+3,3)
def D(n):return sum((-1)**j*comb(4,j)*B(n-4*j) for j in range(n//4+1))
assert [D(i) for i in (4,8,12)]==[31,31,1]
assert D(16)==0
assert (D(5),D(6),D(7))==(40,44,40)
print('corner rank',sum(D(i) for i in (0,4,8,12)))
```

```text
1 []
2 []
3 []
4 [(2, 2)]
lift 3 1
lift 4 1
lift 5 2
corner rank 64
```
