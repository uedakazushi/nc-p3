# 二符号の判別式と三十五の二次関係

[十二次像の正規化](edge-twelve-cones.md)における非正規値のうち、
グラフ開集合から来る値の閉包を[原稿](../../sections/edge_quadric_images.tex)で求める。

* 頂点からの射影で交代形式と二次式の積を復元する。階数4では零切断に制限し、
  階数2ではファイバーの座標を交代項の係数の二乗とする。
  共通の判別式は階数4で二つの行列式の差の二乗、階数2で二変数関係の行列式の二乗である。
  可換多項式点は頂点として別に含める。
* 錐と零切断の交叉は滑らかな13次元。錐の底を頂点から射影した線型系では
  全切断1100のうち1000が現れる。正規化での不足100は次数1での値である。

## 再現

下を /tmp/quadric.py に置き SymPy で python3 -P /tmp/quadric.py を実行する。
三次一形式の全80係数と、重複を許した全3240積を扱う。
対称な添字は昇順、交代な添字は狭義昇順で記録する。
順序を入れ替えた交代項の符号を反転し、二次のPlücker式の先頭単項式だけを消す。
各列は各添字の出現回数が固定されるので異なる重みの行は共有されない。
出力冒頭の二行は階数、非空ブロック数、最大列数である。
有理数上で全ブロックを消去し、標数零の体への拡大で階数を保つ。
最後は一般対称行列の係数と交代項の係数を不定元とした恒等式であり、
階数2の交代形式では行列の残り二行に依存しない跡と零行列式を使う。

```python
from itertools import combinations,combinations_with_replacement as cmb
from collections import Counter,defaultdict
from math import comb
from sympy import Matrix,symbols,expand
I=range(4)

P=list(combinations(I,2))
F=defaultdict(Counter)
for a in cmb(I,2):
 for i,j in P:
  for x,y,e in [(i,j,1),(j,i,-1)]:
   F[tuple(sorted(a+(x,))),y][a,(i,j)]+=e
def mult(f,g):
 r=Counter()
 for (a,b),u in f.items():
  for (c,d),v in g.items():
   h=tuple(sorted([a,c]))
   z=tuple(sorted([b,d]))
   if z==((0,1),(2,3)):
    r[h,((0,2),(1,3))]+=u*v
    r[h,((0,3),(1,2))]-=u*v
   else:r[h,z]+=u*v
 return r
def ranks(cols):
 blocks=defaultdict(list)
 for f in cols:
  if not f:continue
  w={tuple(sum(u.count(i) for u in a+b) for i in I) for a,b in f}
  assert len(w)==1
  blocks[w.pop()].append(f)
 total=0
 for block in blocks.values():
  mat=Matrix([[f[u] for f in block] for u in sorted(set().union(*block))])
  total+=mat.rank()
 return total,len(blocks),max(map(len,blocks.values()))
print(ranks([Counter({((a,),(b,)):v for (a,b),v in f.items()}) for f in F.values()]))
print(ranks([mult(f,g) for f,g in cmb(F.values(),2)]))
print(2**14*comb(14,5),2**14*comb(13,4))
a,b,c,d,e,f,h=symbols('a b c d e f h')
J=Matrix([[0,1],[-1,0]])
U=Matrix([[a,b],[b,c]])
V=Matrix([[d,e],[e,f]])
def disc(T,s):
 return expand((s-(T*T).trace()/2)**2-4*T.det())
assert disc(Matrix.diag(U*J,0,0),h**2)==expand((U+h*J).det()**2)
assert disc(Matrix.diag(U*J,V*J),0)==expand((U.det()-V.det())**2)
print('PASS both discriminants')
```

```text
(45, 31, 4)
(1000, 149, 76)
32800768 11714560
PASS both discriminants
```
