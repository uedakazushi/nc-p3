# 十二次像の正規化と多項式点での接錐

[原稿](../../sections/edge_twelve_cones.tex)は[一辺の商](graph-open-edge.md)を使う。
[AS値の逆像](../../sections/edge_twelve_fiber.tex)で既に得た長さ1、2、46を
全六平面の外枠商で使い、有限非AS値では長さ1を示す。
交代階数4で全六平面の商とAS辺の部分での長さが違う点に注意する。

## 六成分への適用

* 外枠商の多項式点では像点の極大イデアルが極大イデアルの二乗に引き戻される。
  これは任意の局所閉部分に制限できる。一般次数を掛けた像の重複度と元の重複度の比は
  次元を r として 2 の r 乗である。
* [Poisson切片](../../sections/polynomial_window_poisson_components.tex)の六成分では
  一般次数は全て1である。例外型には一般軌道の次元を使う。
  それぞれの接錐で被約射影像の次数は元の射影次数の 2 の r−1 乗倍なので、
  一般点の長さは2になる。特殊点の埋め込み成分はこの議論では決まらない。

## 独立検算

下を /tmp/cones.py に置き SymPy で python3 -P /tmp/cones.py を実行する。
有理数上で E の転置に x の対称二乗を入れた二形式と x,y との外積を係数行列 F にする。
B は x と一次写像の値との外積の係数行列である。F の核は B の像で、
選んだ小行列の行列式は絶対値1である。独立な二組の変数での積は対称二乗を与え、
45次正方行列の対称二乗の行列式は元の行列式の46乗である。
最後の二列は重複度と被約射影次数の倍率。局所環の比較は本文の証明による。

```python
from itertools import combinations,combinations_with_replacement
from sympy import Matrix,zeros
P=list(combinations(range(4),2))
S=list(combinations_with_replacement(range(4),2))
T=list(combinations_with_replacement(range(4),3))
F=zeros(80,60)
for j,(a,b) in enumerate(P):
 for i,m in enumerate(S):
  for c,d in P:
   w=a,b,c,d
   if len(set(w))<4:continue
   sign=(-1)**sum(w[u]>w[v] for u,v in P)
   for z,y,e in [(c,d,sign),(d,c,-sign)]:
    F[20*y+T.index(tuple(sorted(m+(z,)))),10*j+i]=e
B=zeros(60,16)
for h in range(4):
 for l in range(4):
  for j,(a,b) in enumerate(P):
   for r,z,e in [(b,a,1),(a,b,-1)]:
    if h==r:B[10*j+S.index(tuple(sorted((z,l)))),4*h+l]+=e
assert F*B==zeros(80,16)
assert B.rank()==15 and F.rank()==45
cols=F.rref()[1]
M=F[:,list(cols)]
rows=M.T.rref()[1]
C=M[list(rows),:]
assert abs(C.det())==1
assert abs(C.det()**46)==1
print('kernel',B.rank(),'image',F.rank(),'symmetric square',45*46//2)
print('lengths',1,2,1+45,'dimensions',*(n-46 for n in (76,75,74)))
for r in (15,17,17,22,18,14,45):
 print(r,2**r,2**(r-1))
 assert 2**r//2**(r-1)==2
```

```text
kernel 15 image 45 symmetric square 1035
lengths 1 2 46 dimensions 30 29 28
15 32768 16384
17 131072 65536
17 131072 65536
22 4194304 2097152
18 262144 131072
14 16384 8192
45 35184372088832 17592186044416
```
