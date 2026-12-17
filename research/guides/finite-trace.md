# 四次中心の射影と評価

[原稿](../../sections/finite_trace_splitting.tex)では四文字評価を通じた跡の分解を
[有限二成分の局所構造](finite-ambient.md)から導く。
先に二軸の外で評価に降ろし、余次元二を越えて延長する。
余法線の共通部分と点環の双対の一致を用いるのは一般点だけである。
二軸では四文字評価の階数が19になるので、核の繊維をそのまま比較してはいけない。

非AS因子を全て除いた開集合では、四次の経路四組の上の冪等射と
五次経路の捩れの随伴素点の制限により、中心五空間が点環に埋め込まれる。
残る非AS点で五空間が全中心を尽くすか、全ての薄い点で同時消滅しないかは別問題である。
既知の四因子以外にも因子がある可能性は残す。

## 独立性の逆の検査

[三割平面の有理標本](../../sections/trisecant_walsh_divisor.tex)で
一つの隅の長さ4の商を取り、最後と最初の二文字に関係を挿入する。
ほかの二文字は全ての順序付き対を走る。これを四つの隅の各々で実行する。
最初の三箇所の関係は Paths の構築時に既に課されている。
結果の四列は始点、巡回した商の次元、中心の隅での階数、さらに五中心を割った次元。
二軸の外で巡回商の次元が20なら、これがそのまま点環への検査になる。

下を /tmp/trace.py とし、リポジトリ直下で
`PYTHONPATH=computations python3 -P /tmp/trace.py` を実行する。
全て有理数上の計算で、標本から各因子の一般点への移行には階数の開性を使う。
独立性を満たす非AS点があることだけを示し、各因子の全点への外挿はしない。

```python
from finite_rank_recognition import I, Paths, sparse, add
from verify_trisecant_middle_simple_obstruction import common_quadric_data
from math import comb
import sympy as sp
from itertools import product
tensor,_,_=common_quadric_data()
edges = []
for _ in I:
    edges.append([sparse(c) for c in tensor.columnspace()])
    entries = list(tensor)
    tensor = sp.Matrix(16, 16, [entries[64 * (i % 4) + i // 4] for i in range(256)])
paths = Paths(edges)
assert all(paths.check(n, comb(n + 3, 3)) for n in range(1, 6))
centers = paths.center()
assert centers is not None
from flint import fmpq_mat
def nullity(rows):
 m=fmpq_mat(len(rows),35)
 for i,row in enumerate(rows):
  for j,v in row.items():m[i,j]=v
 return 35-m.rank()
for i in I:
 rows=[]
 for a,b in product(I, repeat=2):
  for r in edges[(i+3)%4]:
   row={}
   for j,v in r.items():
    d,c=divmod(j,4)
    add(row,paths.image(i,(c,a,b,d)),v)
   rows.append(row)
 cols=[]
 for z in centers:
  row={}
  for w,v in z[i].items():add(row,paths.image(i,w),v)
  cols.append(row)
 assert (nullity(rows),35-nullity(cols),nullity(rows+cols))==(20,5,15)
 print(i,nullity(rows),35-nullity(cols),nullity(rows+cols))
```

```text
0 20 5 15
1 20 5 15
2 20 5 15
3 20 5 15
```
