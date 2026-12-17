# 四辺有限な窓の一辺定理

[一辺定理と系](../../sections/quartic_two_sites.tex)を使う入力は点対が有限で純関係がない六平面。
任意の一印で[線型補完](../../sections/isolated_linear_completion.tex)の二階数と81行48列の階数47を確認し、
核の代表で二切断階数6と全グラフ条件を確認する。通れば全窓が決まる。
[符号被覆](../../sections/finite_root_completion.tex)のうち補完可能な根だけを数えている。
純関係ありの[別の枝](../../sections/finite_completion_fibres.tex)には適用しない。

## 論証

[被約な場合](../../sections/reduced_edge_rigidity.tex)から[接方向](infinitesimal-edge-rigidity.md)と
[平面点](planar-edge-rigidity.md)に進む。四次余剰を仮定し、異なる二補完を取る。
小行列式の余長4では中心で割る代わりに跡の逆行列の剰余を使い、分離三次式を比較する。
余長3では二中心の二次式が台の点数を二以下に制限する。隣接対には局所主イデアルの二乗を使う。
孤立した三重根では動く二次小行列式の縮約商で根基方向の四乗が消える。
長さ6の支持が二接平面を強制するため、重みの低い項を消せて[アフィン極限](../../sections/affine_as_limits.tex)が得られる。
ここでこの孤立型の全次数AS性を導いて矛盾を得る。一般の窓は別途全次数判定を要する。

## 検算

次を /tmp/quartic.py とし python3 -P /tmp/quartic.py で実行する。
有理数係数の記号計算で長さ3と4の全分割の乗法行列、二変数平方の独立性、
二乗イデアルと動く左右核の二次係数を調べ、重みの全組を列挙する。
極の位数、Gorenstein性、支持長の議論は本文の証明による。

```python
from itertools import product
from sympy import Matrix, diag, symbols, factor, expand, eye, reduced
parts=0
for n in [3,4]:
 for m in range(1,n+1):
  for ds in product(range(1,n+1),repeat=m):
   if sum(ds)!=n or tuple(sorted(ds))!=ds: continue
   parts+=1
   blocks=[]
   for i,d in enumerate(ds):
    v=symbols(f'u{i}_:{d}')
    blocks.append(Matrix(d,d,lambda a,b:v[a-b] if a>=b else 0))
   L=diag(*blocks)
   A=L.adjugate()
   assert (A*L-L.det()*eye(n)).applyfunc(expand).is_zero_matrix
   for i,d in enumerate(ds):
    k=sum(ds[:i])
    den=1
    for j,B in enumerate(blocks):
     den*=B[0,0]**(ds[j]-int(i==j))
    assert expand(A[k,k]-den)==0
    if m<=2: assert max(t-int(j==ds.index(min(ds))) for j,t in enumerate(ds))>=2
print('trace partitions',parts)
a,b,c,d,e,f=symbols('a b c d e f')
D=Matrix([[x*x,2*x*y,y*y] for x,y in [(a,b),(c,d),(e,f)]]).det()
assert expand(D-2*(a*d-b*c)*(a*f-b*e)*(c*f-d*e))==0
x,y=symbols('x y')
assert reduced((a*x+b*y)**2,[x*x,x*y],x,y)[1]==b*b*y*y
N=Matrix([[a,b],[c,d]])*y
v=Matrix([e*y*y,y+f*y*y])
assert [expand(w).coeff(y,2) for w in [*(N*v),*(N.T*v)]]==[b,d,c,d]
print('binary squares and moving kernels OK')
counts=[0]*3
for w in product(range(4),repeat=4):
 if sum(w)>=6: continue
 p=w.count(0)
 if p>=2:
  assert any(w[i]==w[i-1]==0 for i in range(4)) or (p==2 and any(w[i]==0 and w[i-1] in (1,2) for i in range(4)))
 elif p==1:
  assert (3 not in w and 1 in w) or sorted(w)==[0,1,1,3]
 else:
  assert any(w[i]==w[i-1]==1 for i in range(4)) and w.count(1)>=3
 counts[min(p,2)]+=1
print('weight <6 with 0,1,>=2 marks', counts)
```

```text
trace partitions 8
binary squares and moving kernels OK
weight <6 with 0,1,>=2 marks [5, 40, 61]
```
