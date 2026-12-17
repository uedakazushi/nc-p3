# 中央方程式を一始点に集約する

[本文](../../sections/cyclic_middle_trace.tex)を参照。以下を一ファイルに保存して
リポジトリのルートで PYTHONPATH=computations python3 ファイル名 を実行する。
既存の verify_middle_cut と同じ有理Walsh例、同じ四次中心の基底と方向を使う。
標数零の全入力の結論は本文の証明による。この標本では圧縮前の線型系を使う。
法素数の階数1935は下界で、復元した非零ベクトルを全行に代入して有理数上でも等号を得る。
四文字ずつの巡回比較は右の語基底で行う。六文字ずつの積は最初の半分を右の語基底で、
残りを逆順で反対側の語基底で簡約する。最後に全てを右基底に揃えて転置を比較する。
この手順は長さ十二のソクルを使う既定の入力プログラムから独立に中央方程式を検算する。

```python
from verify_middle_cut import (Paths, I, sp, comb, low_third, sparse, central,
                               fmpq_mat, certified_kernel, reduction, ONE)
from verify_finite_rank_recognition import walsh_sample
from itertools import product
from functools import lru_cache

w=walsh_sample()
edges=[]
for p in I:
    edges.append([sparse(c) for c in w.columnspace()])
    a=list(w)
    w=sp.Matrix(16,16,[a[64*(i%4)+i//4] for i in range(256)])
P=Paths(edges)
assert all(P.check(n,comb(n+3,3)) for n in range(1,6))
Z=P.center()
Q=[[Z[j+1][p] for j in I] for p in I]
R=Paths(edges,Q)
L=Paths([[{4*(k%4)+k//4:c for k,c in row.items()} for row in edges[(-p-2)%4]]
         for p in I],[[{word[::-1]:c for word,c in row.items()} for row in Q[-p%4]] for p in I])
for n,d in enumerate([4,10,20,31,40,44],1):
    assert R.check(n,d) and L.check(n,d)
assert R.top_socle(6) and L.top_socle(6) and low_third(edges,L,6)
def solve(rows,size):
    global G
    free,proj=certified_kernel(rows,size)
    G=fmpq_mat(44,44,[proj[i][0] for i in range(size)])
    return free,proj
assert central(R,L,0,6,solve)
def insertion(p):
    rows=[]
    for i,r in product(range(40),edges[(p+5)%4]):
        row={}
        for k,c in r.items():
            x,y=divmod(k,4)
            for h,v in R.steps[p][6][4*i+x].items():
                j=4*h+y
                row[j]=row.get(j,0)+c*v
        rows.append({j:c for j,c in row.items() if c})
    return 176-len(reduction(rows,176)[0])
assert [insertion(p) for p in I]==[136]*4
@lru_cache(None)
def row6(x):
    u=R.image(0,x)
    return fmpq_mat(1,44,[u.get(i,0) for i in range(44)])*G
@lru_cache(None)
def col6(y):
    return L.image(0,y[::-1])
def top(word):
    row=row6(word[:6])
    return sum(row[0,j]*v for j,v in col6(word[6:]).items())
T=R.bases[0][4]
cube={(i,j,k):top(i+j+k) for i,j,k in product(T,repeat=3)}
assert all(v==cube[j,k,i] for (i,j,k),v in cube.items())
def pair(p,x,y):
    s=(-p)%4
    word=x+y
    return top(word[s:]+word[:s])
H=[fmpq_mat(44,44,[pair(p,x,y) for x,y in product(
    R.bases[p][6],R.bases[(p+2)%4][6])]) for p in I]
assert [h.rank() for h in H]==[44]*4
assert H[0].transpose()==H[2] and H[1].transpose()==H[3]
print('PASS 4 insertions, one solve, cyclic',len(cube),'four ranks 44, two transposes')
```

```
Third differential: [4, 15, 36, 70, 104, 129]
Rational kernel: 9600 1936 1935 1930 6
PASS 4 insertions, one solve, cyclic 29791 four ranks 44, two transposes
```
