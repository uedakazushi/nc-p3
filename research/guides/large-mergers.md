# 通常十六成分上の合流表の検算

[証明](../../sections/large_order_merger_table.tex)と[通常側](large-components.md)を参照。
Python 3 と SymPy で以下を実行する。頂点順は x,y,z,U。
三列は和零格子の有理基底なので、十八の切片指標を逆行列で戻せば次数制限なしに全単項式を拾う。
原始四乗根では三角形と道の全八台を両符号で取り、片方は互換で根を合わせ、偶置換で最小化する。
各根で射影七は二表示、射影五は四表示。残り二背景は台の濃度で分かれ、各二表示。
積座標の消滅と成分所属は本文の証明を使う。

```python
from itertools import permutations,combinations,product
from collections import Counter
from sympy import Matrix
def even(p):
    return sum(i>j for i,j in combinations(p,2))%2==0
def key(E):
    return min(tuple(sorted((p[i],p[j]) for i,j in E))
               for p in permutations(range(4)) if even(p))
def counts(edges,n):
    W=Matrix([[2 if j==t else 0 if i==t else -1 for i,j in edges] for t in range(3)])
    normal=set(permutations((2,0,-1,-1)))|set(permutations((1,1,-1,-1)))
    mon=[]
    for x in sorted(normal):
        c=W.inv()*Matrix(x[:3])
        if all(a.is_integer and a>=0 for a in c):mon.append(tuple(c))
    print('weights',sorted(mon))
    out=Counter()
    for mask in product([0,1],repeat=3):
        E=[e for e,m in zip(edges,mask) if m]
        out[key(E)]+=n
        out[key([((1,0,2,3)[i],(1,0,2,3)[j]) for i,j in E])]+=n
    return +out
D=counts([(1,2),(2,0),(0,1)],2)+counts([(3,0),(2,1),(0,2)],4)
print(len(D),sorted(D.values()),sum(D.values()))
print('all',len(D)+8,sum(D.values())+2*sum([2,6,6,2]))
```

```
weights [(0, 0, 1), (0, 1, 0), (1, 0, 0)]
weights [(0, 0, 1), (0, 1, 0), (1, 0, 0), (1, 1, 0)]
10 [2, 2, 4, 4, 4, 4, 12, 14, 14, 36] 96
all 18 128
```
