# 任意の有限辺での多重点条件

[等号切断環の証明](../../sections/finite_edge_extremal.tex)で使う二重点十個の例を検算する。
五座標の和が零という条件の下、二座標だけを使う点は二単位ベクトルの差の射影類である。
左右の二座標が互いに素な全30対で整数係数の追加式を評価し、各向きの全10通りに対して
零になる相手が一つであることを調べる。各座標直線に他の零点がないことと各局所環の長さは本文の証明による。
この例も六平面の例も標準AS窓ではない。

Python 3 で次をそのまま実行できる。

~~~python
from itertools import combinations
from collections import Counter
def entry(p,q):
    i,j=p
    k,l=q
    return h[i][k]-h[i][l]-h[j][k]+h[j][l]
h=[[0,2,1,1,0],[2,0,1,2,0],[2,1,0,1,0],[1,1,0,0,0],[0]*5]
pairs=list(combinations(range(5),2))
edges=[(p,q) for p in pairs for q in pairs if set(p).isdisjoint(q)]
zeros=[(p,q) for p,q in edges if not entry(p,q)]
assert len(edges)==30
assert all(Counter(e[i] for e in zeros)==Counter(pairs) for i in (0,1))
print('matching',len(zeros),len(edges))
print('pairs',' '.join(''.join(map(str,p))+'-'+''.join(map(str,q)) for p,q in zeros))
~~~

~~~text
matching 10 30
pairs 01-24 02-34 03-12 04-23 12-04 13-02 14-03 23-14 24-13 34-01
~~~
