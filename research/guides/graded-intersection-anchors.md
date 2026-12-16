# 通常成分交叉の有限位数表示

[証明](../../sections/graded_intersection_anchors.tex)の位数八の検査。入力は整数だけである。
次のコードを common.py に保存し、リポジトリ直下で
`PYTHONPATH=computations python3 -P common.py` とする。
[単独の表示の検査](../../computations/verify_shift_fourth_order.py)の
全スペクトル、文字数、階数三の判定を共用する。

特殊点における射影四乗の位数が8、二文字の等重み対差の階数が3の場合だけを調べる。
四文字の指数は順序と原始根を選び直して (0,1,2,4)。
一般点の固有値比が定数であるとは仮定しない。文字数差の階数三を除いた後、
同じ特殊点から来る全ての一般支持の候補を、特殊テンソルの総重み別にまとめる。
残った支持を合併してから単一の一径数群で全てを保つことを検査する。
自己対応ブロックの偶数性は特殊点での条件で、階数の一致により使える。
代表語は辞書順で巡回軌道の最小を選び、短い軌道も含める。
各行は総重み、軌道数、残る支持数、合併に現れる代表語を表す。
ここでの全探索は必要条件を調べるためであり、全ての候補の実現を主張しない。

~~~python
from itertools import product
from verify_shift_fourth_order import counts, independent, spectra
assert spectra()=={(0,1,2,4)}
weights=(0,1,2,4)
def weight(q):return sum(weights[i] for i in q)%8
pairs=[[i for i in range(16) if weight(divmod(i,4))==z] for z in range(8)]
def allowed(words,c):
    rows=[set() for i in range(16)]
    for w in words:
        for a in range(4):
            i,j,k,l=w[a:]+w[:a]
            rows[4*i+j].add(4*k+l)
    if any(len(x)==1 for x in rows):return False
    if any(not(rows[5*i] or rows[4*i+j] or rows[4*j+i])
           for i,j in product(range(4),repeat=2) if i!=j):return False
    ranks=[]
    for z,block in enumerate(pairs):
        present=[rows[i] for i in block if rows[i]]
        low=1+int(any(r!=present[0] for r in present))
        ranks.append([r for r in range(low,len(present)) if (2*z-c)%8 or not r%2]
                     if present else [0])
    return any(sum(v)==6 and all(v[z]==v[(c-z)%8] for z in range(8))
               for v in product(*ranks))
for c in range(8):
    cycles=[q for q in product(range(4),repeat=4)
            if weight(q)==c and q==min(q[i:]+q[:i] for i in range(4))]
    union=set()
    total=0
    for mask in range(1,1<<len(cycles)):
        words=[w for j,w in enumerate(cycles) if mask>>j&1]
        if independent(tuple(map(counts,words))) or not allowed(words,c):continue
        total+=1
        union.update(words)
    assert not union or not independent(tuple(map(counts,sorted(union))))
    print(c,len(cycles),total,*[''.join(map(str,q)) for q in sorted(union)])
    if not union:continue
    m,v={1:(4,(0,4,0,0)),3:(2,(0,2,4,0)),5:(4,(0,4,0,0)),7:(1,(0,1,2,4))}[c]
    assert all((a-m*b)%8==0 for a,b in zip(v,weights))
    assert len({sum(v[i] for i in q) for q in union})==1
~~~
~~~text
0 11 0
1 7 1 0001 0133 0313 0331 1223 1232 1322
2 9 0
3 7 2 0012 0021 0102 0111 1233 1323 1332
4 10 0
5 8 1 0013 0031 0103 0122 0212 0221 1333
6 10 0
7 8 4 0123 0132 0213 0231 0312 0321 1113 1222
~~~

## 交叉成分での一径数方向

射影化で共通倍率を消す。全ての無順序二文字の組（重複可）の差から独立二行を取り、
外積の最大公約数を除いて重みの原始ベクトルを得る。符号、置換、共通加法を消した
候補を全て表示する。各候補が交叉で必ず現れるという主張は用いない。

~~~python
from itertools import combinations,combinations_with_replacement
from math import gcd
def cross(v,w):return tuple(v[i-2]*w[i-1]-v[i-1]*w[i-2] for i in range(3))
pairs=list(combinations_with_replacement(range(4),2))
d=set(tuple(a.count(i)-b.count(i) for i in range(1,4)) for a,b in combinations(pairs,2))
def normalize(t):
 return min(tuple(sorted(s*x-min(s*y for y in t) for x in t))for s in (1,-1))
r={}
for a,b in combinations(d,2):
 t=cross(a,b);g=gcd(*t)
 if g:r.setdefault(normalize((0,)+tuple(x//g for x in t)),set()).add(g)
print(len(d),*sorted(r))
~~~
