# 通常量子像の非正規曲線と導手

[主原稿](../../sections/quantum_graded_conductor.tex)。[同時指定の正規化](quantum-spectral-degree.md)から元の通常量子像に戻る。Python 3 と NumPy を使い標数零の次元下界を証明する。各行は第二次数と第一次数0から6までの階数である。巡回型から計算した上界と全て一致する。

証明書の各行は第一次数、第二次数、置換 F の値の列、挿入する線の列 L を与える。枠は0始まりの十八進一桁で記す。コピーごとの二択を全列挙し、巡回ごとに文字を割り当てる。点は評価用に固定した整数で、法1009での非零小行列式だけを使う。積の直後に剰余を取る。縮約の総和の絶対値は最大でも 2^9 × 4^18 × 1009 未満なので符号付き64ビットで足りる。

```python
def seq(lens,n=30):
 a=[1]+[0]*n
 for t in lens:
    for i in range(t,n+1):a[i]+=a[i-t]
 return [e-f for e,f in zip(a,[0]+a[:-1])]
def dims(i,j):
 return sum(v*seq(ls)[i]*seq(ls)[j]*(-1)**(j*len(ls)) for v,ls in [(1,[1,1,1,1]),(6,[2,1,1]),(8,[3,1]),(3,[2,2]),(6,[4])])//24

from itertools import permutations,product,combinations_with_replacement
from collections import Counter
from functools import lru_cache
import numpy as np
from hashlib import sha256
p=1009
M=96
X,Y=[np.array([[int.from_bytes(sha256(bytes([k,j,i])).digest()[:3],'big')%p
             for i in range(3)] for j in range(M)],dtype='int64') for k in range(2)]
X=np.column_stack((X,-X.sum(axis=1)))%p
Y=np.column_stack((Y,-Y.sum(axis=1)))%p
def sign(g):return (-1)**sum(x>y for i,x in enumerate(g) for y in g[i+1:])
def Q(a,b,c,d):return sign([a,b,c,d])*(Y[:,c]-Y[:,d])%p
Z={(a,b):Q(a,b,c,d) for a,b,c,d in permutations(range(4))}
one=np.ones(M,dtype='int64')
@lru_cache(None)
def mon(x,z):
 if x:return mon(x[1:],z)*X[:,x[0]]%p
 if z:return mon(x,z[1:])*Z[z[0]]%p
 return one
def calc(j,dest,h):
 assert sorted(dest)==list(range(2*j)) and all(l in dest for l in h)
 counts=Counter()
 for f in range(1<<j):
    ix=[-1]*(2*j);n=0
    for k in range(2*j):
        if ix[k]<0:
            a=k
            while ix[a]<0:
                ix[a]=n;l=dest[a];a=l^((f>>(l//2))&1)
            n+=1
    e=list(zip(ix[::2],ix[1::2]))
    if any(x==y for x,y in e):continue
    assert j<=9 and n<=2*j
    for lab in product(range(4),repeat=n):
        if any(lab[x]==lab[y] for x,y in e):continue
        v=[(lab[x],lab[y]) for x,y in e]
        a=(-1)**sum(x>y for x,y in v)
        counts[tuple(sorted(lab[ix[x]] for x in h)),tuple(sorted((min(x,y),max(x,y)) for x,y in v))]+=a
 return sum((v*mon(*k) for k,v in counts.items() if v),0*one)%p
def rank_insert(rows,v):
 for i,w in rows.items():
    if v[i]:v=(v-v[i]*w)%p
 k=np.flatnonzero(v)
 if len(k):
    r=k[0]
    rows[r]=v*pow(int(v[r]),-1,p)%p
    return True
cert=[
    (3,1,"10","001"),
    (4,1,"01","0001"),
    (5,1,"01","00011"),
    (2,2,"0231","02"),
    (2,2,"2301","13"),
    (3,2,"1320","002"),
    (3,2,"2130","012"),
    (4,2,"3102","0123"),
    (4,2,"0312","0013"),
    (4,2,"2310","0112"),
    (5,2,"2301","00333"),
    (1,3,"345120","5"),
    (2,3,"341520","03"),
    (3,3,"354021","034"),
    (3,3,"421503","014"),
    (3,3,"513024","125"),
    (4,3,"230541","1244"),
    (4,3,"250413","1224"),
    (1,4,"27640315","1"),
    (1,4,"36712450","5"),
    (2,4,"46537210","36"),
    (2,4,"03572614","01"),
    (2,4,"64072153","01"),
    (2,4,"53416027","57"),
    (3,4,"47256013","245"),
    (3,4,"06523714","037"),
    (3,4,"36572140","067"),
    (1,5,"3758906421","6"),
    (1,5,"5806913472","5"),
    (2,5,"2781095346","27"),
    (2,5,"5739861402","22"),
    (2,5,"8315094672","47"),
    (3,5,"7351628940","236"),
    (3,5,"8319267504","346"),
    (1,6,"9b8a36547012","6"),
    (1,6,"4a8503126b79","1"),
    (1,6,"68b924a05371","5"),
    (1,6,"93681ab57420","1"),
    (2,6,"8b90a6143527","78"),
    (2,6,"a789b0531246","03"),
    (1,7,"3da86054c7129b","6"),
    (1,7,"ad962b1c378450","8"),
    (2,7,"82a46b1cd57039","03"),
    (2,7,"b59c30182d47a6","2b"),
    (1,8,"370db94e26cf185a","9"),
    (1,8,"c475f3d8e0162b9a","0"),
    (1,9,"627c813fdg4ha0b9e5","e"),
]
assert len(cert)==47
D={}
for j in range(12):
 for i in range(7):
    U={}
    vs=[]
    D[i,j]=vs
    def add(v):
        if rank_insert(U,v):vs.append(v)
    for a,b in product(range(i+1),range(j+1)):
        if (a,b) in [(0,0),(i,j)]:continue
        for x,y in product(D[a,b],D[i-a,j-b]):add(x*y%p)
    k=dims(i,j)-(j==2)
    if (not i or not j) and k:
        for f in combinations_with_replacement(range(4),i+j):
            t=0*one
            for g in permutations(range(4)):
                v=one
                for z in f:v=v*(X if i else Y)[:,g[z]]%p
                t+=sign(g)**j*v
            add(t%p)
            if len(vs)==k:break
    for a,b,F,L in cert:
        if (a,b)==(i,j):
            assert len(L)==i
            add(calc(j,[int(v,18) for v in F],[int(v,18) for v in L]))
    assert len(vs)==k,(i,j,len(vs),k)
 print(j,[len(D[i,j]) for i in range(7)])
```

```text
0 [1, 0, 1, 1, 2, 1, 3]
1 [0, 0, 0, 1, 1, 2, 2]
2 [0, 0, 2, 2, 5, 5, 9]
3 [0, 1, 1, 4, 4, 8, 9]
4 [2, 2, 6, 7, 13, 14, 22]
5 [0, 2, 3, 8, 10, 17, 20]
6 [3, 4, 10, 13, 22, 26, 39]
7 [0, 4, 6, 14, 18, 30, 36]
8 [4, 6, 15, 20, 34, 41, 60]
9 [1, 6, 10, 22, 29, 46, 57]
10 [5, 9, 21, 29, 48, 60, 86]
11 [1, 9, 15, 31, 42, 66, 82]
```
