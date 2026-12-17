# 純平方安定商への忘却射

[主原稿](../../sections/elliptic_graded_forgetting.tex)。[安定域の全軌道](../../sections/sklyanin_four_boundary.tex)と[三つの平方値](../../sections/sklyanin_four_compact.tex)を使う。射影枠を取り除く前に原点と微分を選ぶ。一般の曲面の被覆、反転の曲線、特別な自己同型を持つ点の上の表示を分ける。下記は Python 3 と SymPy による検算で、環の単項式の個数は非負整数、四捩れの作用は二成分を4で還元、接線の式は整数係数の多項式で計算する。

* 位数 $n$ の群の不変単項式には各変数の $n$ 乗がある。従って各指数を $0,\ldots,n-1$ に制限し、正次数の不変単項式の倍数を除いて安定群不変なものを数えれば長さが得られる。
* 位数3のときは固定された半分を基準にする。位数2と4のときは非零二捩れを $(2,2)$ に選ぶ。最後の二種類の孤立点数は本文の有限群商から与えている。
* 位数192の群の元で四つの半分のうち二つを交換するものには、十二点上の巡回型が二通りある。判別式の一般点でどちらが起こるかは、接線の比の式と第三根に対応する四点での留数比較から決まる。
* この計算は被約な通常関係の空間の幾何商について行う。正規化による量子境界での延長を通常表示の全境界点の個数に読み替えない。

```python
from itertools import product
from collections import Counter
import sympy as s
D=set(product(range(4),repeat=2))
T={v for v in D if not any(x%2 for x in v)}
def act(A,v,d=(0,0)):
    a,b,c,e=A
    x,y=v
    return ((a*x+b*y+d[0])%4,(c*x+e*y+d[1])%4)
def sizes(A,d,X):
    U=set(X)
    while U:
        x=next(iter(U))
        y=x
        n=0
        while True:
            U.remove(y)
            n+=1
            y=act(A,y,d)
            if x==y:break
        yield n
G=[((a,b,c,e),d) for a,b,c,e in product(range(4),repeat=4)
   if (a*e-b*c)%4==1 for d in T]
def perms(X):return {tuple(act(A,v,d) for v in sorted(X)) for A,d in G}
assert (len(G),len(perms(T)),len(perms(D-T)))==(192,24,192)
print('inertia',Counter((tuple(sorted(sizes(A,d,T))),tuple(sorted(sizes(A,d,D-T))))
    for A,d in G if sorted(sizes(A,d,T))==[1,1,2]))
def length(n,J,w):
    def inv(v,m):return sum(a*b for a,b in zip(v,w))%m==0
    B=list(product(range(n),repeat=len(w)))
    gens=[v for v in B if any(v) and inv(v,n)]
    return sum(inv(v,J) and not any(all(a<=b for a,b in zip(u,v)) for u in gens) for v in B)
for n,A,w in [(1,(1,0,0,1),(1,1)),(2,(-1,0,0,-1),(0,1)),
              (3,(0,-1,1,-1),(1,2)),(4,(0,-1,1,0),(2,3))]:
    p=(2,2) if n%2==0 else (0,0)
    zero={v for v in D if tuple(2*x%4 for x in v)==p}
    data=[]
    def row(X,weights):
        L=[length(n,n//i,weights) for i in sizes(A,(0,0),X)]
        return len(L),sum(L)
    data=[row(zero,w),row(D-zero,w),row(T,w[:1]) if n%2==0 else (0,0)]
    iso={1:0,2:0,3:2,4:4}[n]
    total=tuple(sum(v)+iso for v in zip(*data))
    print(n,data,iso,total)
    assert total==[(16,16),(14,20),(8,28),(13,31)][n-1]
r=s.symbols('r:3')
X,x=s.symbols('X x')
c=sum(r)
q=r[0]*r[1]+r[0]*r[2]+r[1]*r[2]
p=s.prod(r)
b=[x-t*t for t in r]
line=p-c*(X-x)
assert s.expand(s.prod(X-u for u in b)-line**2-(X-x-q)**2*(X-x))==0
for u,t in zip(b,r):assert s.expand(line.subs(X,u)-t*(x+q-u))==0
print('PASS')
```

```text
inertia Counter({((1, 1, 2), (4, 4, 4)): 24, ((1, 1, 2), (1, 1, 2, 4, 4)): 24})
1 [(4, 4), (12, 12), (0, 0)] 0 (16, 16)
2 [(2, 4), (8, 12), (4, 4)] 0 (14, 20)
3 [(2, 6), (4, 20), (0, 0)] 2 (8, 28)
4 [(1, 6), (5, 17), (3, 4)] 4 (13, 31)
PASS
```
