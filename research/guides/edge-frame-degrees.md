# 外の二枠の軌道次数と成分次数

[主原稿](../../sections/edge_frame_degrees.tex)。Fulton の Intersection Theory §4.2 の滑らかな周囲を替える公式を使う。以下の整数展開で coeff は二因子分の接束の比の係数、T は四因子分に (1+H)³⁰ を掛けた次数 (3,i,3,j) の係数である。factor はさらに (1+h) の負冪を掛けたもの。各因子は次数3で打ち切る。最初の七行の右端は混合次数を h の冪で順に置き換えた累積値で、6 の行だけは実際には現れない項を足して Segre 埋め込みの次数を検査する。その後に対角、階数条件の次数、各次元での成分次数和の整数上界、最後に三整数の全候補の像の個数を表示する。Python 3 と SymPy を用いる。

```python
from math import comb,factorial
from itertools import product
def coeff(i,j):
    return sum(comb(4,a)*comb(4,b)*(-1)**(i+j-a-b)*comb(15+i+j-a-b,15)*comb(i+j-a-b,i-a)
        for a in range(i+1) for b in range(j+1))
def T(i,j):
    z=0
    for a,b,c,d in product(range(4),range(i+1),range(4),range(j+1)):
        n=a+b+c+d
        z+=comb(30,n)*comb(n,a+b)*comb(a+b,a)*comb(c+d,d)*coeff(3-a,i-b)*coeff(3-c,j-d)
    return z
def factor(i,j):
    return sum(T(3-i-a,3-j-b)*(-1)**(a+b)*comb(i+j+a+b,a+b)*comb(a+b,a)
               for a in range(4-i) for b in range(4-j))
D=comb(30,15)-T(3,3)
rows={}
assert D==-38228976
for a in range(7):
    row=[(i,a-i,factor(i,a-i)) for i in range(4) if 0<=a-i<=3]
    rows[a]=row
    D+=sum(v*comb(a,i) for i,j,v in row)
    print(a,[v for i,j,v in row],D)
    if a==2:base=D
    if a==3:low=D
    if a==5:high=D
assert D==comb(30,15)
poly=base+sum(v*(comb(3,i)-1) for i,j,v in rows[3])+2*factor(2,2)
print('diagonal',poly)
from sympy import Matrix
delta=int(Matrix(10,10,lambda i,j:comb(int(25+j-i),15)).det())
print('determinantal',delta)
for d in (45,44,37,35,34,33,32,30,29):
    upper=delta*comb(125-d,65)//(high if d>=44 else low)
    print(d,upper)
values={factor(1,3)*i+factor(2,2)*j+factor(2,3)*k
        for i,j,k in product(range(9),range(7),range(21))}
assert len(values)==1323
print('distinct',len(values))
```

```text
0 [33731024] -4497952
1 [14426560, 14426560] 24355168
2 [6799360, 10432056, 6799360] 58818000
3 [2253280, 5942096, 5942096, 2253280] 98977136
4 [1848996, 3202456, 1848996] 132983840
5 [888408, 888408] 150752000
6 [218276] 155117520
diagonal 88991296
determinantal 495184044896651882705920
45 21797235574063326285531544860216
44 110348505093695589320503445854847
37 4352215101991749066527785752353922150
35 58102071611589850038145939793924860704
34 203357250640564475133510789278737012467
33 692921002182664137491962689394215005444
32 2301487614392420170955447504059356982370
30 23623315398303807042105915185344894083408
29 73156073491521466969102188961068059097007
distinct 1323
```
