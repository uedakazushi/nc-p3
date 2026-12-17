# 固有値の合流と全通常表示の復元

[主原稿](../../sections/graded_spectral_collisions.tex)。[交叉の位数](graded-intersection-anchors.md)と[良い商の正規化](graded-spectral-products.md)を使う。順序付き成分を一つ固定してから真の固有値の一致を調べる。特性多項式を固定した部分には非半単純な点も残す。

次の Python 3 の計算は捩れ定数を有理数の加法群の整数による商で表す。線型重みは行列式を固定して原始化する。曲線では各非定数比が一になる全パラメーターを列挙する。曲面では Bézout の等式で独立な二変数を取り直し、各一致曲線上で同じ検査を行う。出力する曲線数は順序付きであり、本文では置換による合流を別途用いる。点は順序を忘れて数える。これは合流候補の検算であり、個々の添字保持類における実現をすべて主張するものではない。

```python
from itertools import combinations,product
from math import gcd
from fractions import Fraction as F
pairs=list(combinations(range(4),2))
def roots(a,d):
    if d:
        for j in range(abs(d)):
            yield ((a+j)/d)%1
def spectra(rows):
    out=set()
    for i,j in pairs:
        a,u=rows[i]
        b,v=rows[j]
        for s in roots(b-a,u-v):
            out.add(tuple(sorted((c+w*s)%1 for c,w in rows)))
    return out
def line(weights,signs=(0,0,0,0)):
    a=[F(x,2) for x in signs]
    m=sum(weights)
    d=gcd(*(4*x-m for x in weights))
    return spectra([(c-sum(a)/4,(4*x-m)//d) for c,x in zip(a,weights)])
for w in ('0124','0123','0012','0112','0001','0011'):
    print(w,len(line(list(map(int,w)))))
print('0012 minus',len(line([0,0,1,2],(0,1,0,0))))
def surface(rows):
    points=set()
    ordered=set()
    for i,j in pairs:
        x,y,z=rows[i]
        l,r,s=rows[j]
        d=gcd(y-r,z-s)
        if not d:continue
        a,b=(y-r)//d,(z-s)//d
        p,q=next((p,q) for p,q in product(range(-8,9),repeat=2) if a*p+b*q==1)
        for c in roots(l-x,d):
            ordered.add(min((a,b,c),(-a,-b,-c%1)))
            points.update(spectra([((e+(p*u+q*v)*c)%1,b*u-a*v) for e,u,v in rows]))
    print('ordered curves and unordered points',len(ordered),len(points))
z=F(0)
for e in (z,F(1,2)):
    surface([(z,1,0),(e,1,0),(z,0,1),(e,-2,-1)])
surface([(z,1,0),(z,-1,0),(z,0,1),(z,0,-1)])
surface([(z,1,0),(z,1,1),(z,1,-1),(z,-3,0)])
```

```text
0124 20
0123 5
0012 8
0112 2
0001 4
0011 2
0012 minus 14
ordered curves and unordered points 4 4
ordered curves and unordered points 6 6
ordered curves and unordered points 6 3
ordered curves and unordered points 8 10
```
