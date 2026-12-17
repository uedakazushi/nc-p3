# 二印の単一因子と四隅の導手

[主原稿](../../sections/two_mark_divisor_normalization.tex)。[二印の両極](two-mark-joint-poles.md)で与えた行列と補間を利用する。第一と第二の旗の各二方向から一つずつ動かす。四隅は 3,5 と 4,29 の辞書順。交点での二階微分の三係数には共通の2が掛かる。各組で平方項の係数を1に揃える操作は、極上の切断が旗ごとの積であることを使う。四隅間で比較するときは定数項で揃えたままの係数を使う。

次を /tmp/conductor.py に保存し、リポジトリ直下で PYTHONPATH=computations python3 -P /tmp/conductor.py として実行する。先の検算の行列構成と補間部分を読み込む。判別式と最大公約数は標数101で評価し、判別式を求める際の整数積は SymPy の任意精度整数で行う。出力は各組の四隅での判別式の次数と導関数との最大公約数の次数、最後に第一の直線での四つの非斉次の係数を降冪順に示す。

```python
from pathlib import Path
from sympy import gcd
from itertools import product
raw=Path('research/guides/two-mark-joint-poles.md').read_text()
src=raw.split(chr(96)*3+'python'+chr(10))[1].split(chr(96)*3)[0]
exec(src.split('ix=piv')[0])
def coeff():
    exec('ix=piv'+src.split('ix=piv')[1].split('print(H)')[0],globals())
    return sum(int(H[i,j])*x**i*y**j for i,j in np.ndindex(5,5))
flags=(A,B,C,D)
s,t=symbols("s t")
def cone(H,e,f):
    z={x:-pow(e,-1,p),y:-pow(f,-1,p)}
    a,b,c=[int(P.subs(z))%p for P in (H.diff(x,2),2*H.diff(x,y),H.diff(y,2))]
    assert a*c
    return np.array([a,b,c])
pairs=list(product([0,1],[2,3]))
roots=list(product([3,5],[4,29]))
data={}
for J in [()]+[(i,) for i in range(4)]+pairs:
    V=list(flags)
    for i in J:
        V[i]=V[i]@(I+V[i^1])%p
        assert w.mat(np.stack([V[i],flags[i]]).reshape(2,4)).rank()==2
    A,B,C,D=V
    assert all(det(z) for z in V)
    assert not np.any((A@B-w.inv(E)@Y@B@A)%p)
    assert not np.any((C@D-w.inv(E)@W@D@C)%p)
    H=coeff()
    data[J]=[cone(H,e,f) for e,f in roots]
for i,j in pairs:
    row=[]
    for k in range(4):
        a,b,c=[sum(m*(int(data[J][k][l])*pow(int(data[J][k][0]),-1,p)%p) for m,J in zip((1,s,t,s*t),[(),(i,),(j,),(i,j)])) for l in range(3)]
        z=Poly(discriminant(b*b-4*a*c,t),s,modulus=p)
        h=Poly(b*b-4*a*c,t)
        q=[Poly(v,s,modulus=p) for v in h.all_coeffs()]
        assert len(q)==3 and gcd(gcd(q[0],q[1]),q[2]).degree()==0
        row.append((z.degree(),z.gcd(z.diff()).degree()))
    print(i,j,row)
    assert row==[(4,1)]*4
cross=[]
for k in range(4):
    a,b,c=data[()][k]
    d,e,f=data[(0,)][k]
    H=Poly((int(b)+int(e)*s)**2-4*(int(a)+int(d)*s)*(int(c)+int(f)*s),s,modulus=p)
    cross.append([int(u)%p for u in H.monic().all_coeffs()])
print(cross)
assert len(set(map(tuple,cross)))==4
```

```text
0 2 [(4, 1), (4, 1), (4, 1), (4, 1)]
0 3 [(4, 1), (4, 1), (4, 1), (4, 1)]
1 2 [(4, 1), (4, 1), (4, 1), (4, 1)]
1 3 [(4, 1), (4, 1), (4, 1), (4, 1)]
[[1, 4, 6], [1, 92], [1, 7, 46], [1, 12, 22]]
```
