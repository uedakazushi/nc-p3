# 反対二位置の共通三割線

[直接証明](../../sections/opposite_trisecant_scroll.tex)は四辺有限な標準有限Frobenius窓で、
射影同定できない一組の反対位置を扱う。同じ長さ3の部分を両位置で直線に入れることが問題である。
各台点で元の点環が曲線状なら、他の因子の型も全次数AS性も問わない。
二つの異なる長さ3の部分が各々の位置で直線に入ることは排除していない。

## 短縮できる依存

曲線状の重複点の[四式](../../sections/finite_curvilinear_contractions.tex)と
[二次の法方向](../../sections/finite_long_site.tex)では、余因子軌跡が有限であることの用途を切り離せる。
[長さ三の階数](long-site-ranks.md)を含む一般被約性の検証では、各次元計算の仮定を別に確認する。
[二印での三割線](../../sections/finite_two_mark_adjacent_lines.tex)のうち同じ三点の共線性を除く箇所にも使える。

## 検算

下を /tmp/scroll.py に保存し、SymPy で python3 -P /tmp/scroll.py を実行する。
有理数係数で交代形式の階数三の行の恒等式、六小行列式の独立性、
スクロール上の積の単項式数、束の次数、長さの等号を調べる。
残余の持上げ、層の全射、核の部分束性と像層への降下は本文で証明する。

```python
from itertools import combinations,combinations_with_replacement as pairs
from sympy import Matrix, symbols, expand, Poly
x,y,z,b,c,h=symbols('x y z b c h')
v=b*y-c*x
X=Matrix([x,y,z,0])
Y=Matrix([b*z,c*z,h,v])
p,q,r,u,w,j=[expand(X[i]*Y[k]-X[k]*Y[i]) for i,k in combinations(range(4),2)]
assert expand(p+j)==0 and expand(c*q-b*u+h*v)==0
m=symbols('m0:7')
X,Y=Matrix([m[0],m[1],m[3],m[5]]),Matrix([m[1],m[2],m[4],m[6]])
mons=[a*b for a,b in pairs(m,2)]
def coeff(f):
    g=Poly(f,*m)
    return [g.coeff_monomial(t) for t in mons]
assert Matrix([coeff(X[i]*Y[k]-X[k]*Y[i]) for i,k in combinations(range(4),2)]).rank()==6
s,t=symbols('s t')
S=dict(zip(m,[s*s*z,s*t*z,t*t*z,s*x,t*x,s*y,t*y]))
assert len({a.subs(S) for a in mons})==22
degrees=[2,1,1]
sq=[i+j for i,j in pairs(degrees,2)]
assert sum(sq)==16 and sum(i+1 for i in sq)==22
assert sum(i-1 for i in degrees)*2+2==4
print('scroll 28 -> 22, kernel 6; skew relations OK')
for m1 in range(1,4):
    for m2 in range(1,4):
        for overlap in range(min(m1,m2)+1):
            if 20-m1-m2+overlap-6<=8:
                assert (m1,m2,overlap)==(3,3,0)
print('distinct maps require disjoint supports of length 3')
```

```text
scroll 28 -> 22, kernel 6; skew relations OK
distinct maps require disjoint supports of length 3
```
