# 接点の旗と二重二次曲線

[証明](../../sections/tacnode_ribbon_limits.tex)の恒等式の再現。リポジトリ直下で以下の Python を実行する。
[四列の生成](../../computations/verify_quartic_tacnode.py)は有理数上の定数行列とし、
その後の比較は有理数係数の多項式環で行う。係数が各変数で一次以下であることを先に確認し、
s=0,1 の各場合に四隅での値から Segre 表示の線型独立性を検査する。
切断の主列の逆行列は定数行列である。最後の十五項は各多項式の非零定数倍を持つ
語の存在を検査する。零となる母数での重み判定は本文で分けている。
全次数認識と二つの既約二次曲面による尽性は本文を参照。

```python
from pathlib import Path
import sympy as sy
src=Path('computations/verify_quartic_tacnode.py').read_text()
exec(src[:src.index('r = symbols("r"')] + src[src.index('ix = [22'):src.index('weight =')])
s,t,h=symbols('s t h')
b=t-S(5)/8
c=h+b/4+S(3)/8
d=(b-3*c+b*b-4*b*c)/2
words=list(product(range(4),repeat=4))
p0=Matrix(Q1*Matrix([1,b,c,d])).applyfunc(expand)
M=[sy.eye(4) for j in range(4)]
for j in range(4):M[j][1,3]=S(j)/4
for i,w in enumerate(words):
    m=sum([0,1,2,1][k] for k in w)
    if m<4:assert p0[i]==0
    if m>4:p0[i]=0
W=kronecker_product(*[m.T for m in M])*p0
W=Matrix([cancel(v.subs({t:t/s,h:h/s**2})*s**w.count(3)) for w,v in zip(words,W)])
for v in W:
    assert sy.Poly(v,s,t,h).degree(t)<=1 and sy.Poly(v,s,t,h).degree(h)<=1
for r in (0,1):
    cols=Matrix.hstack(*(W.subs({s:r,t:i,h:j}) for i,j in product(range(2),repeat=2)))
    assert cols.rank()==4
x,y,z,w,X,v,Z,L=symbols('x y z w X v Z L')
u=Matrix([x,y,z,w])
J=[1,2,3,5,6,11]
H=h+t**2-s**2/64
for j in range(4):
    a=(-1)**j*t-s/8
    b=(-1)**j*t+s/8
    Y,B=(v,L) if j<3 else (-v,-L)
    E=Matrix([x*Y-(y+s*w/4)*X,x*Z-y*Y-h*w*B-b*y*B+a*w*Y,
              x*B-w*X,z*X-y*Y-h*w*B+b*y*B-a*w*Y,
              z*Y-(y-s*w/4)*Z,z*B-w*Z])
    R=E.jacobian(u).reshape(24,1).jacobian([X,v,Z,L]).reshape(6,16)
    V=R[:,J].inv()*R
    P=Matrix(16,16,[W[(i%4**j)*4**(4-j)+i//4**j] for i in range(256)])
    assert (P-V.T*P[J,:]).applyfunc(expand).is_zero_matrix
    assert expand(P[J,J].det(method='domain-ge')+H**2)==0
    if j==0:
        F=E.subs({s:1,Z:1,z:1,L:w,v:y-w/4})
        sub=sy.solve([F[1],F[3]],x,X)
        assert expand(2*F.subs(sub)[0]-w**2*((t+S(1)/8)*y-h*w))==0
        assert expand(2*F.subs(sub)[2]-w**2*(y+(t-S(1)/8)*w))==0
print('Segre spans, four edge frames, determinants and double conic PASS')
N={w:factor(v.subs(s,1)) for w,v in zip(words,W) if expand(v.subs(s,1))}
for w,f in N.items():
    assert N[tuple([2,1,0,3][i] for i in w)]*(-1)**w.count(3)==-f
    assert N[w[2:]+w[:2]]**2==f**2
    assert w.count(0)==w.count(2)
D={}
for w,f in N.items():
    key=''.join(str(w[j::2].count(k)) for j in (0,1) for k in (1,3))
    D.setdefault(key,[]).append(f)
a,b=t-S(1)/8,t+S(1)/8
for key,f in zip('0000 2000 0020 1010 0101 1100 0011 1001 0110 2011 1120 0211 1102 0200 0002'.split(),
                 [1,1,1,1,h,a,b,b,a,b,a,h*a,h*b,h+a/4,h-b/4]):
    assert any(expand(g/f).is_number or cancel(g/f).is_number for g in D[key]),key
print('Symmetry and fifteen weight tests PASS')
```

出力

```text
Segre spans, four edge frames, determinants and double conic PASS
Symmetry and fifteen weight tests PASS
```
