# 空間節点を持つ四次の全表示

[主原稿](../../sections/nodal_spatial_windows.tex)。[節点の局所環](nodal-cycle-shift.md)で接次元三なら、まず二枝の方向に水平文字を合わせる。射影の二次曲線を z=1 で読み、高さから指数 0 と ±1 の項を消す。残る極の係数が a,b、二次曲線上で消える補正が c である。

Python 3 と SymPy で水平の三関係を順に簡約する。各ブロックは候補の係数と、その係数の掛かる順序語の線型結合。大文字 A,B,C と U,V,W は二つの連続位置での Ω の係数。分母は q,h の冪だけで、q-1 と q²-h の非零性は本文の仮定内でのみ使う。二次曲線への代入と交換の式も検算する。全次数と二つの印の同一視は本文による。

```python
import sympy as s
from functools import lru_cache
q,h=s.symbols('q h',nonzero=True)
g=q**2-h
@lru_cache(None)
def nf(w):
 for t,expr in [('zx',[(q,'xz')]),('yz',[(q,'zy')]),('yx',[(h,'xy'),(g,'zz')])]:
    if t in w:return sum(a*nf(w.replace(t,v,1)) for a,v in expr)
 return s.Symbol(w)
a,b,A,B,C,U,V,W=s.symbols('a b A B C U V W')
def data(a,b,A,B,C):
 return {'x':[(b*(q**2-1),'yz'),(A,'xy'),(-A,'zz')],
         'y':[(a*(1-q**2),'xz'),(B,'xy'),(-B,'zz')],
         'z':[(a*(1-q)/q,'xx'),(b*(q-1),'yy'),(C,'xy'),(-C,'zz')]}
l=data(a,b,A,B,C)
r=data(a/q,b*q,U,V,W)
def diff(w):
 return sum(k*nf(t+w[1]) for k,t in l[w[0]])+sum(k*nf(w[0]+t) for k,t in r[w[1]])
for f in [diff('zx')-q*diff('xz'),diff('yz')-q*diff('zy'),diff('yx')-h*diff('xy')-g*diff('zz')]:
 for c in s.symbols('a b A B C U V W'):
    t=s.factor(f.diff(c))
    if t:print(c,t)
 print()
s0=s.Symbol("s",nonzero=True)
p={'x':s0,'y':q/s0,'z':1}
t={'x':q*s0,'y':1/s0,'z':1}
L=a*p['x']**2+b*p['y']**2
N=a/q*t['x']**2+b*q*t['y']**2
for u in p:
    assert s.cancel(L*t[u]-N*p[u]-sum(k*p[v]*t[w] for k,(v,w) in l[u]))==0
def check_weight(z):
    assert s.cancel(z)==0
def change(x,y,z):
    return s.Matrix([x,y,z])
for sign in [1,-1]:
    H=sign*q
    G=q**2-H
    X,Y,Z=s.symbols("X Y Z")
    R=s.symbols('R')
    def mixed(q,a,b,c,x,y,z,omega):
        return change((q**2-1)*b*y*z,(1-q**2)*a*x*z,
                      (1-q)*a*x*x/q+(q-1)*b*y*y+c*omega)
    # xz and yz are ordered as written. Omega transforms by yx=hxy+gz^2.
    m=mixed(q,a,b,C,X,Y,Z,R)
    n=mixed(1/q,q*q*b,q*q*a,q*q*C/H,Y/q,X/q,Z,H*R/q**2)
    assert (n-change(m[1]/q,m[0]/q,m[2])).applyfunc(s.cancel)==s.zeros(3,1)
    check_weight((H/q)**2-1)
    check_weight((q*H)**(-2)*q**4-1)
print('conic, axis exchange and multiplier OK')
```

```text
b -(-h + q)*(h + q)*(q - 1)*(xyy - zzy)
A -q*(q*xzy - zzz)
C h*(xxy - xzz)
U q*xzy - zzz
W -q*(xxy - xzz)

a (-h + q)*(h + q)*(q - 1)*(xxy - xzz)/q**2
B q*xzy - zzz
C -q*(xyy - zzy)
V -q*(q*xzy - zzz)
W h*(xyy - zzy)

A -h*(xyy - zzy)
B h*(xxy - xzz)
C -(-h + q**2)*(q*xzy - zzz)
U h*(xyy - zzy)
V -h*(xxy - xzz)
W -(-h + q**2)*(q*xzy - zzz)

conic, axis exchange and multiplier OK
```
