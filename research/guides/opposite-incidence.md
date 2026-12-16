# 反対窓と片側反転の検算

[全体の証明](../../sections/opposite_incidence.tex)と[片側反転の表示](../../sections/mixed_bell_shifts.tex)の規約を用いる。
各単項変換は位置 j を h j + r に移し、元の文字の倍率を掛けてから文字を置換する。
位置ごとに第1文字（番号1）の倍率を1に規格化する。積は右から作用する。
反転 R の位置作用は 2 − j で、頂点の反転 3 − j に対応する。
全ての恒等式は有理関数体上で、割るのは非零の定数または単項式だけである。
a の一般式を全非零値で用い、安定群が増える二代表も独立に計算する。

下記をリポジトリのルートで実行する。
24語で最高直線を確認し、出力20行で時間順の合成に使う行と列も検査する。
各行は a、移動と反転で P を使うかの二数、反転と移動の符号、二乗二つの順である。
反転の二乗と移動を掛けた反転の二乗が一致する条件を比較する。
安定群と移動の尽性には上記の片側反転の定理を用いる。

```sh
python3 -P - <<'PY'
import sympy as s
from itertools import product,permutations
i=s.I
a,u,v,U,V=s.symbols('a u v U V',nonzero=True)
def norm(d):return tuple(s.cancel(s.sympify(t)/d[1]) for t in d)
class Op:
 def __init__(self,shift,r,pi,ms):
  self.h=shift;self.r=r;self.p=pi;self.m=tuple(map(norm,ms))
 def __mul__(self,t):
  return Op(self.h*t.h,self.r+self.h*t.r,tuple(self.p[j] for j in t.p),[[t.m[j][b]*self.m[(t.r+t.h*j)%4][t.p[b]] for b in range(4)] for j in range(4)])
 def desc(self):
  assert self.p==(0,1,2,3) and self.h==1 and self.r==0 and len(set(self.m))==1,(self.p,self.h,self.r,self.m)
  x,_,y,z=self.m[0];return x,z,y
def D(u,v,e=1):return Op(1,0,(0,1,2,3),[[u,1,e,v]]*4)
def S(a):return Op(1,1,(0,1,2,3),[[1]*4,[1,1,1,-i/a],[1]*4,[i*a,-1,1,1]])
def R(a):return Op(-1,2,(3,1,2,0),[[1,1,i,-i/a],[i*a,1,-i,-i/a],[i*a,1,i,1],[-i*a,1,i,i/a]])
def P(a):
 if a==i:return Op(1,0,(3,1,2,0),[[1,1,i,1],[1,1,-i,1],[-1,1,i,-1],[-1,1,-i,-1]])
 return Op(1,0,(3,2,1,0),[[1,1,-i,1],[1,1,i,-1],[-i,1,-i,i],[-1,-i,1,-1]])
def W(a):
 w={}
 for b,sign in [(1,1),(2,-1)]:
  T=s.Matrix([[0,i*a,-1,1],[-1,0,sign,-sign],[sign,-sign,0,1],[-1,1,i/a,0]])
  for j,k in permutations(range(4),2):
   v=[b]*4
   v[j]=0;v[k]=3
   w[tuple(v)]=T[j,k]
 return w
def fixes(y,w):
 ratios=set()
 for word,c in w.items():
  v=[None]*4
  for j,k in enumerate(word):
   v[(y.h*j+y.r)%4]=y.p[k]
   c*=y.m[j][k]
  ratios.add(s.cancel(c/w[tuple(v)]))
 assert len(ratios)==1 and 0 not in ratios
for b in (a,i,s.Integer(1)):
 h=[D(1,1)] if b==a else [D(1,1),P(b)]
 for f in [S(b),R(b),*h]:fixes(f,W(b))
 for m,n in product(range(len(h)),repeat=2):
  for e,w in product((1,-1),repeat=2):
   if b!=a and w!=1:continue
   Y=D(u,v if m==0 else 1,w)*h[m]*S(b)
   Z=D(U,V,e)*h[n]*R(b)
   r=(Z*Z).desc()
   t=(Y*Z*Y*Z).desc()
   if n==0:
    assert r==(U*V,U*V,-1) and t[2]==1
    if m==0:assert t==(U*V*u*v,U*V*u*v,1)
   else:
    l=1 if b==i else -e
    assert r==(l*U**2,l*V**2,1)
    if m==1:assert t==(U*V*u,U*V*u,1)
    elif b==i:assert t==(U**2*u**2,V**2*v**2,1)
    else:assert t==(e*U**2*u**2,-e*V**2*v**2,1)
   print(b,m,n,e,w,r,t)
PY
```
