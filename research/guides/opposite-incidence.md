# 反対窓と調和六直線型の検算

[全体の証明](../../sections/opposite_incidence.tex)と[調和六直線型の表示](../../sections/mixed_bell_shifts.tex)の規約を用いる。
各単項変換は位置 j を h j + r に移し、元の文字の倍率を掛けてから文字を置換する。
位置ごとに第1文字（番号1）の倍率を1に規格化する。積は右から作用する。
反転 R の位置作用は 2 − j で、頂点の反転 3 − j に対応する。
全ての恒等式は有理関数体上で、割るのは非零の定数または単項式だけである。
a の一般式を全非零値で用い、安定群が増える二代表も独立に計算する。

下記をリポジトリのルートで実行する。
24語で最高直線を確認し、出力20行で時間順の合成に使う行と列も検査する。
各行は a、移動と反転で P を使うかの二数、反転と移動の符号、二乗二つの順である。
反転の二乗と移動を掛けた反転の二乗が一致する条件を比較する。
安定群と移動の尽性には上記の調和六直線型の定理を用いる。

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

## 通常支配成分と反対操作

[支配成分の定理](../../sections/opposite_dominant.tex)の補助照合。
上の Python の定義を最初の `for b in (a,i,s.Integer(1)):` の直前まで使い、次を続ける。
一移動 Y の反対を Y' として Y' J Y J = J² を同じ射影反転 J で全位置照合する。
共役の検算では反転の対角因子の符号を負に固定した。正符号でも対角因子は可換なので同じである。
最後は h が24以下の四元多重集合と符号付き軌道の直接列挙であり、全 h の証明は原稿による。

```python
for b in (a,i,s.Integer(1)):
 for m in range(1 if b==a else 2):
  for w in ([1,-1] if b==a else [1]):
   H=P(b) if m else D(1,1)
   Y=D(u,1 if m else v,w)*H*S(b)
   J=R(b) if b==a else P(b)*R(b)
   if b==a:T=D(1/v,1/u,-w)
   elif m:T=D(1 if b==i else -1,(1 if b==i else -1)/u)
   else:T=D((1 if b==i else -1)/u,1/v)
   assert (T*H*S(b)*J*Y*J).desc()==(J*J).desc()
   if b==a:continue
   for e in (1,-1):
    L=D(u,v,e)
    N=D(U,V,-1)*J
    sign=e if b==1 else 1
    left=L*N
    right=D(sign*U,sign*V,-1)*J*L
    assert left.p==right.p and left.m==right.m
from itertools import combinations_with_replacement
from math import comb
for h in range(1,25):
 f=sum(sum(q)%h==0 and sorted(-v%h for v in q)==list(q)
       for q in combinations_with_replacement(range(h),4))
 assert f==comb(h//2+2,2)
 if h%2:continue
 def orb(b,c,e):
  return {(b%h,c%h,e),((4*c-b)%h,c%h,-e),
          ((4*c-b+h//2)%h,(c+h//2)%h,-e),((b+h//2)%h,(c+h//2)%h,e)}
 cells={min(orb(b,c,e)) for b,c,e in product(range(h),range(h),(1,-1))}
 assert len(cells)==h*h//2
 assert sum(((b-4*c)%h,-c%h,-e) in orb(b,c,e) for b,c,e in cells)==2+2*(h%4==0)
print('PASS 6 shifts, 8 conjugations and 24 levels')
```

## 複比六直線型の二鎖例外と全反転

[反転軸](../../sections/opposite_axes.tex)で使う二鎖の恒等式は、
同じ先頭の定義の後に次を実行する。e は移動、h は反転の符号である。

```python
for e,h in product((1,-1),repeat=2):
 b=s.Integer(1)
 Y=D(i*e*v,v,e)*S(b)
 Z=D(U,V,h)*P(b)*R(b)
 T=D(i/v,e/v,e)*S(b)
 assert (T*Z*Y*Z).desc()==(Z*Z).desc()
 print(e,h,(Y*Z*Y*Z).desc())
```

追加成分の通常の母数域では次の一つの有理関数計算を用いる。
二つの切断の行列式は v² と −(v²−1)²/4 で、逆行列の分母は全域で非零。
相補ブロックの倍率は再構成の定義に従う。先頭係数による比の分母が消え得る
v²=−1 は二鎖と調和六直線型を別に扱う。定数体は有理数に i を加えた体である。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from verify_split_simple_surface import surface, multiply, reconstruct, EXTRA, D0, V
import sympy as s
p=surface(s.I,V)
maps=multiply(EXTRA,D0)
W=reconstruct(p,maps)
f=(V**2-1)/(2*V)
r={(0,1):f,(2,3):1/f,(0,2):s.I/V,(1,3):-s.I*V,(0,3):1,(1,2):1}
assert len(W)==32
for q,v in W.items():
 k=tuple(j for j,x in enumerate(q) if x<2)
 assert s.cancel(W[q[::-1]]-v*r[k]*(-1)**(q[1]+q[2]))==0
 assert s.cancel(v).as_numer_denom()[1].subs(V,s.I)!=0
for i in range(2):
 from verify_split_inverse_windows import cut
 print(s.factor(cut(p,i).det()))
print('PASS',len(W))
PY
```
