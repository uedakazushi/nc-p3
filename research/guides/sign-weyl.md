# 対称二次形式と一般化Weyl表示

[全次数判定](../../sections/graded_sign_weyl.tex)の四次テンソルについて、
変換の四係数、対称形式の三係数を独立変数とする有理関数体で全巡回を確認する。
分母は変換の行列式の冪だけであり、階数一の二次形式も許す。
後半は行列式一に規格化した稠密表示において有理数体上の Laurent 多項式で
総文字と反対位置の二対称性を検証する。全次数の完全性と閉包への移行は原稿にある。

~~~sh
python3 - <<'PY'
from itertools import product
import sympy as s
a,b,c,d,h,j,l=s.symbols('a b c d h j l')
T=s.Matrix([[a,b],[c,d]])
D=T.det()
g=s.Matrix([[h,j],[j,l]])
f=T*g*T.T
def pair(U,V):
 return s.kronecker_product(U,V)
x,y,u,v=[s.eye(4)[:,k] for k in range(4)]
E=x.row_join(y)
R=pair(u,v)-(E*f*E.T).reshape(16,1)
S=pair(v,u)-(E*g*E.T).reshape(16,1)
P=pair(u,E)-pair(E*T,u)
Q=pair(v,E)-pair(E*T.inv(),v)
W=R*R.T-D**2*S*S.T+P*g*T.T*Q.T-D**2*Q*T*g*P.T
for i0,i1,i2,i3 in product(range(4),repeat=4):
 left=W[4*i1+i2,4*i3+i0]
 right=[1,1,-D**2,-1/D**2][i0]*W[4*i0+i1,4*i2+i3]
 assert s.cancel(left-right)==0
print('General Weyl cycle verified')
t=s.Symbol('t',nonzero=True)
B=s.Matrix([[1,1],[1,-1]])
H=pair(s.diag(B,B),s.diag(B,B))
V=(H*W.subs({a:t,b:0,c:0,d:1/t,h:1,l:t**2})*H.T).applyfunc(s.expand)
def coeff(i,j,k,l):
 L=[i,j,k,l]
 exp=sum((z//2)*(r%2) for p,z in enumerate(L) for r in L[p+1:])
 return (-1)**exp*V[4*i+j,4*k+l]
for word in product(range(4),repeat=4):
 i0,i1,i2,i3=word
 z=coeff(*word)
 if z==0: continue
 assert i0^i1^i2^i3==1
 assert z==coeff(i2,i1,i0,i3)==coeff(i0,i3,i2,i1),word
print('Opposite symmetries verified')
PY
~~~
