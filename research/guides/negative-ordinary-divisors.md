# 二捩れ点付き楕円四次型の一差零の流入と通常因子

[主原稿](../../sections/negative_ordinary_divisors.tex) の係数検算。
以下を /tmp/qc24.py に保存し、ルートから PYTHONPATH=computations python3 -P /tmp/qc24.py で実行する。

有理数体上の独立な五変数で計算する。元の表示は総文字零の64語に台がある。
和と差の基底での全256語を展開し、非零重みの全係数を出力する。
分母は定数と D の冪のみで、D≠0 の全特殊化で表を使える。重み零の58語は一般値で数えた。
最後に p≠0, z≠0,1 の平面上で B の後の U による二乗比の交換を照合する。
流入点が閉軌道に属さないことには原稿の軌道法空間の議論も必要である。

~~~python
from itertools import product
from collections import Counter
from verify_negative_component_quotient import coefficients, b,c,z,K
import sympy as s
p,q=s.symbols('p q')
a,d=(p+q)/2,(p-q)/2
C=coefficients(s.Matrix([[a,b],[c,d]]),z)
D=a*d-b*c
B=s.Matrix([[1,1],[1,-1]])
F=[s.diag(B,s.eye(2)),s.diag(s.eye(2),B)]*2
H=[[1,-1,0,0],[0,0,-1,1]]*2
cnt=Counter()
for w in product(K,repeat=4):
 m=sum(H[j][i] for j,i in enumerate(w))
 y=s.cancel(sum(v*s.prod(F[j][w[j],u[j]] for j in K) for u,v in C.items()))
 if y==0:continue
 cnt[m]+=1
 assert m in (-2,0,2)
 if m:
  assert s.cancel(y.subs(q,0))==0
  print(w,m,s.factor(y))
print(cnt)
assert cnt=={0:58,2:4,-2:4}
r,Q,T=s.symbols("r Q T")
r=-p
P=2*z*p+(z+1)*r
R=(-z*(z+1)*p-2*z*r)/z
assert s.expand(R+P)==0
assert s.cancel((-(z-1)*T/P)**2-(T/p)**2)==0
assert s.cancel(((z-1)*Q/P)**2-(Q/p)**2)==0
print("256 entries and plane involution: PASS")
~~~

~~~text
(0, 0, 0, 0) 2 q
(0, 1, 0, 1) 2 -q
(1, 0, 1, 0) -2 q
(1, 1, 1, 1) -2 -q
(2, 2, 3, 2) -2 -4*q*(z - 1)/(-4*b*c + p**2 - q**2)
(2, 3, 3, 3) 2 4*q*(z - 1)/(-4*b*c + p**2 - q**2)
(3, 2, 2, 2) -2 4*q*(z - 1)/(-4*b*c + p**2 - q**2)
(3, 3, 2, 3) 2 -4*q*(z - 1)/(-4*b*c + p**2 - q**2)
Counter({0: 58, 2: 4, -2: 4})
256 entries and plane involution: PASS
~~~
