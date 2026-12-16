# 階数1での通常表示の特殊化

[主原稿](../../sections/exchange_corner_contact.tex) の式を検算する。以下を /tmp/qc23.py に保存し、
ルートから PYTHONPATH=computations python3 -P /tmp/qc23.py で実行する。

係数は有理数体に虚数単位と各不定元を添加したもの。共通の辺では交叉条件で規格化した
W=X,V=Y を使う。Q ではさらに Y=−X とする。総ビット和零の64語以外は台にない。
最後の文字を反転して総文字1に戻し、コサイクルと各位置の対角符号を照合する。
二本目の弧は Y=−X を課す前の恒等式も調べる。課すと 1+XY=1−X² で原稿の弧になる。
特殊値では Y−X のみを可逆とし、D/ε の定数項が1なので、対角係数が零の場合も含む。
安定点への一移動の延長と他の代表の排除は主原稿の証明による。

~~~python
from itertools import product
import sympy as s
X,Y=s.symbols('X Y')
I=s.eye(4)
J=s.diag(1,1,-1,-1)
K=s.diag(1,-1,1,-1)
P=I[:,[2,3,0,1]]
B=s.diag(s.I,s.I,1,1)
Q=I[:,[1,0,3,2]]*B
R=s.zeros(16,6)
for i,x in enumerate([X,Y,1,-1]):R[5*i,0]=x
for i,x in enumerate([1,1,X,-Y]):R[5*i,1]=x
for j,row in enumerate([[1,4],[11,-14],[2,8,7,-13],[3,12,6,-9]],2):
 for i in row:R[abs(i),j]=s.sign(i)
for g,h,r in [(P,P*K,R),(P*K,P,R),(Q,Q*J,R.subs(Y,-X)),(Q*J,Q,R.subs(Y,-X))]:
 L=s.kronecker_product(g,h)*r
 assert L[:,:2]==(r[:,[1,0]] if g==P or g==P*K else r[:,:2]*s.diag(1,-1))
 for k in range(2,6):
    assert any(L[:,k]==f*r[:,l] for l in range(2,6) for f in (1,-1,s.I,-s.I))
print('Common edge preserved for the two alternating symmetries: PASS')
from verify_negative_component_quotient import a,b,c,d,z,D,words,coefficients
from itertools import combinations
x=s.Matrix([[a,-b],[-c,d]])
u=s.Matrix([[1,1],[1,z]])
v=s.Matrix([[1,1],[z,1]])
m=v*x.inv()*u
m0=x.row_join(u).col_join(v.row_join(m))
f=coefficients(s.Matrix([[a,b],[c,d]]),z)
def coef(w):
    i,j,k,l=w
    h=i^j
    if h==0:return m0[i,k]
    if h==1:return m0[k,i]
    return z**((i==3 and h==2)+(k==3 and h==3))
def twist(w):
    return (-1)**sum((w[i]>>1)*(w[j]&1) for i,j in combinations(range(4),2))
for w in words:
    i,j,k,l=w
    t=coef(w)*twist((i,j,k,l^1))*(-1)**((j==1)+(k in (1,3))+(l==2))
    assert s.factor(f[w]-t)==0
def same(A,B):
 C=A*B.inv()
 assert C==s.eye(4)*C[0,0] and C[0,0]!=0
same(P*P,I)
same(Q*Q,J)
same(P*Q,J*Q*P)
for g,h in product([J,K],[P,Q]):
 same(g*h,h*g)
print('64 coefficient signs and projective group relations: PASS')
e=s.symbols('e')
for j in [0,1]:
 az=X+e**2
 bz=-X+(1-X**2 if j==0 else 1+X*Y)*e/(Y-X)
 cz=-(1+e)*bz-(1+e)**j*(az+Y)
 H={a:az,b:bz,c:cz,d:Y,z:1+e}
 assert s.cancel(D.subs(H)/e).subs(e,0)==1
 N=m.subs(H).applyfunc(lambda x:s.factor(s.cancel(x).subs(e,0)))
 assert N==(s.Matrix([[X,X],[Y,Y]]) if j==0 else s.Matrix([[-Y,-Y],[-X,-X]]))
print('Both arcs, including zero diagonal entries: PASS')
~~~

~~~text
Common edge preserved for the two alternating symmetries: PASS
64 coefficient signs and projective group relations: PASS
Both arcs, including zero diagonal entries: PASS
~~~
