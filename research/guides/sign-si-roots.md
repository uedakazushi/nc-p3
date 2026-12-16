# SI4 のずらしと通常逆像

[有限群とトーラスの通常逆像](../../sections/graded_sign_si_roots.tex)と
[零母数](../../sections/graded_sign_si_zero.tex)に用いる。
四位置行列の射影像の比較と最高の倍率は区別する。係数は有理数体に i を加え、
最後の行で a=i/d² とする。行列の積は左作用である。
記号的な零の代入も可能なように必要な分母以外は使わない。

~~~sh
python3 - <<'PY'
import sympy as s
from itertools import product
i=s.I
a,t,u,z,d=s.symbols("a t u z d",nonzero=True)
I=s.eye(4); D=s.diag(1,1,-1,-1); A=I[:,[1,0,3,2]]; R=s.diag(1,-1,i,-i)
def Gens(l):
 if l==0:
  return (I[:,[3,2,0,1]]*s.diag(1,-1,i,-i),I[:,[2,3,1,0]]*s.diag(-1,1,-i,i),s.I)
 if l==1:
  return (I[:,[0,1,3,2]],I[:,[0,1,3,2]]*s.diag(1,-1,i,-i),s.Integer(1))
 if l==2:
  return (I[:,[2,3,0,1]]*s.diag(1,1,d,d),I[:,[3,2,1,0]]*s.diag(1,-1,i*d,-i*d),1/a)
def sl(l):
 g,h,w=Gens(l)
 return [g,h,g*(I if not l else D),h*(I if not l else D)],w
def raw(a,t,u,v,z):
 X={}
 for k,c in zip("0101 0122 0133 2222 3333 0203 0212 0213 0221 0312 0313 0331 1213".split(),
                [2,1+a,1-a,2*a,-2*a,u,z,t*(1-a),1-a,-t*(1+a),z,1+a,v],strict=True):
  for j in range(4):
   X[k]=c
   c*=(-1 if k[0]<'2' else 1)
   k=k[1:]+k[0]
 return X
def zero(x):return s.cancel(x.subs(a,i/d**2))==0
def eq(M,N,proj=False):
 if proj:
  P=M*N.inv()
  M,N=P,P[0,0]*I
  assert not zero(P[0,0])
 assert all(zero(x) for x in M-N)
def check(W,G,w):
 for l,c in W.items():
  k='';f=s.sympify(c)
  for j,x in enumerate(l):
   r,=[r for r in range(4) if G[j][r,int(x)]!=0]
   k+=str(r);f*=G[j][r,int(x)]
  assert zero(f-w*W[k])
def nu(G,w):
 return D*G[3]*G[2]*G[1]*G[0]/w
v=s.symbols('v')
for l in range(3):
 G,w=sl(l)
 check([raw(i,t,u,u,i*u),raw(i,0,u,v,z),raw(a,0,u,u,i*u)][l],G,w)
 B=[A,R**-1,A*R**-1][l]
 for j in range(4):
  eq(G[(j+1)%4],B*G[j],True)
  for x in ([A,D] if l==0 else [A,D,R]):
   eq(G[j]*x,(x.inv() if x==R else x)*G[j],True)
 for g,b,N in [(I,1,[i*D,I,-i*I][l]),([D,A,R][l],[1,-1,1][l],[i*D,-I,i*I][l])]:
  eq(nu([g*h for h in G],b*w),N)
r=s.symbols('r',nonzero=True)
def tor(r):return s.diag(1,1,r,1/r)
def H(r):return [tor(r**((-1)**j)) for j in range(4)]
for X in [A,A*R]:
 eq(nu([h*X for h in H(r)],-1),-D*tor(r**-4))
G,w=sl(1)
eq(nu([h*g for h,g in zip(H(r),G)],w),tor(r**-4))
eq(nu([A*g for g in G],-w),-I)
print("SI4 lifts, shifts and cyclic coefficients verified")
b=s.symbols('b')
V=s.zeros(256,8)
for l,c in raw(a,1,0,0,0).items():
 for h,(m,n) in enumerate((m,n) for m,n in product('0123',repeat=2) if int(m)//2!=int(n)//2):
  for j in range(4):
   if l[j]==n:V[int(l[:j]+m+l[j+1:],4),h]+=c*b**j
assert s.expand(V[[6,7,18,19,22,23,25,29],:].det()+16*b**12*(1-a*a)**2*(b*b+1)**2)==0
print("Off-diagonal Lie minor verified")
PY
~~~
