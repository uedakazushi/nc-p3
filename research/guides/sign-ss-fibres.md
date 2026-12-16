# SS1の全添字同型と通常逆像

[証明](../../sections/graded_sign_ss_fibres.tex)の切断と置換を照合する。
[色座標](sign-klein.md)の SS1 を使う。a,b,c は独立変数で、零点の排除は
有理数体上、c の逆元 t を加えた多項式環の単位イデアルで行う。
差商や小行列の除算は割り切れを確認し、因子の消える場合も証明で扱う。
後半は混合48語の文字格子、全置換に対する符号解、残る16語の巡回と係数比較である。
全次数性は本文の中心正則列で証明する。有限部分では双対関係による消滅と対合の行列式を照合する。

~~~sh
python3 - <<'PY'
import sympy as s
from itertools import product,permutations
from sympy.matrices.normalforms import hermite_normal_form
def opp(W):
    B=list(product('0123',repeat=2))
    return s.Matrix([[W.get(i+j+k+l,0) for j,l in B] for i,k in B])
keys='0001 0023 0032 0111 0122 0133 0203 0212 0221 0313 0331 1123 1132 1213 2223 2333'.split()
def form(F):
 W={}
 for key,b in zip(keys,F,strict=True):
  for j in range(4):
   W[key]=s.sympify(b)
   b*=(-1 if key[0]<'2' else 1)
   key=key[1:]+key[0]
 return W
def ssrep(c,d,e):
 return form([2+2*c,1,1,2-2*c,1,1,1,1,1,-1,1,-1,-1,-1,d+e,d-e])
def pro(W):
 keys=[l for l,v in W.items() if v!=0]
 first={(x,y) for x,y in product(keys,repeat=2) if all(i!=j for i,j in zip(x,y))}
 pairs={}
 for x,y in first:
  for z in keys:
   if (x,z) not in first or (y,z) not in first:continue
   if not x<y<z:continue
   l=''.join(str(int(i)^int(j)^int(k)) for i,j,k in zip(x,y,z))
   sign=(-1)**sum(i>j for r in zip(l,x,y,z) for m,i in enumerate(r) for j in r[m+1:])
   pairs.setdefault(l,[]).append((sign,x,y,z))
 return pairs
def fast(W,prod):
 V={l:s.expand(sum(e*W[x]*W[y]*W[z] for e,x,y,z in t)) for l,t in prod.items()}
 M=(opp(W)*opp(V).T).applyfunc(s.expand)
 return M
a,b,c,t=s.symbols('a b c t')
W=ssrep(a,b,c)
H=s.Matrix([[1,1],[1,-1]])
D=s.diag(H,H)
Y=s.kronecker_product(D,D)*opp(W)*s.kronecker_product(D,D)
L=[''.join(p) for p in product('xyzw',repeat=2)]
K=s.Matrix(16,16,lambda i,j:Y[4*(i//4)+j//4,4*(i%4)+j%4]).applyfunc(s.expand)/4
F=[L.index(i) for i in ['xx','xy','zz','wx','zy','zw']]
assert s.expand(K.extract(F,F).det()-16*c**2)==0
xx,xy,xz,xw,yx,yy,yz,yw,zx,zy,zz,zw,wx,wy,wz,ww=[s.eye(16)[:,i] for i in range(16)]
G=s.Matrix.hstack(xx-yy,zw-wz,xz-wx,yw-zy,xw,yz,zx,wy,
                  c*(zz+ww-xx)-2*b*zw,c*(xy+yx-2*a*xx)-2*zw)
assert (K*G).applyfunc(s.expand)==s.zeros(16,10)
assert all(s.expand(K[4*j+k,4*l+i]-(-1 if i<2 else 1)*K[4*i+j,4*k+l])==0
           for i,j,k,l in product(range(4),repeat=4))
print('Dual and pairing verified')
def vals(M):
 assert not any(s.expand(sum(M[4*i+l,4*j+l] for l in range(4)))
                for i in range(4) for j in range(4) if i!=j)
 return [s.expand(sum(M[4*i+l,4*i+l] for l in range(4))) for i in range(4)]
M=fast(W,pro(W))
X={i+k+j+l:v for (i,j,k,l),v in W.items()}
T=fast(X,pro(X))
U=(T*T).applyfunc(s.expand)
V=(M*M).applyfunc(s.expand)
R=[b,-b,a*c,-a*c]
d=4*(a*a-1)*(b*b-c*c)
k=d/2-a*b
B=vals(U*T)
P=s.cancel((B[1]-B[0])/(32768*b))
def unit(*eq):
 G=s.groebner([*eq,t*c-1],t,a,b,c,order='grevlex',domain=s.QQ)
 assert list(G)==[1]
unit(k,P,d-1)
for L,r in [(vals(U),lambda x:-512*k*x),(B,lambda x:-16384*P*x),
            (vals(V),lambda x:512*x*(d-1-6*x))]:
 assert all(s.expand(y-L[0]-r(x)+r(R[0]))==0 for x,y in zip(R,L))
Q=vals(V*M)
for i,j in product([2,3],[0,1]):
 def diff(L):
  x=s.cancel((L[i]-L[j])/(R[i]-R[j]))
  assert x.is_polynomial(a,b,c)
  return x
 unit(k,P,diff(vals(V)),diff(Q))
print('All covariant separations verified')
H=s.Matrix([[1,1],[1,-1]])
for r in [0,2]:
 L=[''.join(str(r+u) for u in p) for p in product(range(2),repeat=4)]
 F=s.kronecker_product(H,H,H,H)*s.Matrix([W.get(j,0) for j in L])
 print([(i,s.expand(j)) for i,j in zip(L,F) if j!=0])
for e,u in [(1,'0213'),(-1,'0312')]:
 for z,w in product(range(2),repeat=2):
  S=[u[2*z+i]+u[2*w+j] for i,j in product(range(2),repeat=2)]
  X=s.Matrix([[W.get(l+i+j,0) for i,j in product(u,repeat=2)] for l in S]).subs(b,e*a*c)
  assert X[1,:]==e*(-1)**z*X[2,:] and X[1,:]!=s.zeros(1,16)
  minors=[X[0,i]*X[3,j]-X[3,i]*X[0,j] for i,j in product(range(16),repeat=2)]
  f=2*e*c*(a+(-1)**z)**2-1 if z==w else s.Integer(1)
  unit(*(s.cancel(v/f) for v in minors))
  assert all(s.cancel(v/f).is_polynomial(a,c) for v in minors)
L=sorted(l for l in W if len(set(i<'2' for i in l))==2)
def row(l):return [int(l[i]==j) for i in range(4) for j in '123']+[-1]
X=s.Matrix([row(l) for l in L])
Y=hermite_normal_form(X.T)
assert len(L)==48 and Y.shape==(13,12) and s.gcd_list(
 [Y[[j for j in range(13) if i!=j],:].det() for i in range(13)])==2
B=['0001','0111','2223','2333']
for p,r in zip([p for p in permutations('0123') if int(p[0])^int(p[1])==1],
 '000000 101110 110110 011000 101000 011110 000110 110000'.split(),strict=True):
 def image(l):
  return W[''.join(p[int(i)] for i in l)]*(-1)**sum(i*int(j) for i,j in zip(row(l),r*2))
 assert all(image(l)==W[l] for l in L)
 print(''.join(p),r,[image(l) for l in B])
 for l in B:
  assert all(s.expand(image(l[j:]+l[:j])-(-1 if l[0]<'2' else 1)**j*image(l))==0 for j in range(4))
print('All mixed coefficients and uniform permutations verified')
def sirep(a,t,u,z):
 return form([1,-a,-a,-1,1,1,t+u,z-a*t,1,z+a*t,1,a,a,u-t,-a,-a])
y=s.Symbol('y',nonzero=True)
for m in (0,1):
 c=2/y**2
 F={}
 for l,v in ssrep(a,a*c,c).items():
  dest=''
  for j,x in enumerate(map(int,l)):
   for n in reversed(range(j)):
    x^=2
    v*=(-1)**((n+1)*(x%2)+m*(x//2))*y**(-(x//2))
   dest+=str(x)
  h=sum(int(i)//2 for i in dest)
  assert h%2==0
  F[dest]=v*((-1)**m*y)**(h//2)
 u=(-1)**m*2/y
 G=sirep(-1,a*u,u,u)
 assert F.keys()==G.keys() and len(G)==64
 assert F['0001']!=0 and all(s.cancel(v-F['0001']*G[l])==0 for l,v in F.items())
print('Both SI4 overlaps verified')
PY
~~~
