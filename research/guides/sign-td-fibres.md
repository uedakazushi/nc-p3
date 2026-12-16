# 特異接線と原始四乗根の通常族

[特異接線](../../sections/graded_sign_td_fibres.tex)で使う有限計算を再現する。
a,d は独立変数、e は両符号であり、体積形式の計算を含め有理数体上で実施する。
対角群は整数Smith形、基底変換は有理数体に i を加えた体で照合する。
一移動の巡回倍率を非零係数の比から選ぶ際にも、結論は多項式恒等式で確認し、
係数の消える特殊点に同じ変換を用いる。全次数性の証明は本文の中心正則列による。

~~~sh
python3 - <<'PY'
import sympy as s
from itertools import product
from sympy.matrices.normalforms import smith_normal_form
a,d=s.symbols('a d')
def opp(W):
    B=list(product('0123',repeat=2))
    return s.Matrix([[W.get(i+j+k+l,0) for j,l in B] for i,k in B])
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
def tw(a,d,e):
 W={}
 for l,v in zip('0001 0023 0032 0111 0122 0203 0212 0221 2223 2333'.split(),[a,-e,-e,1,-e,1,1,-e,d,1]):
  for j in range(4):
   W[l]=s.sympify(v);v*=(-1 if l[0]<'2' else 1);l=l[1:]+l[0]
 return W
i=s.I
A=s.diag(1,-1,1,-1);D=s.diag(1,1,-1,-1);J=s.diag(1,-i,i,1)
P=s.eye(4)[[2,3,0,1],:]
G=P*s.diag(1,i,1,i)
def inv(z):
 x,y,m,n=z
 return [((A**(x*j))*G**x*J**y*D**m*A**n) for j in range(4)]
def mov(W,z):
 T=s.eye(4)
 O={}
 L=[]
 for f in inv(z):
  L.append(T.inv());T=f*T
 for l,v in W.items():
  g=''
  for j,h in enumerate(map(int,l)):
   ((r,_),)=list(L[j][:,h].todok())
   g+=str(r);v*=L[j][r,h]
  O[g]=s.expand(v)
 return O
def cycle(Z,k):
 assert all(s.expand(Z[l[1:]+l[0]]-k*(-1)**(int(l[0])//2)*v)==0 for l,v in Z.items())
for e in [1,-1]:
 W=tw(a,d,e)
 cycle(W,-1)
 L=[''.join(p) for p in product('0123',repeat=2)]
 X=s.Matrix([[W.get(j+k,0) for k in L] for j in L])
 F=[L.index(j) for j in ['00','11','01','23','02','03']]
 assert X.extract(F,F).det()==1
 xx,xy,xz,xw,yx,yy,yz,yw,zx,zy,zz,zw,wx,wy,wz,ww=[s.eye(16)[:,j] for j in range(16)]
 H=s.Matrix.hstack(xy+yx,zw-wz,xz+e*zx,xw-yz,yz-e*wx,yz+e*zy,yw,wy,
                   xx-a*yy+e*ww,zz+e*yy-d*ww)
 assert (X*H).applyfunc(s.expand)==s.zeros(16,10)
 h=a*d
 for j,V in enumerate((W,{x+z+y+w:v for (x,y,z,w),v in W.items()})):
  M=fast(V,pro(V))
  assert s.expand(M.trace()+64*(h+1))==0
  N=M*M
  B=s.Matrix(4,4,lambda p,q:sum(N[4*p+r,4*q+r] for r in range(4)))
  assert (B-s.diag(B[0,0],B[1,1],B[0,0],B[1,1])).applyfunc(s.expand)==s.zeros(4)
  assert s.expand(B[0,0]-B[1,1]-[-128*h,16*(4*h-1)][j])==0
  if j==0:assert s.expand(B.trace()-512*(2*h*h+2*h+1))==0
print('Dual, pairing and covariants verified')
W=tw(a,d,1)
L=[l for l,v in W.items() if not v.free_symbols]
def row(l):return [int(l[j]==k) for j in range(4) for k in '123']+[-1]
X=s.Matrix([row(l) for l in L])
assert X.shape==(32,13)
assert list(map(abs,smith_normal_form(X,domain=s.ZZ).diagonal()))==[1]*11+[2,4]
for f,b in [(J,d),(G,a)]:
 V=tw(-a,-d,1) if f==J else tw(d,a,1)
 ratios=set()
 for l,v in W.items():
  m='';q=v
  for j,r in enumerate(map(int,l)):
   R=f if f==J else A**j*f
   ((p,_),)=list(R[:,r].todok())
   m+=str(p);q*=R[p,r]
  ratios.add(s.cancel(q/V[m]))
 assert len(ratios)==1
print('Diagonal lattice and both parameter maps verified')
for x,y,m,n in product(range(2),repeat=4):
 h=0 if not x and y else a
 W=tw(h,(-1)**y*h if x or y else d,1)
 Z=mov(W,(x,y,m,n))
 k=next(s.cancel(Z[l[1:]+l[0]]*(-1)**(int(l[0])//2)/v) for l,v in Z.items() if v!=0)
 cycle(Z,k)
 if not n:
  assert k==[[-1,-i],[i,1]][x][y]
 if x and not y and not n:
  c=(-1)**m*(-i)*a
  r=[1,i**m,i**m,-i**(2*m)]
  V={l:s.expand(i**(1-m)*v*s.prod(r[int(j)] for j in l)) for l,v in Z.items()}
  cycle(V,i)
  T={'0001':1,'2223':-1,'0023':1,'0032':-i,'0122':1,
     '1022':i,'0203':-i*c,'0212':c,'0313':-i,'1213':1}
  assert all(s.expand(V[l]-v)==0 for l,v in T.items())
  assert set(V)=={l[j:]+l[:j] for l in T for j in range(4)}
print('All shifts and fourth-root forms verified')
for m in (0,1):
 V=mov(tw(0,0,1),(0,1,m,0))
 V={''.join(str(int(j)^2) for j in l):v for l,v in V.items()}
 cycle(V,i)
 # scale (h,1,i,-1/h), divide by h, h^4=i
 h=s.Symbol('h')
 V={l:s.cancel(v*s.prod([h,1,i,-1/h][int(j)] for j in l)/h) for l,v in V.items()}
 e=(-1)**m
 T={'0111':1,'2333':1,'0203':1,'0212':1,'0023':-i*e,'0032':e,
    '0122':e,'1022':-i*e}
 for l,v in T.copy().items():
  for n in range(3):
   v*=i*(-1)**(int(l[0])//2)
   l=l[1:]+l[0];T[l]=v
 assert all(s.rem(s.fraction(s.cancel(V.get(l,0)-T.get(l,0)))[0],h**4-i,h)==0 for l in V.keys()|T.keys())
 V=mov(tw(a,-a,1),(1,1,m,0))
 r=[1,(-i)**m,i**m,1]
 V={''.join(str(int(j)^2) for j in l):s.expand(-i**m*v*s.prod(r[int(j)^2] for j in l)) for l,v in V.items()}
 cycle(V,-1)
 H=s.Matrix([[0,1],[-1,0]])
 Z=s.diag(1,0)
 K=-i*Z
 L=-i*s.Matrix([[0,1],[1,0]])
 Y=s.diag((-1)**m*a,1)
 assert K*H*Y-Y*H*K==L
 U=H.reshape(4,1).col_join(L.reshape(4,1))
 R=Z.reshape(4,1).col_join(K.reshape(4,1))
 E=U*R.T+R*U.T
 Q=s.kronecker_product(Y,H)+s.kronecker_product(H,Y)
 for M,keys in [(E,'00 01 10 11 22 23 32 33'),(Q,'02 03 12 13')]:
  assert s.Matrix([[V.get(j+k,0) for k in keys.split()] for j in keys.split()])==M
print('Both repeated roots and both rank-one overlaps verified')
PY
~~~
