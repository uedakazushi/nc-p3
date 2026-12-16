# SI4 の二平面の復元

[正則性](../../sections/graded_sign_si.tex)・[同型](../../sections/graded_sign_si_equivalence.tex)。
有理数体上の多項式として体積形式による二切断の共変量を作る。
z の二乗を消去し、隣接切断由来の二式が共に消える二曲線で
反対切断の差の共通因子を計算する。斜めの比較では根の全符号の積を取り、
上界に余分な零点があっても本文の議論が成立する。標本の補間は使わない。最後に元の座標で、平方根の符号と零の自由倍率を含む四行の基底変更を照合する。

~~~sh
python3 - <<'PY'
import sympy as s
from itertools import product
a,t,u,z,A,T,h=s.symbols('a t u z A T h')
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
def sirep(a,t,u,z):
 keys='0001 0023 0032 0111 0122 0133 0203 0212 0221 0313 0331 1123 1132 1213 2223 2333'.split()
 W={}
 for key,b in zip(keys,[1,-a,-a,-1,1,1,t+u,z-a*t,1,z+a*t,1,a,a,u-t,-a,-a],strict=True):
  for j in range(4):
   W[key]=s.sympify(b)
   b*=(-1 if key[0]<'2' else 1)
   key=key[1:]+key[0]
 return W
def rd(v):
 return s.rem(s.expand(v),z*z-u*u-(a*a-1)*(t*t-1),z)
def ch(e):
 r=s.expand(s.cancel(e)).subs({a**2:A,u**2:T-h,t**2:T})
 assert r.free_symbols<={A,T,h}
 return s.expand(r)
W=sirep(a,t,u,z)
def cov(W):
 M=fast(W,pro(W)).applyfunc(rd)
 N=M
 for i in range(2):
  N=(N*M).applyfunc(rd)
  B=s.Matrix(4,4,lambda i,k:sum(N[4*i+j,4*k+j] for j in range(4)))
  assert B.is_diagonal()
  v,w,x,y=B.diagonal()
  yield ch((w-v)/(a*a*t*u)),ch((x-y)/(a*t*z)),ch((x+y-v-w)/(2*a*a))
E=list(cov(W))
(L,R,C),(P,Q,D)=cov({l[0]+l[2]+l[1]+l[3]:v for l,v in W.items()})
assert L==R and P==Q and C==D==0
F=s.expand(L/64)
assert F==s.expand(-7*(A-1)**2-4*A*(T-h)+4*h*(h-1))
T0=s.solve(F,T)[0]
assert s.cancel((P/256).subs(T,T0)+32*(3*A+2*h+1)**2*(-A*A+A*h+A+h-2))==0
assert s.expand(E[0][2].subs(T,0)-768*(A-1)*(A+2*h-1))==0
def gcd(L):
 return s.Poly(s.gcd_list([s.fraction(s.cancel(x))[0] for x in L]),A).monic().as_expr()
for j,f in enumerate([-(3*A+1)/2,(A*A-A+2)/(A+1)]):
 def red(v):return s.factor(v.subs(T,T0).subs(h,f))
 x=red(T*(T-h))
 y=red(T*(A*T-h-A+1)/A)
 R=[]
 for v,w,b in E:
  l,m,n=map(red,[v,w,b])
  R.append([l,m,(4*n*n-l*l*x-m*m*y)**2-4*l*l*m*m*x*y])
 assert [gcd(v) for v in zip(*R)]==[s.expand(v) for v in (
  [1,1,(A-1)**2*(A+1)**2] if j==0 else [A-1,A-1,(A-1)**10])]
v,w,b=[s.factor(g.subs(h,1)) for g in E[0]]
assert s.expand(v+w)==s.expand(v-256*(A-1)*(A+1))==0 and s.expand(b+3*v*(T-1))==0
v,w,b=E[1]
assert s.expand((b+3*(v-w)/16).subs({h:1,T:s.Rational(9,8)})+1728*A*(A-1)*(A+1))==0
print('SI4 covariant separation verified')
def raw(a,t,u,z):
 X={}
 for k,c in zip("0101 0122 0133 2222 3333 0203 0212 0213 0221 0312 0313 0331 1213".split(),
                [2,1+a,1-a,2*a,-2*a,u,z,t*(1-a),1-a,-t*(1+a),z,1+a,u],strict=True):
  for j in range(4):
   assert k not in X or s.cancel(X[k]-c)==0
   X[k]=c
   c*=(-1 if k[0]<'2' else 1)
   k=k[1:]+k[0]
 return X
def test(S,e,m,n,ell,z):
 V=raw(a,t if e==1 else 0,u,z)
 b=a if (S==0)==(e==1) else 1/a
 c=s.cancel((1+b)/(1+a))
 L=1/(b if S else 1)
 N=[n,e/n,n,e/n]
 D=[1,m*e*c/(b if S else 1),e,m*c/(b if S else 1)]
 sq=ell*L/(e*n)
 U,Z=(ell*u,ell*m*z/N[1]) if not S else (-ell*m*z/N[1],-ell*u)
 target=raw(b,ell*m*t/c if e==1 else 0,U,Z)
 for l,v in V.items():
  k='';f=v;h=0
  for j,i in enumerate(map(int,l)):
   f*=[1,e**j*m,D[j],D[j]*N[j]][i]
   if i>=2:h+=(-1)**j
   k+=str(i^((2+j%2)*S))
  assert not h%2 and s.cancel(f*sq**(h//2)-L*target[k])==0
n=s.symbols('n')
for S,e,m,r in product([0,1],[1,-1],[1,-1],[1,-1]):
 ell=r*((1/a if S else 1) if e==1 else s.I*(1 if S else 1/a))
 for j in [-1,1]:test(S,e,m,s.Integer(j),ell,z)
 if not S:test(S,e,m,n,ell,0)
print('All four parameter changes verified')
PY
~~~
