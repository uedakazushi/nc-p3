# 共通方向のない三次核と周期

[主原稿](../../sections/finite_coprime_cubics.tex) の行列比較を Python 3 と SymPy で行う。最初にテンソルと全ての行列積の恒等式を一変数有理関数体で検査する。次に接空間を各次数で計算し、単位三角群の微分の像を除いた上の一移動と符号の作用を求める。表示行列の基底は一般点のものであり、全母数での指標の一致には主原稿の定階数と有限群表現の議論を使う。特定の分母が特殊値でも非零であると仮定しない。

```sh
python3 -P - <<'PY'
import sympy as S
from itertools import product
words=list(product(range(4),repeat=4))
pairs=list(product(range(4),repeat=2))
wt=[0,1,1,2]
def deg(w):return sum(wt[i] for i in w)
def cyc(w,i):return w[i:]+w[:i]
u=S.symbols("u",nonzero=True)
r=u**4
alpha=[S.diag(1,t) for t in (1,r,1,r)]
W={w:0 for w in words}
for i in range(4):
 U=(-1/r)**(i%2)
 for a,b in product([1,2],repeat=2):
  t=U*alpha[i+2 if i<2 else i-2][a-1,b-1]
  for w,f in [((3,0,a,b),-t),((3,a,0,b),t),((3,a,b,0),-t)]:
   W[cyc(w,-i)]=f
 W[cyc((3,0,3,0),-i)]=U
for w in product([1,2],repeat=4):
 a,b,c,d0=[x-1 for x in w]
 W[w]=alpha[0][a,b]*alpha[2][c,d0]-1/r*alpha[1][a,b]*alpha[3][c,d0]
def cut(W,i):
 return S.Matrix([[W[cyc(a+b,-i)] for b in pairs] for a in pairs])
B=[1,2,3,7,11,12]
O=[j for j in range(16) if j not in B]
def mk(M):
 A=M.extract(B,B);D=M.extract(O,O)
 L=M.extract(O,B);R=M.extract(B,O)
 return A,L,R,D
def ident(M):
 A,L,R,D=mk(M)
 assert M.rank()==6 and A.det()!=0
 return A.inv()
AI=[ident(cut(W,i)) for i in range(2)]
def eqs(M,i):
 A,L,R,D=mk(M)
 H=AI[i]
 C=H*A-S.eye(6)
 assert (C**3).is_zero_matrix
 return list(D-L*(S.eye(6)-C+C**2)*H*R)
def fail(W,i):
 return eqs(cut(W,i),i)
def gau(i,r,s,w):
 return W[w[:i]+(s,)+w[i+1:]] if w[i]==r else 0

def act(w):
 phi=[0,2,1,3]
 src=cyc(tuple(phi[n] for n in w),-1)
 coeff=-S.prod([1,1/u,u,u**(2*(-1)**i)][n] for i,n in enumerate(w))
 return src,coeff
assert all(S.cancel(W[w]-act(w)[1]*W[act(w)[0]])==0 for w in words)
a0=S.diag(1,1,-1,1)
n0=S.diag(1,-1,-1,1)
def D(i):
 h=u**(2*(-1)**i)
 return S.Matrix([[1,0,0,0],[0,0,1/u,0],[0,u,0,0],[0,0,0,h]])
def R(i):
 a,b,e=(r,1,-r) if i%2==0 else (-1,-1,-1)
 return S.Matrix([[0,0,0,1],[0,0,b,0],[0,a,0,0],[e,0,0,0]])
def mono(M,j):
 return next((k,M[j,k]) for k in range(4) if M[j,k]!=0)
def out(w):
 p=list(mono(R(i),j) for i,j in enumerate(w))
 return W[tuple(k for k,v in p)]*S.prod(v for k,v in p)
assert all(S.cancel(out(w)+r*W[w])==0 for w in words)
for i in range(2):
 assert R(i)**2==R(i)[3,0]*n0
 assert R(i)*a0==n0*a0*R(i)
 assert D(i)*R(i+1)*D(i).inv()==n0*R(i)/D(i)[3,3]
 assert D(i)*a0==n0*a0*D(i)
for p in [0,1]:
 assert S.prod([a0**p*R(i)*D(i) for i in range(4)],start=S.eye(4))==r*S.eye(4)
 assert S.prod([a0**p*D(i) for i in range(4)],start=S.eye(4))==S.eye(4)
print("shift and both stabilizer generators",flush=True)
for j in [1,2,3]:
 col=[w for w in words if deg(w)==4+j]
 G=S.Matrix([[gau(i,r,s,w) for w in col] for i,r,s in product(range(4),repeat=3) if wt[r]-wt[s]==j])
 piv=G.rref()[1] if G.rows else []
 ids=[i for i in range(len(col)) if i not in piv]
 Z=W.copy()
 sy=S.symbols('z:'+str(len(ids)))
 for i,t in zip(ids,sy):Z[col[i]]=t
 eq=[S.expand(q) for i in [0,1] for n,q in enumerate(fail(Z,i)) if deg(pairs[O[n//10]]+pairs[O[n%10]])==j+4]
 A,b=S.linear_eq_to_matrix(eq,sy)
 ker=A.nullspace()
 M=S.Matrix.hstack(*ker)
 full=S.zeros(len(col),len(ker))
 for i,k in enumerate(ids):full[k,:]=M[i,:]
 def mat(S0):
  if piv:S0=S0-G.T*G[:,piv].T.inv()*S0[piv,:]
  sel=full.T.rref()[1]
  result=full[sel,:].inv()*S0[sel,:]
  assert all(S.cancel(v)==0 for v in full*result-S0)
  return result
 L=mat(S.Matrix.vstack(*(act(w)[1]*full[col.index(act(w)[0]),:] for w in col)))
 B1=mat(S.Matrix.vstack(*((-1)**w.count(2)*full[i,:] for i,w in enumerate(col))))
 assert L**2==S.eye(len(ker))
 print(j,L,B1,L**2,flush=True)
 assert len(ker)==[2,3,2][j-1]
 assert B1**2==S.eye(len(ker))
 assert L*B1==(-1)**j*B1*L
 assert (L.trace(),B1.trace(),(L*B1).trace())==[(0,0,0),(1,1,-1),(0,0,0)][j-1]
print("finite group characters")
a,b,c,d,e,t=S.symbols("a b c d e t")
I=a*e-4*b*d+3*c**2
J=a*c*e+2*b*c*d-a*d**2-e*b**2-c**3
x,y=S.symbols("x y")
F=a*x**4+4*b*x**3*y+6*c*x**2*y**2+4*d*x*y**3+e*y**4
new=S.Poly(F.subs(x,x+t*y),x,y)
ch=dict(zip([a,b,c,d,e],[new.nth(4-i,i)/S.binomial(4,i) for i in range(5)]))
assert all(S.expand(v.xreplace(ch)-v)==0 for v in [I,J])
pair={a:0,b:S.Rational(1,4),c:-(1+t)/6,d:t/4,e:0}
assert S.expand(I.xreplace(pair)-(t**2-t+1)/12)==0
assert S.expand(J.xreplace(pair)-(t+1)*(2*t-1)*(t-2)/432)==0
assert S.expand((t+3)**3-27*(t-1)**2-t*(t-9)**2)==0
print("binary quartic invariants")
PY
```
