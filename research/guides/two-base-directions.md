# 四二次式の同時零点が二つの窓

[主原稿](../../sections/finite_two_base_directions.tex)で使う有理式の検算。Python 3 と SymPy で以下を実行する。[唯一の共通方向](single-direction.md)と同じ語順で、初期項と自由座標、対称性が異なる。

基礎環は有理数上の一変数 Laurent 多項式環。初期切断、単位三角群の微分、各次数の線型系には単元小行列を取る。主列の決定後に同じ列を保つ行を取り、計六つの行列式を本文の値と照合する。全係数の分母を検査し、残した七係数が自由なまま全ての残差を展開する。従って特殊値での解の増加も見落とさない。巡回と交換の再消去は同じ単元に変数の反転と符号変更を施す。反対階数については二つの特殊値でさらに階数10の全 Schur 補を確認する。判定する窓では r の二乗が負の一の場合をあらかじめ除く。

```sh
python3 -P - <<'PY'
import sympy as S
from itertools import product
words=list(product(range(4),repeat=4))
pairs=list(product(range(4),repeat=2))
wt=[0,1,1,2]
def deg(w):return sum(wt[i] for i in w)
def cyc(w,i):return w[i:]+w[:i]
r=S.Symbol("r")
alpha=[S.Matrix([[0,1],[u,0]]) for u in (r,-1/r,r,-1/r)]
W={w:0 for w in words}
for i in range(4):
 U=r**(2*(i%2))
 for a,b in product([1,2],repeat=2):
  t=U*alpha[i+2 if i<2 else i-2][a-1,b-1]
  for w,f in [((3,0,a,b),-t),((3,a,0,b),t),((3,a,b,0),-t)]:
   W[cyc(w,-i)]=f
 W[cyc((3,0,3,0),-i)]=U
for w in product([1,2],repeat=4):
 a,b,c,d0=[x-1 for x in w]
 W[w]=alpha[0][a,b]*alpha[2][c,d0]+r**2*alpha[1][a,b]*alpha[3][c,d0]
def cut(W,i):
 return S.Matrix([[W[cyc(a+b,-i)] for b in pairs] for a in pairs])
B=[1,2,3,7,11,12]
O=[j for j in range(16) if j not in B]
def mk(M):
 A=M.extract(B,B);D=M.extract(O,O)
 L=M.extract(O,B);R=M.extract(B,O)
 return A,L,R,D
def unit(u):
 u=S.cancel(u)
 return u!=0 and not (u.as_coeff_exponent(r)[0].free_symbols)
def ident(M):
 A,L,R,D=mk(M)
 assert M.rank()==6 and unit(A.det())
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
def witness(M):
 cols=M.rref()[1]
 rows=M[:,cols].T.rref()[1]
 det=S.factor(M.extract(rows,cols).det(method="domain-ge"))
 assert unit(det)
 print(len(rows),det,flush=True)
 minors.append((len(rows),det))
 return list(cols)
minors=[]
W0=W.copy()
M=S.Matrix([[W0[(a,b,c,d)] for b,d in pairs] for a,c in pairs])
assert S.factor(M.det(method="domain-ge")-r**8*(r**2-1)**6*(r**2+1)**2)==0
assert all(M.subs(r,t).rank()==10 for t in [-1,1])
print("opposite 16 or 10")
variables=[]
slots=[]
for j in range(1,5):
 col=[w for w in words if deg(w)==j+4]
 G=S.Matrix([[gau(i,r,s,w) for w in col] for i,r,s in product(range(4),repeat=3) if wt[r]-wt[s]==j])
 piv=witness(G) if G.rows else []
 free=[w for o,w in enumerate(col) if o not in piv]
 sy=S.symbols('z:'+str(len(free)))
 W.update(dict(zip(free,sy)))
 eq=[S.expand(q) for i in [0,1] for n,q in enumerate(fail(W,i)) if deg(pairs[O[n//10]]+pairs[O[n%10]])==j+4]
 eq=[q for q in eq if q!=0 and q.free_symbols.intersection(sy)]
 A,b=S.linear_eq_to_matrix(eq,sy)
 if eq:witness(A)
 sol=S.linsolve((A,b),sy)
 assert sol
 assert len(piv)==[16,4,0,0][j-1]
 row=list(sol)[0] if eq else sy
 VV=[u for u,v in zip(sy,row) if u==v]
 subst=dict(zip(VV,S.symbols('p'+str(j)+'_:'+str(len(VV)))))
 variables.extend(subst.values())
 print(j,len(piv),len(VV),[(free[sy.index(k)],v) for k,v in subst.items()],flush=True)
 slots.extend(free[sy.index(k)] for k in VV)
 W.update({w:f.subs(subst) for w,f in zip(free,row)})
eq=[S.expand(q) for i in [0,1] for q in fail(W,i)]
assert minors==[(16,-4*r**21),(38,-4*r**3),(4,-r**6),(21,1/r),(6,-1/r**2),(1,1)]
assert all(q==0 for q in eq)
def rel(i):
 M=cut(W,i)
 F=M[:,B]*M.extract(B,B).inv()
 return F.applyfunc(S.factor)
assert slots==list(map(lambda s:tuple(map(int,s)),["3111","3222","3131","3232","3330","3331","3332"]))
assert [W[w] for w in slots]==variables
for t in W.values():
 assert S.sympify(t).free_symbols<=set(variables+[r])
 assert unit(S.denom(S.cancel(t)))
a,b,c,d,e,f,g=variables
s,x,y,h,t,u,v,k=S.symbols("s x y h t u v k")
L=S.kronecker_product(S.Matrix([s,x,y,h]),S.Matrix([t,u,v,k])).T*rel(0)
edge=[s*u-t*x-b*y*v/r+h*(d*v+g*k)/r,
      s*v-t*y-a*x*u+h*(c*u-e*(r+1)*v/r+f*k),
      s*k-x*v+y*u/r, h*u/r+k*x, -h*v/r+k*y,
      h*t-x*v-r*y*u+e*h*k]
assert all(S.expand(X-Y)==0 for X,Y in zip(L,edge))
print("first edge")
images=[[a/r,-b/r,-c,-d,e,-f/r,g/r],
        [-a,-b,c,d,e,-f,-g],
        [b/r,a/r,d,c,e,-g/r,-f/r]]


for k0 in range(1,4):
 if k0==3:
  phi=[0,2,1,3]
  P={w:S.cancel(W[tuple(phi[x] for x in w)]*S.prod((r if i%2==0 else -1/r) for i in range(4) if w[i]==3)/r**2) for w in words}
  q=1/r
 else:
  P={w:S.cancel(W[cyc(w,-k0)]/r**(2*(k0%2))) for w in words}
  q=r if k0==2 else -1/r
 def at(f):return S.sympify(f).subs(r,q)
 assert all(S.cancel(P[w]-at(W0[w]))==0 for w in words if deg(w)<=4)
 def gauge(i,j,t,w):
  return at(W0[w[:i]+(t,)+w[i+1:]]) if w[i]==j else 0
 for j in range(1,3):
  col=[w for w in words if deg(w)==j+4]
  U=[(i,x,y) for i,x,y in product(range(4),repeat=3) if wt[x]-wt[y]==j]
  G=S.Matrix([[gauge(i,x,y,w) for w in col] for i,x,y in U])
  piv=G.rref()[1]
  coeff=G[:,piv].T.inv()*S.Matrix([-P[col[o]] for o in piv])
  for (i,x,y),t in zip(U,coeff):
   if t:
    for w in words:
     if w[i]==x:P[w]=S.cancel(P[w]+t*P[w[:i]+(y,)+w[i+1:]])
  assert all(P[col[o]]==0 for o in piv)
 im=dict(zip(variables,[P[w] for w in slots]))
 assert all(S.cancel(t-v)==0 for t,v in zip(images[k0-1],im.values()))
 print(k0,q,"ok")
 assert all(S.cancel(at(f).xreplace(im)-P[w])==0 for w,f in W.items())

N=S.Matrix([[W[(i,j,k,l)] for j,l in pairs] for i,k in pairs])
for value in (1,-1):
 T=N.subs(r,value)
 cols=M.subs(r,value).rref()[1]
 rows=M.subs(r,value)[:,cols].T.rref()[1]
 A=T.extract(rows,cols)
 assert A.det()==M.subs(r,value).extract(rows,cols).det()!=0
 assert all(S.expand(t)==0 for t in T-T[:,cols]*A.inv()*T[rows,:])
print("both special opposite ranks 10")
PY
```
