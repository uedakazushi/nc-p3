# 唯一の共通方向がある窓の有理係数検算

[主原稿](../../sections/finite_single_direction.tex) の二切断、旗を保つ基底変更と巡回を検算する。Python 3 と SymPy を使い、リポジトリの根で次のブロックを実行する。順に接次元75、消去16と4・自由変数2と3と2、辺の六式、周期1の三条件、三角作用が出る。

係数は全て有理数で、自由変数を含む恒等式は展開して確認する。未知数に関係しない式も最終段階で全て検査する。切断の逆は三乗零を使い、各次数の線型系の係数行列は定数である。巡回後の再消去の逆も定数行列であり、開条件を追加しない。最後の規格化だけが第一母数の非消滅を使う。全次数正則性と長さは原稿の議論を参照。

```sh
python3 -P - <<'PY'
import sympy as S
from itertools import product
words=list(product(range(4),repeat=4))
pairs=list(product(range(4),repeat=2))
wt=[0,1,1,2]
def deg(w):return sum(wt[i] for i in w)
def cyc(w,i):return w[i:]+w[:i]
alpha=[S.Matrix([[(-1)**i,1],[1,0]]) for i in range(4)]
W={w:0 for w in words}
for i in range(4):
 U=(-1)**i
 for a,b in product([1,2],repeat=2):
  t=U*alpha[i][a-1,b-1]
  for w,f in [((3,0,a,b),-t),((3,a,0,b),t),((3,a,b,0),-t)]:
   W[cyc(w,-i)]=f
 W[cyc((3,0,3,0),-i)]=U
for w in product([1,2],repeat=4):
 W[w]=2 if sum(w)==5 else 0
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
W0=W.copy()
def tangent(i,Z):
 M=cut(W0,i)
 A,L,R,D=mk(M)
 N,T,Y,B1=mk(cut(Z,i))
 return list(B1-T*AI[i]*R-L*AI[i]*Y+L*AI[i]*N*AI[i]*R)
z=S.symbols('z:256')
Z=dict(zip(words,z))
A,_=S.linear_eq_to_matrix(tangent(0,Z)+tangent(1,Z),z)
assert A.rank()==181
print("tangent 75")
variables=[]
slots=[]
for j in range(1,5):
 col=[w for w in words if deg(w)==j+4]
 G=S.Matrix([[gau(i,r,s,w) for w in col] for i,r,s in product(range(4),repeat=3) if wt[r]-wt[s]==j])
 piv=G.rref()[1] if G.rows else []
 free=[w for o,w in enumerate(col) if o not in piv]
 sy=S.symbols('z:'+str(len(free)))
 W.update(dict(zip(free,sy)))
 eq=[S.expand(q) for i in [0,1] for n,q in enumerate(fail(W,i)) if deg(pairs[O[n//10]]+pairs[O[n%10]])==j+4]
 eq=[q for q in eq if q!=0 and q.free_symbols.intersection(sy)]
 A,b=S.linear_eq_to_matrix(eq,sy)
 sol=S.linsolve((A,b),sy)
 assert sol
 row=list(sol)[0] if eq else sy
 VV=[u for u,v in zip(sy,row) if u==v]
 subst=dict(zip(VV,S.symbols('p'+str(j)+'_:'+str(len(VV)))))
 variables.extend(subst.values())
 assert (len(piv),len(VV))==[(16,2),(4,3),(0,2),(0,0)][j-1]
 slots.extend(free[sy.index(k)] for k in VV)
 W.update({w:f.subs(subst) for w,f in zip(free,row)})
eq=[S.expand(q) for i in [0,1] for q in fail(W,i)]
assert slots==[(3,2,2,2),(3,2,3,0),(3,2,3,1),(3,2,3,2),(3,3,3,0),(3,3,3,1),(3,3,3,2)]
assert [W[w] for w in slots]==variables
assert all(S.sympify(f).free_symbols<=set(variables) for f in W.values())
print("gauge 16 4 / parameters 2 3 2")
assert all(q==0 for q in eq)
def rel(i):
 M=cut(W,i)
 F=M[:,B]*M.extract(B,B).inv()
 return F.applyfunc(S.factor)
s,x,y,h,t,u,v,k=S.symbols("s x y h t u v k")
a,b,c,d,e,f,g=variables
L=S.kronecker_product(S.Matrix([s,x,y,h]),S.Matrix([t,u,v,k])).T*rel(0)
T=(2*a+b)*y*u+a*y*v
edge=[s*u-t*x+T+h*((c+e)*u+d*v+g*k),
      s*v-t*y+T+h*((3*c-4*d+3*e)*u+(c-d+e)*v+(f-g)*k),
      s*k+x*u-x*v-y*u, h*u+k*x, h*(2*u+v)+k*y,
      h*t-x*u-x*v-y*u+b*h*(u+v)+e*h*k]
assert all(S.expand(X-Y)==0 for X,Y in zip(L,edge))
print("edge 6")
W0={w:f if deg(w)==4 else 0 for w,f in W.items()}
P={w:-W[cyc(w,-1)]*(-1)**sum(a>=2 for a in w) for w in words}
assert all(P[w]==W0[w] for w in words if deg(w)<=4)
for j in range(1,3):
 col=[w for w in words if deg(w)==j+4]
 U=[(i,r,s) for i,r,s in product(range(4),repeat=3) if wt[r]-wt[s]==j]
 G=S.Matrix([[gau(i,r,s,w) for w in col] for i,r,s in U])
 piv=G.rref()[1]
 assert len(piv)==len(U)
 coeff=G[:,piv].T.inv()*S.Matrix([-P[col[o]] for o in piv])
 for (i,r,s),t in zip(U,coeff):
  if t:
   for w in words:
    if w[i]==r:P[w]=S.expand(P[w]+t*P[w[:i]+(s,)+w[i+1:]])
 assert all(P[col[o]]==0 for o in piv)
im=dict(zip(variables,[P[w] for w in slots]))
assert all(S.expand(S.sympify(f).xreplace(im)-P[w])==0 for w,f in W.items())
assert S.expand(im[a]+a)==0
assert all(S.expand(im[z].xreplace(im)-z)==0 for z in variables)
n={z:S.expand(im[z].subs(a,1)*(-1)**deg1)
   for z,deg1 in zip(variables,[1,1,2,2,2,3,3])}
assert n[b]==-2-b and n[d].subs(b,-1)==d
assert S.expand(n[c].subs(b,-1)+c-2*d)==0
assert S.expand(n[e].subs({b:-1,c:d})-e)==0
assert S.expand(n[f].subs({b:-1,c:d})+f-2*g)==0
assert S.expand(n[g].subs({b:-1,c:d})-g)==0
print("rotation involution / period one 3")
for j,w in enumerate([b,d,c,e,g,f]):
 sign=[-1,1,-1,1,1,-1][j]
 assert S.expand(n[w].xreplace(n)-w)==0
 assert S.expand(n[w]-sign*w).free_symbols<=set([b,d,c,e,g,f][:j])
print("triangular action")
PY
```
