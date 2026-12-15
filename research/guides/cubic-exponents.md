# 二方向型の指数と平面三次曲線

[主原稿](../../sections/finite_cubic_exponents.tex)に用いる係数比較。Python 3 と SymPy で以下を実行する。各行は初期項の母数、軌道と残差で使う小行列式、七変数の線型な座標変更の行列式を順に出す。

有理数上で t と z の両方が非零、片方が零の二通り、両方の非対角係数が零の場合を全て計算する。非零とした t と z および D 以外の因子を逆にしないことを小行列式、解と座標変更で確認する。独立な小行列の主列だけで一意性を得て、全式の分子の恒等的消滅で存在を検査する。射影閉包での局所交点数は本文で証明する。

最後に有理数体に虚数単位を加えた体上で十五例の全テンソルを特殊化する。両切断の階数を再確認し、第一辺の局所式を直接消去する。一次係数が単位行列である四式を反復し、次数12以下で全四式が消えることを確認する。残る二式の全単項式倍を次数12以下で並べ低次から簡約すると、非主列の次数別個数が局所Hilbert関数になる。次数12の値が零なので中山の補題により以降も零となる。これは実現例の別検算であり、全母数の排除は本文の証明による。

```sh
set -e
for chart in 0 1 2 3; do
python3 -P - "$chart" <<'PY'
import sympy as S
from itertools import product
words=list(product(range(4),repeat=4))
pairs=list(product(range(4),repeat=2))
wt=[0,1,1,2]
def deg(w):return sum(wt[i] for i in w)
def cyc(w,i):return w[i:]+w[:i]
import sys
Z,T=S.symbols('z t')
bb,cc,t=[(1,Z,T),(1,Z,0),(1,0,T),(0,0,1)][int(sys.argv[1])]
m=t
det0=m+bb*cc
def unit(q):
 for a in S.fraction(S.cancel(q)):
  for v,n in S.factor_list(a)[1]:
   assert any(S.cancel(v/u).is_number for u in [m,cc,det0] if u!=0)
 return q!=0
assert t+bb*cc!=0
z=[bb,cc,-bb,-cc]
alpha=[S.Matrix([[1,z[i]],[z[i-1],(-1)**i*t]]) for i in range(4)]
W={w:0 for w in words}
for i in range(4):
 U=1
 for a,b in product([1,2],repeat=2):
  t=U*alpha[i+2 if i<2 else i-2][a-1,b-1]
  for w,f in [((3,0,a,b),-t),((3,a,0,b),t),((3,a,b,0),-t)]:
   W[cyc(w,-i)]=f
 W[cyc((3,0,3,0),-i)]=U
for w in product([1,2],repeat=4):
 a,b,c,d0=[x-1 for x in w]
 W[w]=alpha[0][a,b]*alpha[2][c,d0]+alpha[1][a,b]*alpha[3][c,d0]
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
M=S.Matrix([[W[(a,b,c,d)] for b,d in pairs] for a,c in pairs])
W0=W.copy()
def wit(M):
 from sympy.polys.matrices import DomainMatrix as DM
 C=DM.from_Matrix(M).to_field()
 p=C.rref()[1]
 q=C.extract(range(M.rows),p).transpose().rref()[1]
 det=S.factor(M.extract(q,p).det(method="domain-ge"))
 assert unit(det)
 log.append((len(q),det))
 return list(p)
log=[]
slots=[]
variables=[]
for j in range(1,5):
 col=[w for w in words if deg(w)==j+4]
 G=S.Matrix([[gau(i,r,s,w) for w in col] for i,r,s in product(range(4),repeat=3) if wt[r]-wt[s]==j])
 piv=wit(G) if G.rows else []
 free=[w for o,w in enumerate(col) if o not in piv]
 sy=S.symbols('z:'+str(len(free)))
 W.update(dict(zip(free,sy)))
 eq=[S.cancel(q) for i in [0,1] for n,q in enumerate(fail(W,i)) if deg(pairs[O[n//10]]+pairs[O[n%10]])==j+4]
 eq=[q for q in eq if q!=0 and q.free_symbols.intersection(sy)]
 A,b=S.linear_eq_to_matrix(eq,sy)
 if eq:wit(A)
 sol=S.linsolve((A,b),sy)
 assert sol
 row=list(sol)[0] if eq else sy
 VV=[u for u,v in zip(sy,row) if u==v]
 subst=dict(zip(VV,S.symbols('p'+str(j)+'_:'+str(len(VV)))))
 variables.extend(subst.values())
 assert len(piv)==[16,4,0,0][j-1]
 slots.extend(free[sy.index(k)] for k in VV)
 W.update({w:S.factor(f.subs(subst)) for w,f in zip(free,row)})
eq=[S.cancel(q) for i in [0,1] for q in fail(W,i)]

assert all(q==0 for q in eq)
def rel(i):
 M=cut(W,i)
 F=M[:,B]*M.extract(B,B).inv()
 return F.applyfunc(S.factor)

assert [k for k,_ in log]==[16,38,4,21,6,1]
assert [W[w] for w in slots]==variables
basic=["3222","3230"] if cc!=0 else ["3130","3222"]
assert slots==[tuple(map(int,u)) for u in basic+["3231","3232","3330","3331","3332"]]
for f in W.values():
 assert S.sympify(f).free_symbols<=set(variables+[Z,T])
 assert unit(S.denom(S.cancel(f)))
a,b,c,d,e,f,g=variables
z=cc
D=det0
x,y,u,v,h,k,s,l=S.symbols("x y u v h k s l")
R=S.kronecker_product(S.Matrix([s,x,y,h]),S.Matrix([l,u,v,k])).T*rel(0)
if bb:
 if cc!=0:
  B1=b/z
  C=(a-b*m*(z-1))/D
 else:
  B1=-a
  C=b/m
 F=-(c+e*z)/D
 G=(c*m-d)/D
 K=(f*m-g)/D
 L=f-K
 E=e
 J=G+m*F+e*z
 N=C+B1*z**2
 P=K+L
 Q=L
else:
 B1=-a
 N=b
 F=-c
 E=e
 J=-d
 P=f
 Q=g
 C=N
xx=[B1,N,F,E,J,P,Q]
assert S.cancel(S.Matrix(xx).jacobian(variables).det())!=0
assert unit(S.Matrix(xx).jacobian(variables).det())
assert S.cancel(R[3]-k*x+h*u)==S.cancel(R[4]-k*y-h*v)==0
eq=[S.cancel(t.subs({h:1,k:1})) for t in R]
assert S.expand(eq[3]-x+u)==0 and S.expand(eq[4]-y-v)==0
eq=[S.cancel(t.subs({u:x,v:-y})) for t in eq]
assert S.diff(eq[2],s)==S.diff(eq[5],l)==1
eq=[S.cancel(t.subs({s:s-eq[2],l:l-eq[5]})) for t in eq]
U=2*x*y+F
H=D*y*U+E*(x+z*y)-B1*(x+z*y)**2+P
I=(z*y-x)*U+J*y-N*y**2+Q
assert S.cancel(eq[0]+bb*eq[1]-H)==S.cancel(eq[1]-I)==0
if m==0:
 assert S.cancel(R[0].subs({x:0,u:0,h:0,k:0})+C*y*v)==0
print("PASS",bb,cc,m,log,S.factor(S.Matrix(xx).jacobian(variables).det()))
def audit(values,env,a1,a2):
 from sympy import QQ_I as field
 from sympy.polys.matrices import DomainMatrix
 M=S.Matrix(xx).jacobian(variables).subs(env)
 pars=M.inv()*S.Matrix(values)
 tensor={w:S.sympify(q).subs(env).subs(dict(zip(variables,pars))) for w,q in W.items()}
 for i in [0,1]:assert cut(tensor,i).rank()==6
 M=cut(tensor,0)
 relations=M[:,B]*M.extract(B,B).inv()
 coeffs=[[(i,j,field.from_sympy(S.expand(relations[4*i+j,o]))) for i,j in pairs if relations[4*i+j,o]!=0] for o in range(6)]
 mon=[(i,n-i) for n in range(13) for i in range(n+1)]
 index={p:i for i,p in enumerate(mon)}
 def calc(terms):
  result={}
  for left,right,c in terms:
   for (i,j),v1 in left.items():
    for (a,b),v2 in right.items():
     if i+j+a+b<=12:
      p=(i+a,j+b)
      result[p]=result.get(p,field.zero)+c*v1*v2
  return {w:v for w,v in result.items() if v}
 one={(0,0):field.one}
 X={(1,0):field.one}
 Y={(0,1):field.one}
 U,V,H,K={},{},{},{}
 for n in range(14):
  left=[one,X,Y,H]
  right=[one,U,V,K]
  ev=[calc([(left[i],right[j],v) for i,j,v in terms]) for terms in coeffs]
  U,V,K,H=[calc([(A,one,field.one),(ev[j],one,-field.one)]) for A,j in zip([U,V,K,H],[0,1,2,5])]
 assert not any(ev[i] for i in [0,1,2,5])
 rows=[]
 for eqn in ev[3:5]:
  for m in mon:
   p=calc([(eqn,{m:field.one},field.one)])
   if p:rows.append({index[w]:c for w,c in p.items()})
 dm=DomainMatrix({i:row for i,row in enumerate(rows)},(len(rows),len(mon)),field)
 piv=dm.rref()[1]
 hf=[sum(j not in piv for j,m in enumerate(mon) if sum(m)==n) for n in range(13)]
 assert hf==[1,2,3,2]+[2]*(a1-3)+[1]*(a2+1-a1)+[0]*(11-a2),hf
 print("local",a1,a2,sum(hf),hf,flush=True)
if not bb or m==0:
 for q0,ax in ([(0,4)] if not bb else [(1,5),(S.I,6)]):
  for contact in (1,2,3,5,6,7):
   if 3+contact<ax:continue
   vals=[int(contact==1),1,int(contact in [5,7]),int(contact==2),0,int(contact==3),int(contact in [5,6])]
   audit(vals,{Z:q0},ax,3+contact)
PY
done
```
