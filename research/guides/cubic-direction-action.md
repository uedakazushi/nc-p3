# 非同時零方向がある二方向型の作用

[主原稿](../../sections/finite_cubic_direction_action.tex)と[平面三次曲線の検算](cubic-exponents.md)を参照。Python 3 と SymPy を使う。二切断の線型化を重みごとに行い、単位三角群の軌道方向を除いた七次元空間上で巡回と基底変更を比較する。有限群表現の型が一定であることは主原稿と先行する四表示の定階数による。特殊化の可否を数点だけで推定する操作はない。

番号0は非対角係数がともに零、1と2は一移動が可能な二つの母数曲線、3と4は交換が可能な二つの母数曲線である。各曲線から取る一点では、前者で t を零、後者で交換行列の平方根を2とする。係数体は有理数体または虚数単位を加えた体である。番号5は反対切断の小行列式を二変数有理関数体で検算する。小行列式の商が非零定数になることを確認する。

```sh
set -e
for i in 0 1 2 3 4 5; do
python3 -P - "$i" <<'PY'
import sympy as S
from itertools import product
words=list(product(range(4),repeat=4))
pairs=list(product(range(4),repeat=2))
wt=[0,1,1,2]
def deg(w):return sum(wt[i] for i in w)
def cyc(w,i):return w[i:]+w[:i]
import sys
idx=int(sys.argv[1])
delta,base,wt2=[(0,0,1),(1,S.I,0),(1,-S.I,0),(1,1,-4),(1,-1,4),(1,S.Symbol("z"),S.Symbol("t"))][idx]
bb,cc,t=map(S.sympify,[delta,base,wt2])
m=t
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

def action(w,p):
 if p=='S':
  return w,(-1)**w.count(2)
 if p=='J':
  z=S.Integer(1) if not bb else S.sqrt(-m/cc)
  phi=[0,2,1,3]
  return tuple(phi[n] for n in w),S.prod([1,1/z,z,(-1)**i*m/z**2][n] for i,n in enumerate(w))
 if p=='K':
  return cyc(w,-2),(-1)**w.count(2)
 if p=='L':
  z=1/cc if bb else S.I
  return cyc(w,-1),z**w.count(2)
ops=['K']
if not bb:ops+=['L','S','J']
elif cc**2==-1:ops.append('L')
elif cc**2==1 and m!=0:ops.append('J')
for p in ops:
 assert all(S.expand(W[w]-v*W[ws])==0 for w in words for ws,v in [action(w,p)])
if idx==5:
 z0,t0=cc,m
 OPP=S.Matrix([[W[(p,q,r,s)] for q,s in pairs] for p,r in pairs])
 for j in [1,2,3]:
  I=[i for i,w in enumerate(pairs) if deg(w)==j]
  II=[i for i,w in enumerate(pairs) if deg(w)==4-j]
  A=OPP.extract(I,II)
  if j!=2:assert S.factor(A.det()+(1-z0**2)**2)==0
  for k in [-1,1]:
   Q=A.subs(z0,k)
   cols=Q.rref()[1]
   rows=Q[:,cols].T.rref()[1]
   p=2 if j==2 else 1
   assert len(cols)==2*p
   c0=S.cancel(Q.extract(rows,cols).det()/(t0+k)**p)
   assert c0.is_number and c0!=0
 print("opposite minors")
 sys.exit()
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
 rep={}
 for p in ops:
  L=mat(S.Matrix.vstack(*(coef*full[col.index(src),:] for w in col for src,coef in [action(w,p)])))
  rep[p]=L.applyfunc(S.simplify)
 n=[2,3,2][j-1]
 assert len(ker)==n
 K=rep['K']
 assert (K**2-S.eye(n)).applyfunc(S.simplify).is_zero_matrix
 assert S.simplify(K.trace())==[0,1,0][j-1]
 if idx==0:
  assert K==rep['S']
  U=S.Matrix([[0,1],[1,0]])
  assert rep['J']==[U,S.diag(1,U),-U][j-1]
  assert rep['L']==[S.diag(-1,-S.I),S.diag(S.I,1,-1),S.diag(-1,S.I)][j-1]
 elif idx in [1,2]:
  assert rep['L']==[S.diag(cc,-1),S.diag(-cc,1,-1),S.diag(-1,-cc)][j-1]
  assert rep['L']**2==K
 else:
  J=rep['J']
  assert J**2==S.eye(n) and J*K==(-1)**j*K*J
  assert (J.trace(),(J*K).trace())==[(0,0),(1,-1),(0,0)][j-1]
 print("PASS",idx,j,ops,flush=True)
if idx==0:
 L=S.diag(1,1,S.I,1)
 E=S.diag(1,1,-1,1)
 def flip(i):return S.diag(1,S.Matrix([[0,1],[1,0]]),(-1)**i)
 for e,d in product([0,1],repeat=2):
  assert S.prod([E**e*flip(i)**d*L for i in range(4)],start=S.eye(4))==S.diag(1,(-1)**d,(-1)**d,1)

PY
done
```

## 全入力認識への代入

次のブロックはこの版の四つの検算用表示をそのまま使う。リポジトリの根から実行する。閉軌道一例、共通一方向の両周期、同時零二方向の三つの値、二方向の二つの底で各五例、合計十六個の有理数テンソルを作り、既存の判定器で点グラフと全成分所属を独立に照合する。期待される出力は長さ20の MATCH が十六行である。これは全母数での証明とは別の整合性検査である。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from pathlib import Path
from itertools import product
import sympy as S
from finite_rank_recognition import recognize
def chart(name,stop):
 data=Path('research/guides/'+name+'.md').read_text().split("<<'PY'\n")[1].split('\nPY\n')[0].split(stop)[0]
 ctx={}
 exec(data,ctx)
 return ctx
def test(c,env,title,want):
 q=[S.sympify(c['W'][w]).subs(env) for w in product(range(4),repeat=4)]
 w=S.Matrix(16,16,q)
 prof=recognize(w,profile=True)
 result=recognize(w)
 assert result==want and prof==dict(dimension=0,length=20),(title,result,prof)
 print('MATCH',title,result,prof,flush=True)
def seven(c,V,params={}):
 return dict(zip(c['variables'],V))|params
c=chart('coprime-cubics','def cut')
test(c,{c['u']:2},'closed',['B'])
c=chart('single-direction','def rel')
for i,V in enumerate([[1,-1,1,1,3,2,2],[1,2,3,4,5,6,7]]):
 test(c,seven(c,V),'single '+str(i),['B'])
c=chart('two-base-directions','def rel')
for j in [1,-1,2]:
 test(c,seven(c,[1,1,3,4,5,6,7],{c['r']:j}),'base '+str(j),['W'])
import sys
for i in [3,1]:
 sys.argv[1:]=[str(i)]
 c=chart('cubic-exponents','def audit')
 M=S.Matrix(c['xx']).jacobian(c['variables']).subs(c['Z'],1)
 for contact in [2,3,5,6,7]:
  y=M.inv()*S.Matrix([0,1,int(contact in [5,7]),int(contact==2),0,int(contact==3),int(contact in [5,6])])
  test(c,seven(c,y,{c['Z']:1}),'infinity '+str((i,contact)),['B','W'] if i==3 else ['W'])
PY
```
