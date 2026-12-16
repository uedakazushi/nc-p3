# 平方因子の接線と割線の成分判定

[接線と特殊化](../../sections/graded_sign_square_tangent.tex)、
[成分](../../sections/graded_sign_square_incidence.tex)の補助計算。
係数は有理数体上の多項式。最高を巡回代表から生成する。接線とその第一極限の六関係、
割線の逆捻り、両隣接切断の左核・右核による微分を検査する。
核の列は記号的に計算した後、多項式性と定数の単位小行列で全母数での独立性を保証する。
微分行列の零でない成分の二部グラフで行と列を分割する。
評価点は小行列の行と列の指定用であり、結論は行列式の多項式恒等式から得る。
円錐曲線上の階数上界には有理パラメーターの関数体を用いる。

~~~sh
python3 - <<'PY'
import sympy as s
p,q=s.symbols("p q")
def cyclic(words,values):
 W={}
 for l,v in zip(words.split(),values,strict=True):
  for j in range(4):
   assert l not in W or W[l]==v
   W[l]=s.sympify(v)
   v*=(-1 if l[0]<'2' else 1)
   l=l[1:]+l[0]
 return W
S=cyclic('0001 0023 0032 0122 0133 2223 2333 0203 0212 0221 0313 0331 1213',
         [1,q-p,q-p,1,1,q-p,q-p,p*q-1,p,1,q,1,1])
T=cyclic('0001 0022 0123 0132 2223 0203 0212 0213 0231 0312 0321 1213',
         [1,-2,1,1,-2,1-p*p,1,p,1,p,1,1])
R1=cyclic("0001 0023 0032 0122 2223 0203 0212 0221 0313 1213",[1,1,1,1,1,p,p,1,1,1])
def cut(W):
 return s.Matrix(16,16,lambda i,j:W.get(''.join(map(str,[i//4,i%4,j//4,j%4])),0))
for b in (0,1):
 W={l:v for l,v in T.items() if b or l.count("2")==l.count("3")}
 def r(l):return s.eye(16)[:,int(l,4)]
 F=s.Matrix.hstack(r('10')-r('01')+2*b*r('22'),r('32')+r('23')+r('00'),
    r('20')+p*r('02')+r('12'),r('21')+(p*p-1)*r('02')+p*r('12'),
    r('30')+b*r('02')+p*r('03')-r('13'),
    r('31')-b*(2*p*r('02')+r('12'))+(1-p*p)*r('03')+p*r('13'))
 M=cut(W)
 assert F.row_join(M).rank()==6
 assert M.extract([0,1,8,9,12,13],[0,1,8,9,12,13]).det() in (1,-1)
C={l:v*(-1)**sum((int(i)//2)*(int(j)%2) for k,i in enumerate(l) for j in l[k+1:]) for l,v in S.items()}
for l,v in C.items():
 assert v==C.get(l[2]+l[1]+l[0]+l[3],0)==C.get(l[0]+l[3]+l[2]+l[1],0)
for h,n in enumerate([1,1,2,2]):
 B=[4*i+(i^h) for i in range(4)]
 assert cut(S)[B,:].rank()==n
def kernel(M):
 B=s.Matrix.hstack(*M.nullspace())
 assert B.shape==(16,10) and (M*B).applyfunc(s.expand)==s.zeros(16,10)
 assert all(s.denom(x)==1 for x in B)
 assert all(list(r) in B.tolist() for r in s.eye(10).tolist())
 return B
def blocks(W):
 V=cut(W)
 def con(M):return s.kronecker_product(kernel(M.T),kernel(M)).T
 perm=[(i%64)*4+i//64 for i in range(256)]
 R=V.reshape(256,1)[[perm.index(i) for i in range(256)],:].reshape(16,16)
 A=con(V).col_join(con(R)[:,perm])
 cs=[]
 for i,j in A.todok():
  c={i,200+j}
  for b in cs[:]:
   if b&c:cs.remove(b);c.update(b)
  cs.append(c)
 for c in cs:
  if W is S and sum(i<200 for i in c)==48:
   assert len(c)==112
   assert all(sum(((i-200)//4**j)%4//2 for j in range(4))%2==1 for i in c if i>=200)
  yield A.extract(sorted(i for i in c if i<200),sorted(i-200 for i in c if i>=200))
def minor(M,at,n,allowed):
 B=M.subs(at)
 I=B.T.rref()[1]
 J=B[list(I),:].rref()[1]
 assert len(I)==len(J)==n
 D=M.extract(I,J).to_DM()
 v=D.domain.to_sympy(D.det())
 assert v!=0
 for f in allowed:
  while True:
   u,h=s.div(v,f,p,q,domain=s.QQ)
   if h!=0:break
   v=u
 assert not v.free_symbols
for W in [R1,T,S]:
 total=0
 for M in blocks(W):
  if M.rows==2:
   assert M.cols==1 and any(v in [1,-1] for v in M)
   total+=1
   continue
  if W is R1:
   n={(48,62):46,(48,64):48,(52,64):47}[M.shape]
   minor(M,{p:2},n,[])
  elif W is T:
   n={96:96,100:93}[M.rows]
   minor(M,{p:2},n,[p,p-1,p+1,2*p*p-1])
   for a in [0,1,-1]:assert M.subs(p,a).rank()==n
  else:
   n={48:48,52:47,50:47}[M.rows]
   minor(M,{p:2,q:3},n,[p,q,p-q,p-1,p+1,q-1,q+1,p*p+q*q-1,p*p-p*q+2*q*q-2])
   minor(M.subs(p,0),{q:2},n,[q,q-1,q+1])
   minor(M.subs(p,1),{q:2},n,[q,q-1,q+1,2*q+1])
   for a in [-1,-s.Rational(1,2)]:assert M.subs({p:1,q:a}).rank()==n
   if M.rows==48:
    R=M.subs({p:(1-q*q)/(1+q*q),q:2*q/(1+q*q)},simultaneous=True)
    assert ((1+q*q)**4*R).applyfunc(s.cancel).to_DM().rank()==44
  total+=n
 assert total==191
print("Square pencil Schur ranks verified")
PY
~~~
