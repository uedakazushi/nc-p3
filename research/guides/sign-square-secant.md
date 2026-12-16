# 平方因子の可逆割線

[原稿](../../sections/graded_sign_square_secant.tex)の証明に使う係数体は有理数体、
最後の交換だけ i を加える。最高の巡回代表、関係行列、以下の順の小行列を使う。

* 0～3 は左評価の三次小行列式の係数。色ごとに五行。例外四点は色零で全列を検査する。
* 12～15 は関係と一文字の二順の積を集めた行列、16～19 は三次交叉と一文字の同様の行列。
  零列は多項式として判定し、残る列の順序は維持する。
* cert は選んだ小行列の行と列の零始まりの添字。上界は本文のテンソルの存在で保証するため、
  下界に使う小行列の共通零点だけを調べればよい。p−q の逆元を t として加えたイデアルで検証する。
* 全十五個の四次小行列の二式による剰余、四共変量、四十語の整数格子、後二文字の交換を検証する。

~~~sh
python3 - <<'PY'
import sympy as s
from itertools import product,combinations
from sympy.matrices.normalforms import smith_normal_form
p,q,t=s.symbols("p q t")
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
W={}
for l,v in zip('0001 0023 0032 0122 0133 2223 2333 0203 0212 0221 0313 0331 1213'.split(),
               [1,q-p,q-p,1,1,q-p,q-p,p*q-1,p,1,q,1,1],strict=True):
 for j in range(4):
  W[l]=s.sympify(v)
  v*=(-1 if l[0]<'2' else 1)
  l=l[1:]+l[0]
L=[''.join(v) for v in product('0123',repeat=2)]
def rel():
 def r(l):return s.eye(16)[:,int(l,4)]
 return s.Matrix.hstack(r('01')-r('10')+(q-p)*(r('23')+r('32')),r('00')+r('22')+r('33'),r('20')+p*r('02')-r('13'),r('30')+q*r('03')+r('12'),r('21')-r('03')-q*r('30'),r('31')+r('02')+p*r('20'))
G=rel()
K=s.Matrix([[W.get(i+j,0) for j in L] for i in L])
assert G.row_join(K).rank()==6
def mats():
 H=s.Matrix([[W.get(l+k,0) for k in '0123'] for l in [''.join(r) for r in product('0123',repeat=3)]])
 x,y,z,w=s.symbols('x y z w')
 R=s.Matrix([(s.Matrix([[x,y,z,w]])*v.reshape(4,4)).tolist()[0] for v in G.columnspace()])
 F=[s.Poly(s.expand(R.extract(I,J).det()),x,y,z,w) for I in combinations(range(6),3) for J in combinations(range(4),3)]
 L=[m for m in product(range(4),repeat=4) if sum(m)==3]
 A=s.Matrix([[v.coeff_monomial(l) for v in F] for l in L])
 for j in range(4):
  I=[k for k,l in enumerate(L) if (l[1]+l[3])%2+2*((l[2]+l[3])%2)==j]
  M=A[I,:];yield j,M[:,[i for i in range(M.cols) if any(M[:,i])]],5
 for n,Q in [(3,G),(4,H)]:
  A=s.kronecker_product(Q,s.eye(4)).row_join(s.kronecker_product(s.eye(4),Q))
  for j in range(4):
   I=[k for k,l in enumerate(product(range(4),repeat=n)) if sum(u%2 for u in l)%2+2*(sum(u//2 for u in l)%2)==j]
   M=A[I,:];yield j+4*n,M[:,[i for i in range(M.cols) if any(M[:,i])]],11 if n==3 else (7 if j==1 else 8)
J=[0,1,2,3,6,7]
assert s.factor(K.extract(J,J).det())==-1
cert={
0 : [([0, 1, 2, 3, 4], [0, 1, 2, 10, 14]), ([0, 1, 2, 3, 4], [1, 6, 7, 15, 18]), ([0, 1, 2, 3, 4], [0, 4, 9, 11, 13])] ,
1 : [([0, 1, 2, 3, 4], [1, 4, 9, 14, 16]), ([0, 1, 2, 3, 4], [4, 9, 10, 11, 16]), ([0, 1, 2, 3, 4], [0, 3, 4, 8, 12])] ,
2 : [([0, 1, 2, 3, 4], [3, 5, 11, 15, 18]), ([0, 1, 2, 3, 4], [0, 6, 13, 14, 16]), ([0, 1, 2, 3, 4], [9, 12, 16, 17, 18])] ,
3 : [([0, 1, 2, 3, 4], [0, 3, 6, 7, 8]), ([0, 1, 2, 3, 4], [1, 5, 6, 12, 18])] ,
12 : [([2, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14], [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11])] ,
13 : [([1, 3, 6, 8, 9, 10, 11, 12, 13, 14, 15], [0, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11]), ([0, 2, 3, 6, 7, 8, 10, 12, 13, 14, 15], [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11]), ([0, 1, 3, 4, 7, 8, 11, 12, 13, 14, 15], [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11])] ,
14 : [([0, 1, 4, 5, 6, 7, 9, 10, 13, 14, 15], [0, 1, 2, 3, 4, 6, 7, 8, 9, 10, 11])] ,
15 : [([1, 2, 3, 4, 5, 8, 9, 10, 12, 13, 14], [0, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11]), ([0, 1, 2, 3, 4, 5, 6, 11, 12, 13, 15], [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11]), ([1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 15], [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11])] ,
16 : [([3, 13, 25, 40, 44, 50, 55, 62], [0, 1, 2, 3, 4, 5, 6, 7]), ([0, 7, 27, 29, 39, 56, 57, 60], [0, 1, 2, 3, 4, 5, 6, 7])] ,
17 : [([3, 4, 18, 33, 48, 54, 62], [1, 2, 3, 4, 5, 6, 7])] ,
18 : [([1, 8, 10, 13, 25, 33, 41, 56], [0, 1, 2, 3, 4, 5, 6, 7]), ([4, 7, 24, 38, 42, 46, 51, 62], [0, 1, 2, 3, 4, 5, 6, 7]), ([10, 14, 31, 34, 40, 47, 49, 58], [0, 1, 2, 3, 4, 5, 6, 7])] ,
19 : [([1, 7, 9, 15, 22, 26, 35, 57], [0, 1, 2, 3, 4, 5, 6, 7]), ([0, 12, 13, 17, 32, 46, 48, 50], [0, 1, 2, 3, 4, 5, 6, 7])] ,
}
def gb(*eq):
 return s.groebner([*eq,t*(p-q)-1],t,p,q,domain=s.QQ,order='grevlex')
for j,M,r in mats():
 assert all(len(I)==len(H)==r for I,H in cert[j])
 U=gb(*(M.extract(I,H).det(method='domain-ge') for I,H in cert[j]))
 assert U.contains(p*q) and U.contains(p*p+q*q-1)
 if j>=12: assert list(U)==[1]
 if j==0:
  for h in (-1,1):
   for b,c in [(0,h),(h,0)]:assert M.subs({p:b,q:c}).rank()==4
x,y,z,w=s.symbols('x y z w')
R=s.Matrix([(s.Matrix([[x,y,z,w]])*v.reshape(4,4)).tolist()[0] for v in G.columnspace()])
for I in combinations(range(6),4):
 F=s.expand(R[list(I),:].det())
 F=s.rem(F,x*x-p*z*z-q*w*w,x)
 assert s.rem(F,y*y-q*(1-p**2)*z*z-p*(1-q**2)*w*w,y)==0
print('All finite tests verified')
def vals(M):
 assert all(s.expand(sum(M[4*j+m,4*k+m] for m in range(4)))==0 for j,k in product(range(4),repeat=2) if j!=k)
 return [s.expand(sum(M[4*j+m,4*j+m] for m in range(4))) for j in range(4)]
M=fast(W,pro(W))
X={i+k+j+l:v for (i,j,k,l),v in W.items()}
T=fast(X,pro(X))
A=(M*M).applyfunc(s.expand)
B=(T*T).applyfunc(s.expand)
V=[vals(U) for U in (A,B,A*M,B*T)]
for i,j in combinations(range(4),2):
 gap=[s.cancel((v[i]-v[j])/((p-q)*(p+q) if i==2 else p-q)) for v in V]
 assert all(u.is_polynomial(p,q) for u in gap)
 assert list(gb(*gap))==[1]
def row(l):return [int(l[j]==k) for j in range(4) for k in '123']+[-1]
L=[l for l,v in W.items() if not v.free_symbols or s.factor(v/(p-q)) in [1,-1]]
assert len(L)==40
assert list(map(abs,smith_normal_form(s.Matrix([row(l) for l in L]),domain=s.ZZ).diagonal()))==[1]*11+[2,2]
for l,v in W.items():
 m=''.join('0132'[int(c)] for c in l)
 ratio=s.prod((s.I*(-1)**j if c>='2' else 1) for j,c in enumerate(l))
 assert s.expand(v*ratio-W[m].subs({p:-q,q:-p},simultaneous=True))==0
print('Covariants and monomial tests verified')
PY
~~~
