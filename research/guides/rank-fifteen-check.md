# 反対階数15の表示と全付値域の検証

[六根と相対窓](../../sections/rank_fifteen_signed_lines.tex)の依存を、
[通常点の全点定理](../../sections/rank_fifteen_all_ordinary.tex)の短い節参照から独立に確認する。
以下の節名は `sections/rank_fifteen_` に続くファイル名である。
表示変換の群は192元であり、窓の全自己同型群の計算ではない。

## 反対合と二コサイクル

[反対合の定理](../../sections/rank_fifteen_signed_lines.tex)で使う行列の恒等式を
$\mathbb Z[i,1/2]$ 上の線型式として比較する。反転する二位置と、各行列に対応する
行・列の順序は $(0,1),(2,3)$ である。二コサイクルでは分岐点の零係数を割らず、
正規化前のWalsh和で文字和が零の64語を走査し、恒等的に零の28語も両側で確認する。
正規化した35以下の台を別計算で補う必要はない。
この検査は行列と係数の比較であり、反対合の必要性と通常化は同定理の証明を使う。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product
import sympy as s
from verify_rank_fifteen_parameter_orbits import pattern
I=s.I
U=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,-1,0],[0,0,0,1]])
V=s.Matrix([[0,I,0,0],[-I,0,0,0],[0,0,1,0],[0,0,0,1]])
assert U==U.T and U**2==V**2==s.eye(4)
def pauli(h,z):
 return s.Matrix(4,4,lambda a,b:int((a^b)==h)*(-1)**int(b&z).bit_count())
beta=(0,3,2,1)
a,b,L,M,A,B,C,D=s.symbols('a b L M A B C D')
def T(*data,trans=False):
 t=s.zeros(16)
 for r,g in enumerate(pattern(*data)):
  h,z=r%4,r//4
  P=pauli(h,z)
  t+=g*s.kronecker_product(P.T if trans else P,pauli(h,beta[z]))
 return t
z=(a,-a/2,L,M,A,B,I*A,-I*B)
J=s.kronecker_product(U,V)
assert (J*T(*z,trans=True)*J-T(*z)).applyfunc(s.expand)==s.zeros(16)
R=T(a,b,L,M,A,B,C,-C)
for i,j,k,t in product(range(4),repeat=4):
 assert R[4*i+j,4*k+t]==R[4*t+k,4*j+i]
def walsh(a,b,L,M,A,B,C,D):
 gamma=pattern(a,b,L,M,A,B,C,D)
 for w in product(range(4),repeat=4):
  i,j,k,t=w
  h=i^k
  if h!=j^t: continue
  f=sum((-1)**(((i^j)&1)*r+(u>>1)*(k>>1)+(beta[u]>>1)*(t>>1))*gamma[(h&2)+r+4*u] for r,u in product(range(2),range(h&1,4,2)))
  if f.expand():yield w,f.expand()
orig=dict(walsh(a,b,L,M,A,B,C,D))
swap=dict(walsh(a,b,M,L,A,B,C,D))
assert len(orig)==36 and orig.keys()==swap.keys()
def e(g,h):return (g&1)*((h^(h>>1))&1)
def local(p,g):return g in ((1,3),(3,),(),(1,))[p%4]
def sign(p,w):
 return (-1)**(sum(local(p+j,g) for j,g in enumerate(w))+sum(e(g,h) for j,g in enumerate(w) for h in w[j+1:]))
for w in orig:
 for p in range(4):
  v=w[p:]+w[:p]
  assert orig[w]*sign(p,v)==swap[w]
for g,h,k in product(range(4),repeat=3):
 assert (e(g,h)+e(g^h,k)-e(h,k)-e(g,h^k))%2==0
print('PASS 256 + 256 entries, 4 x 36 terms, 64 triples')
PY
```

## 二つの周期1点の全ファイバー

[全通常表示の定理](../../sections/rank_fifteen_graded_fibers.tex)の符号と全変換を
リポジトリ直下から照合する。Python の assert を有効にし、[再現環境](reproduction.md)を使う。
四つのビットの順序は 1,2,4,8 である。Pauli基底での内部共役を
（像の番号、虚数単位の指数）の対の列として表現する。
係数比較と行列復元は標数零で行う。97 は二積の階数下界と跡の非消滅にのみ使う。
二積の閉包計算での int64 行列は各乗算の前に 0 から 96 までの代表を取り、
一成分の和も高々 16 × 96² である。消去の積も 96² 以下である。

出力の各行は置換の四つの像と指標番号、軌道長、一移動の位数、
中心化群の位数、移動を逆元に送る射影反転数、その中の対合数、
中山の固有値と重複度、射影反対合の各軌道長と固有重複度、中心化群内の位数列である。
第一点の代表は (9,7,5,8) に指標 0,8、第二点は (9,6,4,8) に 0,1,8 と
(9,7,12,8) に 0,4,8 となる。位数8の中心化群は位数2の元が五つの二面体群である。
最終的な反対合の類数は射影軌道数の二倍となる。
各移動の最高テンソルの巡回式に加え、全ての射影反対合で語反転後の比例も検査する。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product
from collections import Counter
from verify_rank_fifteen_parameter_orbits import signed_actions,pattern
def dot(a,b):return (a&b).bit_count()%2
def loc(j,m):
 z=(0,3,2,1)[j>>2] if m else j>>2
 return j%4+4*z
def pair(j,k):return dot(j>>2,k%4)
def lift(f,e):
 tup=[]
 for m in range(2):
  im={loc(f[x],m):loc(x,m) for x in range(16)}
  c={0:0}
  for a in (1,2,4,8):
   c[a]=pair(a,a)^pair(im[a],im[a])
   for x in range(a):
    c[a+x]=(c[a]+c[x]+2*(pair(im[a],im[x])-pair(a,x)))%4
  tup.append([(im[x],c[x]) for x in range(16)])
 def diff(x):return (e[x]-sum(tup[m][loc(f[x],m)][1] for m in range(2)))%4
 for x in range(16):
  i=f[x]
  t,c=tup[0][i]
  tup[0][i]=(t,(c+diff(x))%4)
 for d in range(16):
  A,B=tuple(tuple((t,(c+2*dot(d,loc(i,m)))%4) for i,(t,c) in enumerate(v)) for m,v in enumerate(tup))
  for v in (A,B):
   for x,y in product(range(16),repeat=2):
    a,b=v[x];c,l=v[y]
    assert v[x^y]==(a^c,(b+l+2*(pair(a,c)-pair(x,y)))%4)
  yield (A,B,0)
def tr(A):return tuple((y,(e+2*(pair(x,x)+pair(y,y)))%4) for x,(y,e) in enumerate(A))
def cp(A,B):return tuple((A[y][0],(e+A[y][1])%4) for y,e in B)
def mul(g,h):
 A,B,r=g;C,D,t=h
 w=(C,D,tr(C),tr(D))
 return cp(A,w[r[0]]),cp(B,w[r[1]]),tuple(t[j] for j in r)
id4=tuple((x,0) for x in range(16))
identity=(0,1,2,3);rho=(1,2,3,0)
one=id4,id4,identity
def order(g):
 v=one
 for n in range(1,65):
  v=mul(v,g)
  if v==one:return n
 raise ValueError
import sympy as s
from verify_rank_fifteen_pauli_comparison import closure
import numpy as np
I=s.I
U=s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,-1,0],[0,0,0,1]])
V=s.Matrix([[0,I,0,0],[-I,0,0,0],[0,0,1,0],[0,0,0,1]])
P=[s.Matrix(4,4,lambda a,b:int((a^b)==j%4)*(-1)**dot(int(b),j>>2)) for j in range(16)]
pmap={tuple(m*I**t):(j,t) for j,m in enumerate(P) for t in range(4)}
def aut(m):return tuple(pmap[tuple(m*w*m)] for w in P)
ref=(aut(U),aut(V),(2,1,0,3))
assert mul(ref,ref)==one
actions=list(signed_actions())
assert len(actions)==48*16
from functools import lru_cache
@lru_cache(None)
def matrix(g):
 eq=[]
 for j in (1,2,4,8):
  x,t=g[j]
  eq.extend((s.kronecker_product(s.eye(4),P[j].T)-s.kronecker_product(P[x]*I**t,s.eye(4))).tolist())
 m,=s.Matrix(eq).nullspace()
 A=m.reshape(4,4)
 assert A.det()!=0
 return A
def nak(g):
 A,B=map(matrix,g[:2])
 C=A*B*A.inv().T*B.inv().T
 assert (C*C-s.eye(4)).applyfunc(s.expand)==s.zeros(4)
 nu=-C.inv()
 return tuple(sorted((str(s.simplify(k)),n) for k,n in nu.eigenvals().items()))
def pairs(ctr,inv):
 classes=[]
 while inv:
  x=min(inv)
  o={next(z for z in inv if mul(c,x)==mul(z,c)) for c in ctr}
  inv-=o
  eig=list(matrix(x[1]).eigenvals().values())
  classes.append((len(o),tuple(sorted(eig))))
 return tuple(sorted(classes))
def tensor(g):
 return sum((v*s.kronecker_product(P[j],P[loc(j,1)]) for j,v in enumerate(g)),s.zeros(16))
def rotate(W):
 return s.Matrix(16,16,lambda a,b:W[4*(b%4)+a//4,4*(a%4)+b//4])
def four(W,A,B,C,D):
 return s.kronecker_product(A,B)*W*s.kronecker_product(C,D).T
def eq(W,W1):
 assert all(s.expand(q)==0 for q in W-W1)
def direct(g,y,inv):
 A,B=map(matrix,y[:2])
 W=tensor(g)
 F=A*B
 E=F*A.inv().T
 G=E*B.inv().T
 w=four(W,s.eye(4),A,F,E)
 eq(rotate(w),four(w,s.eye(4),s.eye(4),s.eye(4),G.inv()))
 for x in inv:
  J=A*matrix(x[1])*A.inv()
  assert J*J==s.eye(4)*(J*J)[0,0]
  rev=s.Matrix(16,16,lambda a,b:w[4*(b%4)+b//4,4*(a%4)+a//4])
  D=four(rev,J,J,J,J)
  k=next(j for j,v in enumerate(w) if v)
  assert D[k]!=0
  eq(w*D[k],D*w[k])
def calc(g,red,N):
 h=pattern(g[8],g[1],g[4],-g[5],g[2],-g[10],-g[7],g[15])
 H=sum(int(v)*np.kron(np.array(P[j]).astype('int64'),np.array(P[loc(j,1)]).astype('int64')) for j,v in enumerate(red))%97
 assert np.trace(H@H)%97==95 and np.trace(H@H@H)%97==8
 if N==16:assert closure(H,97)==16
 S=set();T=set();tag={}
 eq(tensor(h),rotate(tensor(g)))
 W=tensor(g)
 assert s.expand((W*W).trace())==192
 assert s.expand((W*W*W).trace())!=0
 if N==32:
  mu=[s.expand(v**2*(-1)**(pair(j,j)+pair(loc(j,1),loc(j,1)))) for j,v in enumerate(g)]
  assert [[j for j,w in enumerate(mu) if w==v] for v in [4,mu[4],mu[5]]]==[[8],[4,12],[5,13]]
  for i,j in product((0,1),repeat=2):
   a,b=2*i,2*j
   value=1-(-1)**(i+j)-I*((-1)**i+(-1)**j)
   assert s.expand(W[4*(a^2)+(b^2),4*a+b])==value!=0
 for f,e in actions:
  for r,row in enumerate((g,h)):
   if all(s.expand(I**t*row[b]-g[a])==0 for a,(t,b) in enumerate(zip(e,f))):
    for d,(A,B,_) in enumerate(lift(f,e)):
     y=A,B,(identity,rho)[r]
     tag[y]=tuple(f[j] for j in (1,2,4,8))+(d,)
     (S if r==0 else T).add(y)
 assert len(S)==len(T)==N
 assert len(tag)==2*N
 assert {mul(x,y) for x in S for y in S}==S
 assert len({t[:4] for t in tag.values()})==N//8
 assert len({x[0] for x in S})==N
 for y in S|T:
  A,B=map(matrix,y[:2])
  Z=tensor(g if y[2]==identity else h)
  eq(four(Z,A,B,A.inv().T,B.inv().T),tensor(g))
 assert {mul(x,y) for x in S for y in T}==T
 assert {mul(y,x) for x in S for y in T}==T
 R={mul(s0,ref) for s0 in S}
 assert {mul(x,y) for x in R for y in R}==S
 out=Counter()
 left=set(T)
 while left:
  y=min(left,key=tag.get)
  orbit={next(z for z in T if mul(x,y)==mul(z,x)) for x in S}
  assert orbit<=left
  ctr={x for x in S if mul(x,y)==mul(y,x)}
  rev={x for x in R if mul(mul(y,x),y)==x}
  inv={x for x in rev if mul(x,x)==one}
  direct(g,y,inv)
  assert sum(order(x)==2 for x in ctr)=={2:1,4:3,8:5}[len(ctr)]
  assert len(ctr)*len(orbit)==N and len(rev)==len(ctr)
  assert all(matrix(x[1]).trace()!=0 for x in inv)
  assert len({x[1] for x in inv})==len(inv)
  print(tag[y],len(orbit),order(y),len(ctr),len(rev),len(inv),nak(y),pairs(ctr,inv.copy()),sorted(order(x) for x in ctr),flush=True)
  out[len(orbit),order(y),len(ctr),len(rev),len(inv),nak(y),pairs(ctr,inv.copy())]+=1
  left-=orbit
 print(N,sorted(out.items()),flush=True)
 assert sum(out.values())==(2 if N==16 else 6)
r=s.sqrt(3)
calc(pattern(2,-1,I*s.sqrt(2)/2,-I*s.sqrt(2)/2,(-1-r)/2,(r-1)/2,-I*(1+r)/2,I*(1-r)/2),pattern(2,-1,40,57,43,53,73,95),16)
calc(pattern(2,-1,(-1-I*r)/2,(-1+I*r)/2,1,-1,I,I),pattern(2,-1,35,61,1,96,22,22),32)
PY
```

## 被覆の順序

標数零の任意の代数閉体で 3 進付値を延長し、零の付値を正の無限大とする。
同じ窓を異なる剰余表示に移すとき、始点指定がある場合には p と q の符号を固定する。
四始点全部での上界がある場合には巡回と反転も使える。

| 領域 | 入力 | 照合する内容 |
|---|---|---|
| 通常表示を持たない4点 | formal_boundary | 周期1が二つ、周期2が二つ。表示の分岐は x=3 のみ |
| ν(x) が負 | negative_x_fan | negative_x_boundary、negative_x_arcs、negative_x_fold を含む |
| ν(x) が正で ν(y) が非零 | nonunit_pole_strip | x_zero、integral_depth、nonunit_pole と 3ν(x) から 5ν(x) の間 |
| ν(x)=0 で ν(y) が負 | [極の定理](../../sections/rank_twelve_quantum_limit.tex) | ν(y) が 0 と 2ν(x) の双方より小さい |
| ν(x)=0 で ν(y) が正 | inner_collision_fan | unit_pole_depth、outer_pole_fan、inner_collision から残る錐と半直線 |
| x が整、y が単元 | signed_lines | 表示自体の整性、剰余の次元と全中心の持上げ |

## 3 の上での計算

剰余を X,Y とする。X が 0,1 の場合を先に分ける。残りで
R=Y/(1−X)²、B=Y/X³ とする。個々の節で B が逆符号のことがある。
特に quadratic_verticals の B はここでの −B である。

* X=0 は residue_line、X=1 は vertical_all_levels と vertical_unit_levels。
  後者の交換子の消去は文字0と1だけで停止する。各成分の一般点の下界は
  residue_line の未変換の Pauli 表示で確認する。核全体の上界には
  bivariate_word_paths の非消滅条件を使う。X=1 なら q²=−Y は非零である。
* X=−1 は genus_two_unit_line と negative_unit_levels。X が素体外の九元体に入るときは
  quadratic_verticals、二座標とも九元体に入る場合は unit_quartic_towers の有限体での24軌道。
* R が九元体に入れば prime_parabolic_pencils と quadratic_parabolic_pencils の最初の定理。
  分岐 R=1 では六根の一つが零なので32成分を使う。
  非素体の放物線で除外したのは後述の補助水準であり、B の値に条件を置かない。
* 残る B が九元体なら cubic_pencils。その他は bivariate_sixth_cut、bivariate_seventh_cut、
  oriented_eighth_cut、ninth_character、all_ordinary を使う。七次までの全始点の証明書と
  八次以後の符号付きの始点0の証明書を区別する。
* `verify_rank_fifteen_all_ordinary.py` の奇数長11,13では、総和だけで文字0の上界は推論できない。
  同じ `border_data` と第1方向を使う `verify_rank_fifteen_bivariate_border.py` の
  文字別出力は順に [1,1,1,1] と [0,0,0,0] である。前者は文字0の小行列式を記録し、
  他の文字へ移すときは中心四平面も動かす。共通曲線外の三軌道のほか、
  `verify_rank_fifteen_signed_curve.py` の共通除外多項式の次数237、41因子から
  九元体の三条件で除いた残り100軌道を同じ符号で調べる。
* 同一の窓の四次中心の Grassmann 多様体で各次数・始点の非空開条件を交差させる。
  未切断の道の一般点の下界と中心上の自由生成系の上界が一致して初めて全次数の結論を得る。

## 放物線で除いた水準と三次曲線束の水準

[放物線](../../sections/rank_fifteen_quadratic_parabolic_pencils.tex)で
$R\in\mathbb F_9\setminus\mathbb F_3$ を取る。$r^2=R,a^3=r,b^2=1/X$ とし、
放物線表示の補助変数を $q=v-ab$ とする。二つの量は次の通りである。

| 変数 | 式 | 九元体に入るときの処理 |
|---|---|---|
| $q$ | $B_{\rm par}=-(q^3-q)^2=-(r-a)^2/X$ | $X$ も九元体なので縦切片へ移す |
| $v$ | $B=(v^3-v)^2=Y/X^3$ | $R$ が九元体なら放物線が全てを覆う。残る場合だけ三次曲線束を使う |

[放物線の計算](../../computations/verify_rank_fifteen_quadratic_parabolic_pencils.py)の
`verify_pencil` が渡す変数は $q$。[降下](../../computations/verify_rank_fifteen_quadratic_verticals.py)
の `descend` で $-(t^3-t)^2$ に $t=q$ を使い、放物線の `check` 内の
`B` は $B_{\rm par}$ を指す。復元後の `split_unit_coordinates` は $v$ を別に求める。
縦切片を計算する呼出しでは $t=v$ である。二つの呼出しを区別する。

$B=R$ なら $X^3=(1-X)^2$ は九元体上で既約となる。従って
$B$ が九元体なら $X$ も九元体という含意は成立しない。
[符号付き表示での移送](../../sections/rank_fifteen_signed_lines.tex)では
$B$ が九元体の交点も含めて $R$ の全水準を先に処理する。
以下は全64組の交点の次数と、非素体の六つの $R$ に対する有理式の検算である。
出力は `PASS 64 fibers and 6 parameter identities` となる。

```sh
python3 - <<'PYEND'
from collections import Counter
from flint import fq_default_ctx,fq_default_poly_ctx
F=fq_default_ctx(3,4,'a')
i=(-F.one()).sqrt()
units=[s+t*i for s in range(3) for t in range(3) if s or t]
assert len(units)==8 and all(b**9==b for b in units)
G=fq_default_ctx(3,2,'j')
S=fq_default_poly_ctx(G)
x=S.gen()
ratios=[s+t*G.gen() for s in range(3) for t in range(3) if s or t]
for R in ratios:
 counts=Counter()
 for B in ratios:
  f=x**3*B-(1-x)**2*R
  assert f.gcd(f.derivative()).degree()==0
  D=sorted(g.degree() for g,e in f.factor()[1])
  W=[w for w in ratios if w*w==B/R]
  assert D==([1,2] if not W else [1,1,1] if W[0]**3+W[0]==0 else [3])
  if B==R:assert D==[3]
  counts.update(D)
 assert counts=={1:7,2:4,3:3}
P=fq_default_poly_ctx(F)
q=P.gen()
for R in units:
 if R**3==R:continue
 r=R.sqrt()
 a=r**27
 k=-((r-a)**2)
 assert k and k**9==k and a**3==r
 b=(q-q**3)*(r-a)**(-1)
 v=q+b*a
 assert -(q**3-q)**2==b**2*k
 assert (v**3-v)**2==(b**3-b)**2*R
print('PASS 64 fibers and 6 parameter identities')
PYEND
```

## 六根の補助検算

[再現環境](reproduction.md)で以下をリポジトリ直下から実行する。
恒等式は有理関数または標数3の多項式として照合し、二つの位置置換は八つの独立変数で比較する。
有限体の列挙は三値の平面上での標本検査である。六根が基礎体で開くことは要求せず、
同じ平方には同じ根を取った幾何点の安定群を調べる。全体での主張は直線の交叉と固定環の証明による。
最後に局所長を標準単項式で検算する。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
from collections import Counter
from flint import fq_default_ctx
from itertools import permutations, product
from sympy import I, Poly, cancel, prod, symbols

d, h, z = symbols("d h z")
K, H = d/h, (d**2-h**2)/h
U = K**2
L = (2*h, d-h, -d-h)
x, y, p = d**2+3*h**2, h**2*(d**2-h**2)**2, d*(d**2-9*h**2)
q2 = (1-x)**2-4*y
assert cancel(H**2*(U+3)/(U-1)**2-x) == 0
assert cancel(H**6/(U-1)**4-y) == 0
assert cancel(H**3*K*(U-9)/(U-1)**3-p) == 0
assert (prod(1-l**2 for l in L)-q2).expand() == 0
assert (prod(L)**2-4*y).expand() == 0
assert (prod(L[i]-L[(i+1)%3] for i in range(3))-2*p).expand() == 0
for i, rad in enumerate([
    [-h**2*(U-1+j*2*H) for j in (1,-1)],
    [-2*h**2*(K+j*H+1) for j in (1,-1)],
    [2*h**2*(K-j*H-1) for j in (1,-1)],
]):
    for j,r in zip((1,-1),rad):
        assert cancel(r-L[i-1]*L[i-2]*(1+j*L[i])) == 0
assert cancel(h**6/prod(L)**2-1/(4*(U-1)**2)) == 0
assert (prod(z-r for r in (2*d,-d+3*h,-d-3*h))-(z**3-3*x*z-2*p)).expand()==0
assert Poly((h**3-h*d**2)**2-y,h,d,modulus=3).is_zero
print("radicals and invariants OK")

for prime in (3,5,7,11,13):
    counts = Counter()
    for u,v in product(range(prime),repeat=2):
        t = tuple(int(l.subs({d:u,h:v}))%prime for l in L)
        if not all(t): continue
        # A choice of signs on nonvanishing roots, all chosen alike on equal pairs.
        zeros = {(i,j) for i,j in product(range(3),(1,-1)) if (1+j*t[i])%prime==0}
        order = 0
        for w in permutations(range(3)):
            sign = 1 if (w[0]+1)%3 == w[1] else -1
            if any((sign*t[w[i]]-t[i])%prime for i in range(3)): continue
            order += sum(1 for e in product((1,-1),repeat=len(zeros)) if prod(e)==1)
        assert order in (1,2,3,12)
        assert order == (3 if prime==3 and not u else 1)*2**max(len(zeros)-1,0)
        counts[order]+=1
    print(prime, sorted(counts.items()))

from verify_rank_fifteen_parameter_orbits import pattern
a,b,A,B,C,D,L,M=symbols("a b A B C D L M")
g=pattern(a,b,L,M,A,B,C,D)
rotation=[]
reversal=[]
for j in (0,3,2,1):
    for u in range(4):
        rotation.append(g[4*j+u]*(-1)**((u&j).bit_count()))
for j in range(4):
    for u in range(4):
        reversal.append(g[4*j+u]*(-1)**((u&j).bit_count()+(u&2).bit_count()))
assert tuple(rotation)==pattern(a,b,L,-M,A,-B,-D,C)
assert tuple(reversal)==pattern(a,b,L,-M,-A,B,-C,D)
print("Pauli checks OK")

F=fq_default_ctx(3, 2, "i")
E=[a+b*F.gen() for a,b in product(range(3),repeat=2)]
counts=Counter()
for u,v in product(E, repeat=2):
    t=(2*v,u-v,-u-v)
    if any(x.is_zero() for x in t):
        continue
    m=sum(1 for x in t if x*x==F.one())
    count=0
    for w in permutations(range(3)):
        sign=1 if (w[0]+1)%3==w[1] else -1
        if all(sign*t[w[j]]==t[j] for j in range(3)):
            count+=sum(prod(e)==1 for e in product((1,-1),repeat=m))
    assert count==(3 if u.is_zero() else 1)*2**max(m-1,0)
    counts[count]+=1
print(9, sorted(counts.items()))

from sympy import groebner
for generators,variables,prime,n in [
    ([a*a,a*b,b*b],(a,b),0,3),
    ([a**3],(a,),3,3),
    ([a*a-z*z,b*b-z*z,a*b*z],(a,b,z),3,12),
]:
    G=groebner(generators,*variables,modulus=prime or None)
    assert G.is_zero_dimensional
    heads=[g.LM().exponents for g in G.polys]
    assert all(any(e[j] and sum(e)==e[j]<=n for e in heads) for j in range(len(variables)))
    assert sum(not any(all(i>=j for i,j in zip(w,e)) for e in heads)
               for w in product(range(n),repeat=len(variables)))==n
print("lengths 3 3 12")
PY
```

九元体の行は `9 [(1, 48), (3, 6), (12, 2)]`、最終行は `lengths 3 3 12` となる。

## 追加の実行群

[再現手順](reproduction.md)の632群、引用節の追加83群、個別ラベル外の13群の
各コマンド辞書を順に core、additional、plan とする。
同じ Python プロセスで次を実行する。初回は新しい出力先を選び、照合だけなら
最後の二行の前に実行用のコードを挿入しない。記録する SHA-256 は
`classification_replay.rank_fifteen_review` に置く。

```python
done=set(core)|set(additional)|set(plan)
keys=sorted(f.stem for f in (ROOT/'computations').glob('verify_rank_fifteen_*.py')
            if f.stem not in done and '__main__' in f.read_text())
priority=['unit_quartic_towers','nonunit_pole_strip','truncated_central_freeness',
          'inner_collision','negative_x_boundary','negative_x_arcs','negative_x_fold','nonunit_pole']
keys=list(dict.fromkeys(['verify_rank_fifteen_'+k for k in priority]+keys))
plan={k:[['computations/'+k+'.py']] for k in keys}
assert len(plan)==20
directory=Path('/tmp/ncp3-rank-fifteen')
# 新規実行時だけ、再現手順の13群と同じ directory.mkdir() から
# replay_inputs.finish(ROOT,directory,plan,before) までをここに挿入する。
print(check(plan,[directory]))
print(replay_inputs.compare(ROOT,[directory]))
```

`verify_rank_fifteen_two_sided_cut.py` は呼出し専用であり、
`verify_rank_fifteen_integral_annulus.py` などが利用する。
実行群は暗黙の依存を含めて広く取っている。各計算が全点定理の論理的必要条件という意味ではない。
