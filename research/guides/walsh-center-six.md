# 30節点四次三様体型の四次中心像を長さ6で復元する検算

[証明](../../sections/walsh_center_six.tex)の最後の量子例を独立に調べる。
係数体は Q(i)、順序は 0,1,2,3 とし、0 は中心、q12=q23=−i、q13=i とする。
X0=X1=X2=X3=1、z=t の直線を取る。長さ六の84語のうち全指数が4未満の44語 J を使う。
残る40語は四乗と長さ二の語の積の全てで重複がない。
従って H の基底 t Xj−z から作る40行列式の最高項は定数倍を除き t^40。
実際、z と長さ二の語の積は J に入るから、補座標への射影ではこの項だけが残る。
基底因子 t^30 を除けば各 Plücker 座標は t^10 となる。

プロジェクトの Python と SymPy で次を実行する。

```sh
python3 -P - <<'PY'
from itertools import product
from collections import Counter
from sympy import I,Matrix,symbols,expand,rem
t=symbols('t')
def exponents(n):
 return [a for a in product(range(n+1),repeat=4) if sum(a)==n]
def m(a,b):
 return -a[2]*b[1]+a[3]*b[1]-a[3]*b[2]
def entry(a,b):
 c=[x+y for x,y in zip(a,b)]
 j=c[0]%4
 if any(i%4!=j for i in c):return 0
 return I**((m(a,b)+j*(j-1)//2)%4)*t**j
L=exponents(6)
J=[a for a in L if max(a)<4]
G=Matrix([[entry(a,b) for b in J] for a in J])
assert len(L)==84 and G.shape==(44,44)
def orbit(a):
 return min(tuple((j+i)%4 for j in a) for i in range(4))
blocks={orbit(a) for a in J}
assert all(G[i,j]==0 or orbit(a)==orbit(tuple(-x for x in b))
           for i,a in enumerate(J) for j,b in enumerate(J))
assert all(m(a,(1,1,1,1))==m((1,1,1,1),a) for a in exponents(1))
sizes=Counter()
for key in blocks:
 rows=[i for i,a in enumerate(J) if orbit(a)==key]
 cols=[i for i,a in enumerate(J) if orbit(tuple(-x for x in a))==key]
 M=G.extract(rows,cols)
 n=len(rows)
 assert M.is_square
 det=expand(M.det())
 top=det.coeff(t,3*n)
 assert top!=0 and expand(det-top*t**(4-n)*(1+t**4)**(n-1))==0
 for i in range(1,n):
  for j in range(1,n):
   assert rem(M[i,j]*M[0,0]-M[i,0]*M[0,j],t**4+1,t)==0
 assert M[0,0]!=0
 sizes[n]+=1
assert len(blocks)==16
print(sorted(sizes.items()),sum((n-1)*s for n,s in sizes.items()))
for r in (1,2,3):
 reps={tuple(i%4 for i in a):a for a in L if sum(a[r:])==0}
 cols=list(reps.values())
 assert len(cols)==4**(r-1)
 assert Matrix([[entry(a,b) for b in cols] for a in cols]).subs(t,0).det()!=0
print('PASS 84 44 16 4 1')
PY
```

出力は次の通り。

```text
[(2, 10), (4, 6)] 28
PASS 84 44 16 4 1
```

剰余軌道ごとに分解し、各 n 次ブロックで非零定数を除き
t^(4−n)(1+t^4)^(n−1) を得る。積は t^20(1+t^4)^28 である。
四つの根では各ブロックの左上が非零の単項式で、これを含む二次小行列式はすべて零となる。
最後に z=0、最初の r 個だけ Xj=1、残りが零の場合の独立な小行列式を検査する。
使う語は最初の r 文字だけなので Xj=0 の代入は不要である。
これは一例の検算であり、全パラメータの主張は本文の自由加群と外積による証明に依る。

## 二次像の分岐と四次中心への移動の作用

[ファイバーと分岐](../../sections/walsh_center_branch.tex)の補間で、各次数の整数格子の評価行列式と
階数3,4,5での二根の分離、二次と四次の復元例を有理数および正整数の平方根を用いて検算する。
二次では余分な六点の負根も照合する。四次では片根しか使わない点が十五個ある。
この検算は二重被覆の分岐に関する一般性を仮定しない。具体例の係数復元は線型系の実装確認である。

[中心作用](../../sections/walsh_center_character.tex)の符号は上の量子例でも確認できる。
位置を一つ送って文字を変えない写像は通常の四次元量子多項式環の移動であり、
各文字に関する交換倍率の積は1である。反転には語順を逆にして文字1と2を交換する写像を使う。
これは交換係数を逆数に送る置換なので反同型で、中心元 z を保つ。
Koszulテンソルの係数は置換符号をPBW係数で割ったもので、隣接交換ごとに二次関係に入る。
その一文字巡回の倍率は −1 だから、標準折り畳みの W_p はこのテンソルの (−1)^p 倍である。
移動量 n の補正後の倍率は1、頂点を n−p に送る反転の補正後の倍率は −1 となる。
後者は四乗の二座標の交換が四次超曲面の剰余形式に与える符号とも一致する。

```sh
python3 -P - <<'PY'
from itertools import permutations, product
from math import prod, factorial
from sympy import Matrix

def nodes(m):
 return sorted((a for a in product(range(m+1),repeat=3) if sum(a)<=m),key=sum)
def value(a,b):
 return prod(i**j for i,j in zip(a,b))
for m in (1,2,3,4):
 N=nodes(m)
 D=Matrix([[value(a,b) for b in N] for a in N]).det()
 assert D==prod(factorial(i) for a in N for i in a)
for r in (3,4,5):
 def Q(a):
  return 1+sum(i*i for i in a[:r-2])
 # Encode the two values by their mean and half difference divided by sqrt(Q).
 for m in (2,4):
  A,B=nodes(m),nodes(m-1)
  assert all(Q(a)>0 for a in A)
  coeff=[1+sum((j+2)*i for j,i in enumerate(b)) for b in A+B]
  def poly(a,terms,weights):
   return sum(c*value(a,b) for b,c in zip(terms,weights))
  v=[(poly(a,A,coeff),poly(a,B,coeff[len(A):])) for a in A]
  # Work with formal square roots. Subtraction uses both signs only at paired nodes.
  from sympy import sqrt,simplify
  plus=[x+y*sqrt(Q(a)) for (x,y),a in zip(v,A)]
  minus=[x-y*sqrt(Q(a)) for (x,y),a in zip(v,B)]
  vals=[simplify((x-y)/(2*sqrt(Q(a)))) for a,x,y in zip(B,plus,minus)]
  odd=Matrix([[value(a,b) for b in B] for a in B]).inv()*Matrix(vals)
  vals=[simplify(x-sqrt(Q(a))*poly(a,B,odd)) for a,x in zip(A,plus)]
  even=Matrix([[value(a,b) for b in A] for a in A]).inv()*Matrix(vals)
  assert list(even)+list(odd)==coeff
  if m==2:
   assert all(simplify(x-y-sqrt(Q(a))*2*poly(a,B,odd))==0
              for x,y,a in zip(plus,minus+[t[0]-t[1]*sqrt(Q(a)) for t,a in zip(v[len(B):],A[len(B):])],A))
 print(r,2*len(nodes(2)),len(A)+len(B))

# Exponents of i in the PBW coefficient, and in the signed Koszul tensor.
def phase(w):
 return sum({(2,1):-1,(3,1):1,(3,2):-1}.get((x,y),0)
            for j,x in enumerate(w) for y in w[j+1:])%4
def koszul(w):
 return (2*sum(x>y for j,x in enumerate(w) for y in w[j+1:])-phase(w))%4
P=list(permutations(range(4)))
s=(0,2,1,3)
def reverse(w):
 return tuple(s[x] for x in reversed(w))
assert phase(reverse(P[0]))==0
for w in P:
 assert (koszul(w)-koszul(w[1:]+w[:1]))%4==2
 assert (koszul(w)-koszul(reverse(w)))%4==2
for n,p in product(range(4),repeat=2):
 assert (2*p+2*n-2*((p+n)%4))%4==0
 assert (2*p+2+2*n-2*((n-p)%4))%4==2
print('PASS 24 words, 4 shifts, 4 reversals')
PY
```

```text
3 20 55
4 20 55
5 20 55
PASS 24 words, 4 shifts, 4 reversals
```
