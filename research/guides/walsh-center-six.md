# Walsh成分の四次中心像を長さ6で復元する検算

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
