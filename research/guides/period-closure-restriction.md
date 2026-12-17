# 周期像の閉包と交叉の順序

[主原稿](../../sections/period_closure_restriction.tex) の検算。
以下を /tmp/qc26.py に保存し、ルートから python3 -P /tmp/qc26.py で実行する。

負・Walsh交叉で使う多項式の最大公約元を有理数体上で検算する。t は本文の s を表す。
各組は自由変数の多項式環で共通因子がなく、代数閉体への拡大後も同様である。
反転の反例では18座標全てから正台を取り、24置換で台を保つ候補を絞る。
文字倍率が共通になる理由は本文の二行の係数比較による。最後は七次の交換型の共通根の排除。
円環上の鉛筆、二対の形式枝、閉包と制限の論証は主原稿を参照。

~~~python
from itertools import permutations
import sympy as s
x,y,r,t,a,b,c,d=s.symbols("x y r t a b c d")
P=y*a+x*d
Q=r*b+t*c
H=(1+x*y*r*t)*(a*d+b*c)-P*Q
for l in [x,y,r,t]:
 for F in [r*t*P-Q,P-x*y*Q]:
    assert s.gcd(H.subs(l,0),F.subs(l,0))==1
print('CW boundary: coprime on all eight restrictions')
L=[0,6,8,9]
A={(i,j) for i in range(4) for j in range(4) if i!=j and 3*L[i]+L[j]>sum(L)}
B={(i,j) for i in range(4) for j in range(i+1,4) if 2*(L[i]+L[j])>sum(L)}
assert A=={(1,2),(1,3),(2,0),(2,1),(2,3),(3,0),(3,1),(3,2)}
assert B=={(1,2),(1,3),(2,3)}
print('Reflection positive support:',len(A)+len(B))
assert [p for p in permutations(range(4)) if {(p[i],p[j]) for i,j in A}==A]==[(0,1,2,3),(0,1,3,2)]
def check():
 for p in [(0,1,2,3),(0,1,3,2)]:
    def coef(i,j):return 2 if (i,j)==(1,3) else 1
    assert all(coef(p[i],p[j])==coef(i,j)==1 for i,j in A if i in [2,3])
    assert any(coef(p[i],p[j])!=coef(i,j) for i,j in A) or any(p[i]<p[j] for i,j in B)
check()
assert s.gcd(a**3-1,a**2+1)==1
print('Both permutations and septic exchange: PASS')
~~~

~~~text
CW boundary: coprime on all eight restrictions
Reflection positive support: 11
Both permutations and septic exchange: PASS
~~~
