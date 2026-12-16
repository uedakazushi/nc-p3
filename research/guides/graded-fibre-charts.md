# 全通常表示の三変数の族

[主稿](../../sections/graded_fibre_charts.tex)の族は一つの添字保持類を固定する。
各射は通常関係を生成し、通常同型の重複除去には別途[分類座標](../../sections/class_coordinates.tex)を使う。
175 は基底付き逆像の一成分当たりの族数であり、同型類の数ではない。

SymPy で上三角共役の恒等式を有理数上で検算する。
五行のうち一行目と四行目は同じ二変数消去を使い、五行目は移動不要である。
分母は各行の非零条件の下でだけ使う。
中心化群の根の評価では三列の全根小行列式を調べる。
繰返し行は行列式が零である。最後は外積六乗で可能な添字和の幅である。

~~~python
from itertools import product, combinations
from math import comb
import sympy as s
a,b,c,p,q,h,A,B,C,P,Q,H=s.symbols("a b c p q h A B C P Q H")
def mat(a,b,c,p,q,h):
    return s.Matrix([[0,a,p,h],[0,0,b,q],[0,0,0,c],[0,0,0,0]])
X=mat(a,b,c,p,q,h)
Y=mat(A,B,C,P,Q,H)
def exp(Y):return s.eye(4)+Y+Y**2/2+Y**3/6
Z=(exp(-Y)*X*exp(Y)).applyfunc(s.expand)
assert Z[0,2]==p+a*B-A*b and Z[1,3]==q+b*C-B*c
assert s.diff(Z[0,3],Q)==a and s.diff(Z[0,3],P)==-c
for test,zero in [
    ({A:p/b,C:-q/b,B:0},[Z[0,2],Z[1,3]]),
    ({b:0,B:-p/a},[Z[0,2]]),
    ({b:0,B:q/c},[Z[1,3]])]:
    assert all(s.cancel(t.subs(test))==0 for t in zero)
m=[5,2,1,1]
bound=[m[r]+2**(3-r)*sum(comb(6,l)*m[r-l] for l in range(1,r+1))
       for r in range(4)]
assert bound==[5,122,175,137]
assert 184*max(bound)==32200 and 16*max(i*j for i,j in zip(m,[1,6,12,24]))==384
def roots(i,j):
    return tuple(int(k==i)-int(k==j) for k in range(3))
R=set(roots(i,j) for i,j in product(range(4),repeat=2))
assert all(abs(s.Matrix(L).extract(range(r),cols).det())<=1
           for r in range(1,4) for L in combinations(R,r)
           for cols in combinations(range(3),r))
D=[sum(v) for v in combinations(list(range(4))*4,6)]
assert max(D)-min(D)==14
print(bound,184*max(bound),max(D)-min(D))
~~~

出力

~~~text
[5, 122, 175, 137] 32200 14
~~~
