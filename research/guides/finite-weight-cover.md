# 一組の重みによる有限被覆

[主原稿](../../sections/finite_weight_cover.tex)。[主経路](../../sections/finite_two_mark_overlap.tex)と共通に、一般点の被約性と一軸の排除を使う。両方非零の場合は[底次元21での単根1の共有](../../sections/finite_two_mark_equal_double.tex)までを使い、片方だけの消滅には[全解の上界](finite-mixed-weight.md)を使う。二項従属なら逆倍率で和を零にできる。二項独立なら移した先で二つの係数から二倍率が有限択に戻る。片方だけの消滅では縮約の包の次元が3、定数項が張る空間の次元は2以下である。

[参照網](manuscript-links.md)の gather に thm:weight-cover-finite を渡して、thm:two-mark-equal-unit を含み thm:two-mark-twenty、 thm:two-mark-eight、thm:two-mark-nine、thm:two-mark-zero-weight、thm:two-mark-walsh-only を含まないことを調べる。これは参照の検査である。

Python 3 と SymPy で第二の切断の二つの消去、二つの跡係数と次元不等式を照合する。記号行列での一般階数から全点での全射性は推論しない。全点での根拠は k,l の可逆性である。

```python
from sympy import Matrix, symbols, expand
from itertools import product
def generic(s):
    return Matrix(2,2,symbols(s+':4'))
def pair(s):
    return Matrix(symbols(s+':2'))
K,L,P,Q,A,B,C,D=map(generic,'KLPQABCD')
u,v,w,x,y,z=map(pair,'uvwxyz')
j=u*v.T
m=w*x.T
alpha=Matrix([[-w[1],w[0]]])
beta=Matrix([-v[1],v[0]])
Z=-K*P*L+m*P.T*j
assert (alpha*(Z+K*P*L)).expand().is_zero_matrix
assert ((Z+K*P*L)*beta).expand().is_zero_matrix
for T in [alpha*Z,Z*beta]:
    assert T.reshape(2,1).jacobian(list(P)).rank()==2
t=(alpha*C*w)[0]
assert expand(t-(C*w*alpha).trace())==0
b=Matrix([-(Q.T*y)[1],(Q.T*y)[0]])
assert expand((v.T*Q*D*b)[0]-(D*b*v.T*Q).trace())==0
print('two rank-two maps and trace coefficients OK')
for b0,s in product(range(26),range(9)):
    for bs in (b0,b0+1):
        if bs<=20:
            if b0<=18: assert b0+s<=18+s
            if b0<=19: assert b0+s-1<=18+s
            assert bs+s-2<=18+s
        if s<=7:
            if b0<=17: assert b0+s<=24
            if b0<=18: assert b0+s-1<=24
            assert min(b0+s-1,bs+s-2)<=min(b0+6,bs+5)
print('dimension inequalities OK')
```

```text
two rank-two maps and trace coefficients OK
dimension inequalities OK
```
