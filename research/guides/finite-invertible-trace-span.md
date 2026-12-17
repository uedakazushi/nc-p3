# 全辺可逆な二印と非零重みの排除

[主原稿](../../sections/finite_invertible_trace_span.tex)。[一重消滅を排除する系](finite-opposite-trace-span.md)と[三つの冪零方向](finite-scalar-polarization.md)を合わせる。非零の組に限り[判別式の評価](finite-scalar-discriminant.md)で九次元下界を得る。スカラー入力の極化には縮約の線型包が一次元以下であることが必要である。二次元の場合はこの操作からスカラー値は従わない。

[参照網](manuscript-links.md)で gather(['cor:invertible-span-vanishing']) を調べる。[全辺可逆な場合の下界](finite-weight-cover.md)を使う。thm:two-mark-eight、thm:two-mark-small-traces、thm:two-mark-minimal-twenty、一律の下界 thm:two-mark-nine と従来の零重み定理は経由しない。

行列式の[両端の係数](../../sections/finite_two_mark_scalar_pencil.tex)ではスカラー四積を入力とする。三重線型形式を直接作り、巡回作用を求める。TWO-MARK-SCALAR-ENDPOINTS の依存先から、スカラー性を結論とする定理と三次形式の次元評価を除いた。補題の主張は変えていない。

以下は Python 3、SymPy で二つの跡を記号的に、八重根の証明で使う二点を有理数上で検算する。後者は順に二つの交代成分と四つの跡の差を出す。八重根が一般に存在しないことは本文の因子に沿う位数で判定する。

```python
from sympy import Matrix, symbols, diag, trace, eye, expand
def matrix(k):
    return Matrix(2,2,symbols(k+'0:4'))
def skew(M):
    return M[0,1]-M[1,0]
def tr_test():
    g,h,R=map(matrix,'ghr')
    v=Matrix(symbols('v0:2'))
    T=matrix('t')
    f=R*g
    i=h*R.T
    S=[(v.T*R[:,j])[0]*eye(2) for j in range(2)]
    left=sum((T[j,:]*g*S[j] for j in range(2)),Matrix([[0,0]]))
    right=sum((S[j]*h*T[j,:].T for j in range(2)),Matrix([0,0]))
    assert (left-(T*v).T*f-v.T*(R*T-T.T*R)*g).expand().is_zero_matrix
    assert (right-i*T*v-h*(R*T-T.T*R).T*v).expand().is_zero_matrix
    print('scalar input traces OK')
tr_test()
A=B=C=diag(1,2)
r=Matrix([[0,1],[1,0]])
for D in [C,diag(1,3)]:
    H=B.inv()*r.T*A.inv().T
    J=-D.inv()*r*C.inv().T
    ds=[trace(Y*(X-r*X.T*r.inv())) for X in [A,B] for Y in [C,D]]
    print(skew(H),skew(J),ds)
```

```text
scalar input traces OK
0 0 [1, 1, 1, 1]
0 -1/6 [1, 2, 1, 2]
```
