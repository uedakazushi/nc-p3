# 枠を一部指定した代表

[証明](../../sections/partial_frame_fields.tex)は射影降下データを固定している。
二つの四元数の補題は共通二次部分体とAlbert形式の標準的な関係であり、ここでは直接証明した。
体上の六平面に対しては[印による構成](../../sections/edge_mark_algebra.tex)の
二外枠比較から始める。そこで得る四次エタール代数の代わりに、六関係から四文字への
全射の二次元核を使う。円錐曲線の構成までが体演算であり、任意の体での有理点決定は含まない。
隣接する二枠も含む[最小次数の下界](walsh-frame-indices.md)では係数の符号変更を加え、任意の一枠・二枠を指定した場合を扱う。

SymPy で分裂体上の行列表示を検算する。跡零と交代形式は整数係数、
二つの四元部分群の交換符号は全元対について比較する。
この比較と一般点から固定点への特殊化は別の段階である。

~~~python
from itertools import product
from sympy import Matrix, eye, kronecker_product as tensor, symbols, zeros
x,y,z=symbols('x y z')
X=Matrix([[x,y],[z,-x]])
assert X**2==(-X.det())*eye(2)
J=Matrix([[0,1],[-1,0]])
Q=tensor(J,J)
assert Q.T==Q and Q**2==eye(4)
def unit(i,j):
    A=zeros(2)
    A[i,j]=1
    return A
T=[unit(0,0)-unit(1,1),unit(0,1),unit(1,0)]
W=[tensor(X,eye(2)) for X in T]+[tensor(eye(2),X) for X in T]
assert all(A.T*Q==-Q*A for A in W)
assert Matrix.hstack(*(A.reshape(16,1) for A in W)).rank()==6
for even in [0,1]:
    for a,b in product(range(4),repeat=2):
        def P(h,s):
            A=zeros(4)
            for i in range(4):
                A[h^i,i]=(-1)**((even+s)*(h>>1)*(i&1))
            return A
        assert P(a,even)*P(b,even)==P(a^b,even)
        f=(-1)**((a>>1)*(b&1)+(b>>1)*(a&1))
        assert P(a,1-even)*P(b,1-even)==f*P(b,1-even)*P(a,1-even)
print('skew dimension 6, opposite frames 2 x 16 pairs')
~~~

出力

~~~text
skew dimension 6, opposite frames 2 x 16 pairs
~~~
