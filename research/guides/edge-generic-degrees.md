# 十七成分の一般辺の次数表

[主原稿](../../sections/edge_generic_degrees.tex)。[二枠の軌道次数の十五値](edge-degree-spectrum.md)に対して成分ごとの一般値を求める。以下を一時ファイルに保存し、リポジトリ直下から PYTHONPATH=computations python3 -P にそのファイルを渡す。Python 3 と SymPy を使い、複比六直線型の入力を既存の verify_split_inverse_windows、verify_split_simple_surface、verify_split_spectral_line の各モジュールから復元する。

例外の全三辺、調和六直線型、複比六直線型の順で、関係の第一評価行列の十五個の最大小行列式を全て取る。最初は有理数体、次は変数 a を元の倍率に虚数単位を掛けたものとした有理関数体、最後は虚数単位を含む有理関数体である。出力は斉次座標環の Hilbert 級数に (1−h)² を掛けた多項式とその1での値。先頭単項式を一つずつ加える際に、既存の各最小公倍数との最小公倍数に係数の反数を足すことで、全ての部分集合の包除和になる。変数ごとの最大値を取る操作は非平方自由な単項式にも通用する。係数の特殊化で分母や先頭係数が消える場合の計算には使用しない。

```python
from itertools import product,combinations
import sympy as s
from verify_split_inverse_windows import bell
from verify_split_simple_surface import EXTRA,D0
from verify_split_spectral_line import multiply,reconstruct
p=s.Matrix(s.symbols('t x y z'))
t,x,y,z=p
a,h=s.symbols('a h')
def degree(M,K):
    F=[s.expand(M[list(I),:].det(method='berkowitz')) for I in combinations(range(6),4)]
    G=s.groebner(F,*p,domain=K,order='grevlex')
    u={(0,)*4:1}
    for poly in G.polys:
        m=poly.LM(order=G.order).exponents
        for b,c in list(u.items()):
            if c:
                w=tuple(map(max,m,b))
                u[w]=u.get(w,0)-c
    P=sum(c*h**sum(b) for b,c in u.items())
    Q=s.cancel(P/(1-h)**2)
    assert Q.is_polynomial(h) and Q.subs(h,1)>0
    print(Q,Q.subs(h,1))
def relation(W):
    A=s.Matrix(16,16,lambda i,j:W.get((int(i)//4,int(i)%4,int(j)//4,int(j)%4),0))
    cols=A.columnspace()
    assert len(cols)==6
    return s.Matrix.vstack(*(p.T*s.Matrix(4,4,list(c)) for c in cols))
def mixed():
    W={}
    for b,d in [(1,1),(2,-1)]:
        C=[[0,a,-1,1],[-1,0,d,-d],[d,-d,0,1],[-1,1,-1/a,0]]
        for j,k in product(range(4),repeat=2):
            if j==k:continue
            v=[b]*4
            v[j],v[k]=0,3
            W[tuple(v)]=C[j][k]
    return relation(W)
def exceptional():
    D=s.diag(-5,-1,3,7)*p
    N=s.Matrix([0,t,x,y])
    C={(0,3):125*t*t/12,(1,3):125*t*x/12,
       (2,3):-625*t*t/16+135*t*y/4-35*x*x/3}
    def row(i,j):
        q=D[i]*N[j]-D[j]*N[i]+C.get((i,j),0)
        return p[i]*s.eye(4)[j,:]-p[j]*s.eye(4)[i,:]-s.Matrix([q]).jacobian(p)/2
    return s.Matrix.vstack(*(row(i,j) for i,j in combinations(range(4),2)))
degree(exceptional(),s.QQ)
degree(mixed(),s.QQ.frac_field(a))
W=reconstruct(bell((s.Integer(1),-s.I*a,s.I,a)),multiply(EXTRA,D0))
degree(relation(W),s.QQ_I.frac_field(a))
```

```text
4*h**5 - 8*h**4 + 4*h**3 + 3*h**2 + 2*h + 1 6
4*h**5 - 8*h**4 + 4*h**3 + 3*h**2 + 2*h + 1 6
h**6 + 2*h**5 - 7*h**4 + 4*h**3 + 3*h**2 + 2*h + 1 6
```
