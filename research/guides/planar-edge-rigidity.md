# 平面点からの復元

[証明](../../sections/planar_edge_rigidity.tex)は接次元2を扱う。
二次初期関係がなければ[既存の安定性判定](../../sections/edge_stability_test.tex)で全次数ASまで従う。
最低重みの二行列の比は[四テンソルの係数](../../sections/fixed_tangent_cubics.tex)の線型系から一意に求まる。
二次初期関係があれば、[曲線状の場合](infinitesimal-edge-rigidity.md)に使った単元倍による比較を外積に替える。
動いた二次小行列式のイデアルを元の点環に縮約した商の長さを j とすると、比較の二次式の支持長は j+1 以下である。
従って異なる補完が残るには、共通方向ごとに j が5以上でなければならない。

## 残余の検査

以下の全型は[一辺定理](finite-edge-rigidity.md)で排除される。

単純点がある場合は三重根の根基方向を選ぶ。単純点の数 s と自己点での小行列式の余長 d は
(1,3) または (2,2) で、いずれも合計4である。全交叉長4なので母線の場合はなく、
[単独切断](../../sections/finite_marked_five_space_secants.tex)の長さ4の跡表示が使える。
その対称性の命題は中心の接次元1以下を仮定するため、[外積の支持](../../sections/finite_artin_kernel_symmetry.tex)
が中心にかかる場合に一様化変数で割った議論を延ばす必要がある。
単純点がなければ各点の局所長は4以上で、三重根なら6以上である。
非単純点間のグラフを孤立点と一辺ずつに分け、各位置の小行列式の長さと照合する。

## 検算

下を /tmp/planar.py に保存し、SymPy で python3 -P /tmp/planar.py を実行する。
最初の計算は u と v の外積を法とする。各単項式で u と v の添字を昇順に並べ替える操作は
二次小行列式の両項の交換の繰り返しである。次は P を階数1の一般形にして
Q の転置を DP と置き、全八成分の縮約を比較する。最後は必要不等式だけを検査する。

```python
from sympy import Matrix, symbols, expand
from itertools import product
u=Matrix(symbols('u:3'))
v=Matrix(symbols('v:3'))
e=Matrix(symbols('e:3'))
A=Matrix(3,3,symbols('a:9'))
B=Matrix(3,3,symbols('b:9'))
def bracket(x,y):
    return Matrix.hstack(e,x,y).det().expand()
def reduce_mod_wedge(x):
    # u_i v_j = u_j v_i for i>j
    from sympy import Poly
    t=Poly(x,*u,*v)
    rem=0
    for powers,c in t.terms():
        indices=[i%3 for i,m in enumerate(powers) for _ in range(m)]
        indices.sort()
        k=sum(powers[:3])
        for i,l in enumerate(indices):
            c*=u[l] if i<k else v[l]
        rem+=c
    return expand(rem)
G=bracket(A*u,v)+bracket(u,B*v)
assert reduce_mod_wedge(G-bracket(u,(B-A)*v))==0
F=bracket(u,(B-A)*u)
for i in range(3):
    assert reduce_mod_wedge(v[i]*F-u[i]*G)==0
print('moving wedge and 3 multipliers OK')
def mat(xs):return Matrix(2,2,xs)
P=mat(symbols('p:4'))
D=mat(symbols('d:4'))
Q=(D*P).T
X=mat(symbols('x:4'))
Y=mat(symbols('y:4'))
R=[expand(X[a,b]*P[c,d]+Y[a,b]*Q[c,d]-Y[b,c]*Q[d,a]-P[b,c]*X[d,a])
   for a,b,c,d in product(range(2),repeat=4)]
l=Matrix(symbols('l:2'))
r=Matrix(symbols('r:2'))
t=Matrix([r[1],-r[0]])
for a,b,d in product(range(2),repeat=3):
    lhs=sum(t[c]*R[8*a+4*b+2*c+d] for c in range(2))
    rhs=r[d]*(X[a,b]*l.dot(t)-(D*l)[a]*(Y*t)[b])
    assert expand(lhs.subs(dict(zip(P,l*r.T)))-rhs)==0
print('8 contractions of the fixed-edge equations OK')
for s in (1,2):
    possible=[]
    for d in range(1,5):
        j=s+(2*d if d==1 else 2*d-1)
        if s+d<=4 and j>=5:possible.append(d)
    assert possible==[4-s]
    print('simple points',s,'self length',possible)
```

```text
moving wedge and 3 multipliers OK
8 contractions of the fixed-edge equations OK
simple points 1 self length [3]
simple points 2 self length [2]
```
