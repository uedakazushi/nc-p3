# 全有限窓の通常表示と中山作用素

[主原稿](../../sections/finite_torus_graded_fibres.tex)。[四窓の忘却](../../sections/four_window.tex)の逆向きの一移動を使う。左巡回を先に選んだ後は、文字を移す前の位置に倍率を指定する。[反転型の一移動](../../sections/finite_period_boundary.tex)と同じ規約である。共通点の F は [正側での計算](../../sections/torus_fiber_periods.tex)の右巡回の逆。

リポジトリ直下で次のブロックを PYTHONPATH=computations python3 -P - の標準入力に与える。Python 3 と SymPy を用いる。係数は有理関数体 Q(s) と Q(b) 上で扱い、共通点は有理数で代入する。中央二重では a=s²、s と a−1 が非零。単重みでは b と 1−b が非零。係数の復元には既存二正規形を使い、検査の新しい分母はこれらの単元の積に限る。点グラフが正次元となる値を本文の分類に含めない。

H は本文の R の四位置の倍率、P はその文字置換、X は S の十六次の線型持上げ。g は RS と SR の倍率の比を与える。four は最高倍率も掛けて一次中山を戻す。最後に共通点の F と曲線の S の作用を調べる。

```python
from verify_finite_torus_slices import sp,double_middle,rotate
from itertools import product
s=sp.Symbol('s')
a=s**2
h=a-1
w={q:sp.factor(v) for q,v in double_middle(a).items() if v}
K=range(4)
H=sp.Matrix([[1,1,a,a],[1,a,a,a**2],[1,a,1,a],[1,1,1,1]])
P=[3,2,1,0]
S=sp.Matrix([[a**3/h**2,s**7/h**2,a**4/h**2,-a**5/h**4],
             [h**2/a**3,h/s**3,-h/a**2,1],[h**2/a**3,h/s**3,-h/a**2,1],[-h**2/a**2,1/s,1,1]])
Q=[3,1,2,0]
for L,pi,n,c in [(H,P,0,a**2),(S,Q,1,1)]:
 for q,v in w.items():
    r=tuple(pi[i] for i in rotate(q,n))
    assert sp.cancel(v*sp.prod(L[i,q[i]] for i in K)-c*w[r])==0
g=sp.Matrix(4,4,lambda i,j:sp.factor((S[i,j]*H[(i-1)%4,Q[j]])/(H[i,j]*S[i,P[j]])))
from verify_simple_weight_torus import B,C,monomial_chart,solve_chart
def mat(L,P,n):
    m=sp.zeros(16)
    for i,j in product(K,K):m[4*((i-n)%4)+P[j],4*i+j]=L[i,j]
    return m
def four(X,c):
    return tuple(sp.factor(-c/x) for x in (X**4).diagonal()[:4])
R=mat(H,P,0)
X=mat(S,Q,1)
D=sp.diag(*([1,1,-1,1]*4))

c=-s**3/h**2
def lam(t,l):return sp.diag(*([t**i for i in l]*4))

def scalar(M):
    return (M-M[0,0]*sp.eye(M.rows)).applyfunc(sp.cancel).is_zero_matrix
def proj(M):
    return all(scalar(M[4*i:4*i+4,4*i:4*i+4]) for i in K) and all(
        M[i,j]==0 for i,j in product(range(16),repeat=2) if i//4!=j//4)
def same(x,y):return sp.cancel(x-y)==0
assert all(same(g[i,j]/g[i,0],c**[0,1,1,2][j]) for i,j in product(K,K))
assert proj(R**2)
assert (X**4-sp.eye(16)).applyfunc(sp.cancel).is_zero_matrix
assert R*D==lam(-1,[0,1,1,2])*D*R and X*D==D*X
for q in w: assert q.count(2)%2==0
for k in (0,1):
    for Y,v,tgt in [(D**k*X,1,(-1,)*4),(D**k*R*X,a**2,(c**2,1,1,1/c**2))]:
        assert (Y**4)[:4,:4].is_diagonal()
        assert all(same(x,y) for x,y in zip(four(Y,v),tgt))
print('0112',len(w),c,'ok')
main,line=solve_chart(monomial_chart()[0])
b=sp.Rational(1,2)
w0={q:sp.sympify(v).subs({B:b,C:1}) for q,v in main.items()}
L=sp.ones(4)
L[3,0]=b
L[2,0]=2
for q,v in w0.items():assert v*sp.prod(L[i,q[i]] for i in K)==w0[rotate(q,1)]
F=mat(L,[0,1,2,3],1)
A=sp.Matrix([[b**-2,b**-3,b**-4,b**-5],[b**3,b**2,b,1],[b**2,b**2,b,1],[b**2,b,1,1]])
X0=mat(A,P,1)
R0=F*X0.inv()

assert F**4==X0**4==sp.eye(16)
assert proj(R0**2) and proj(X0*F*X0.inv()*F.inv())
print('0123 intersection',len(w0),'ok')
b=B
A=sp.Matrix([[b**-2,b**-3,b**-4,b**-5],[b**3,b**2,b,1],[b**2,b**2,b,1],[b**2,b,1,1]])
for q,v in line.items():
    r=tuple(P[i] for i in rotate(q,1))
    assert sp.cancel(v*sp.prod(A[i,q[i]] for i in K)-line[r])==0
assert (mat(A,P,1)**4-sp.eye(16)).applyfunc(sp.cancel).is_zero_matrix
assert all(sp.cancel(v.subs(B,sp.Rational(1,2))-w0[q])==0 for q,v in line.items())
print('0123 curve',len(line),'ok')
```

```text
0112 28 -s**3/(s**2 - 1)**2 ok
0123 intersection 40 ok
0123 curve 40 ok
```
