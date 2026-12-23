# 十七成分と交叉の定義体

[主原稿](../../sections/component_fields.tex)。[楕円型の証明](../../sections/intrinsic_elliptic_splits.tex)の法109の下界を、両符号で独立に有理数演算により再計算する。関係の係数は $a+bq$ とし $q^2+cq+1=0$ の正則表現によって行列を二倍の大きさにする。有理階数は二倍、核の自由座標は二列一組となる。三次交差の一本を取り、中心文字を交代挿入し、二つの隣接切断の左右核、接空間を切る200式と基底変更の64方向を全て計算する。二次体での行列の最大階数を証明するための良い素数の選択は不要。非分裂への変形と軌道の尽性は本文の証明を使う。

位数三の三関係の消滅、体別の個数の算術、通常量子多項式の第四辺が入力と異なる例も検算する。九切断の全多項式の展開は含まない。[楕円型の開座標と比較](elliptic-charts.md)も参照。
以下を /tmp/qc97.py として、リポジトリ直下で `PYTHONPATH=computations python3 -P /tmp/qc97.py` を実行する。依存は SymPy と python-flint。

```python
from flint import fmpq_mat
from itertools import product
from sympy import symbols, rem, expand, Rational
x,y,q=symbols('x y q')
z=(y+(1+2*q)/2)/(x+1)
v=z.subs(x,q*x)
for a in (q*x-q*x,(x+1)*z-(q*x+1)*v,z*v-q**2*x-1+q*(q*v-z)):
    b=a.together().as_numer_denom()[0]
    assert rem(rem(expand(b),y**2-x**3-Rational(1,4),y),q**2+q+1,q)==0
def quo(M,n,syzygy=False):
    M=list(M)
    A=fmpq_mat(2*len(M),2*n)
    for i,row in enumerate(M):
        for j,(a,b) in row.items():
            A[2*i,2*j]=a
            A[2*i+1,2*j]=b
            A[2*i,2*j+1]=-b
            A[2*i+1,2*j+1]=a-c*b
    if not syzygy:
        r=A.rank()
        assert r%2==0
        return r//2
    B,r=A.rref()
    p=[next(j for j in range(2*n) if B[i,j]) for i in range(r)]
    assert p[::2]==[j-1 for j in p[1::2]] and all(j%2==0 for j in p[::2])
    ans=[]
    for j in range(0,2*n,2):
        if j not in p:
            w={j//2:(1,0)}
            for i in range(0,r,2):
                if B[i,j] or B[i+1,j]:
                    w[p[i]//2]=(-B[i,j],-B[i+1,j])
            ans.append(w)
    return ans
def mul(u,v):
    a,b=u
    d,e=v
    return (a*d-b*e,a*e+b*d-c*b*e)
def neg(u):
    return (-u[0],-u[1])
def check(R,conjugate=False):
    if not conjugate:
        check([{j:(a-c*b,-b) for j,(a,b) in r.items()} for r in R],True)
    M=[{} for _ in range(27)]
    for j,w in enumerate(R):
        for i,a in w.items():
            for k in range(3):
                M[3*i+k][3*j+k]=a
                M[9*k+i][9+3*j+k]=neg(a)
    h,=quo(M,18,True)
    def cubic(row):
        b=d=0
        for j,a in row.items():
            if j<9 and j in h:
                u,v=mul(a,h[j])
                b,d=b+u,d+v
        return b,d
    W={}
    for t,row in zip(product(range(3),repeat=3),M):
        a=cubic(row)
        if any(a):
            for i in range(4):
                W[t[:i]+(3,)+t[i:]]=a if i%2==0 else neg(a)
    J=list(product(range(4),repeat=4))
    ix={w:i for i,w in enumerate(J)}
    tests=[]
    for s in (0,1):
        def slot(i,j):
            w=divmod(i,4)+divmod(j,4)
            return w[-s:]+w[:-s]
        def ker(left):
            A=[{j:W[w] for j in range(16) if (w:=(slot(j,i) if left else slot(i,j))) in W} for i in range(16)]
            K=quo(A,16,True)
            assert len(K)==10
            return K
        for u,v in product(ker(True),ker(False)):
            tests.append({ix[slot(i,j)]:mul(a,b) for i,a in u.items() for j,b in v.items()})
    G=[{ix[w[:i]+(k,)+w[i+1:]]:a for w,a in W.items() if w[i]==j} for i,j,k in product(range(4),repeat=3)]
    ranks=quo(tests,256),quo(G,256)
    print(4-c,conjugate,ranks)
    assert ranks==(195+c,60)
one,m,t,u=(1,0),(-1,0),(0,1),(0,-1)
c=1
check([{1:one,3:u},{5:u,6:one,2:m,7:(-1,-1)},
       {8:one,3:(1,1),0:m,2:(-1,-1),6:u}])
c=0
check([{4:one,0:m},{5:t,7:one},{1:t,3:u,8:one}])
def counts(total):
    return [total-4+(2 if u else 1)+(2 if v else 1) for u,v in product((0,1),repeat=2)]
for n in (17,64,53,61):
    print(n,counts(n))
from verify_positive_rank_recognition import skew
import sympy as sp
W=skew([[2,3,5,7],[1,1,11,13],[1,1,1,17],[1]*4])
V=range(4)
R=[]
w=W
for i in V:
    R.append(sp.Matrix.hstack(*w.columnspace()))
    w=sp.Matrix(16,16,[w[4*l+a,4*j+k] for a,j,k,l in product(V,repeat=4)])
assert w==W
A=W.reshape(4,64)
B=sp.Matrix(4,64,[W[4*j+k,4*l+i] for i,j,k,l in product(V,repeat=4)])
cols=B.rref()[1]
D=A[:,cols]*B[:,cols].inv()
assert D*B==A and D.det()
def same(u,v):
    return u.rank()==v.rank()==u.row_join(v).rank()==6
assert same(R[0],R[1]) and same(R[1],R[2]) and not same(R[2],R[3])
assert same(sp.kronecker_product(sp.eye(4),D)*R[2],R[3])
assert same(sp.kronecker_product(D,sp.eye(4))*R[3],R[0])
print('boundary shift',D)
```

```text
3 True (196, 60)
3 False (196, 60)
4 True (195, 60)
4 False (195, 60)
17 [15, 16, 16, 17]
64 [62, 63, 63, 64]
53 [51, 52, 52, 53]
61 [59, 60, 60, 61]
boundary shift Matrix([[-1/105, 0, 0, 0], [0, -3/143, 0, 0], [0, 0, -55/17, 0], [0, 0, 0, -1547]])
```
