# Stafford表示の二捩れの印

[主原稿](../../sections/stafford_elliptic_marks.tex)。幾何学的な証明では[非退化Sklyanin](../../sections/sklyanin_four_inputs.tex)の点対応、八関係、四捩れ群の作用、曲線側からの実現を使う。点の双対作用を先に定め、関係の第二位置に逆を作用させる。固定as4の係数変換はこの論証には要らない。通常成分の閉包の境界については[通常像の帰着](../../sections/terminal_image_reductions.tex)の閉逆像の議論が別に必要である。

以下は Python 3、SymPy で実行する。係数体は $\mathbb Q(a,b)$、$c=-(a+b)/(1+ab)$ であり、$1+ab=0$ なら $a+b=0$ より $a^2=1$ となり対象外である。行選択は有理関数体上で行い、約分後の式を全列に代入する。残る分母は $a,b,1-b,1+ab$ の積の因子だけである。巡回表の行空間の包含は有理関数体で検査し、全域で単元である二次小行列式により特殊化する。最後の二つの等式は係数曲面の関係式で分子を割る。分母が消える境界は主原稿の別の証明を使う。

```python
import sympy as s
from itertools import product
a,b=s.symbols('a b')
c=-(a+b)/(1+a*b)
l=(1+a)/(1-b)
m=(1+a*b)/(1-b)
P=[0,a,b,c]
R=[{(0,0):-1,(1,1):1,(2,2):1,(3,3):1},{(1,1):1,(2,2):l,(3,3):m}]
for i,j,k in [(1,2,3),(2,3,1),(3,1,2)]:R.extend([{(0,i):1,(i,0):-1,(j,k):-P[i],(k,j):-P[i]},{(0,i):1,(i,0):1,(j,k):-1,(k,j):1}])
def rows(g):
 W=[(x,y,x^y^g) for x,y in product(range(4),repeat=2)]
 M=s.Matrix([[f.get((x,y),0) for x,y,z in W] for f in R]+[[f.get((y,z),0) for x,y,z in W] for f in R])
 return W,M
for i in range(4):
    W,M=rows(i^3)
    S=M[:6,:].col_join(M[8:14,:]).T
    J=range(11)
    D=S[:,J]
    I=D.T.rref()[1]
    t=(-1 if i in [0,3] else 1)
    E=M[6:8,:].T-M[14:,:].T*s.diag(t,-t)
    X=(D[I,:].inv(method='DM')*E[I,:]).applyfunc(s.factor)
    assert (D*X-E).applyfunc(s.cancel).is_zero_matrix
    d=s.factor(s.lcm([s.denom(z) for z in X]))
    assert s.cancel(a*b*(1+a*b)/d).is_polynomial(a,b)
    print('normal',i,d)
T={}
for key,z in zip('0000 1111 2222 3333 0011 0022 1133 2233 0101 0202 1313 2323 0132 0231'.split(),
    [-(1+a*b)/(a*b),-(a+b)/a,-(a+b)/b,-1-a*b,(1+a)/a,(b-1)/b,b-1,-1-a,(a-1)/a,(b+1)/b,b+1,1-a,2,-2]):
    v=tuple(map(int,key))
    for j in range(4):T[v[j:]+v[:j]]=z
for g in range(4):
    L=[(x,x^g) for x in range(4)]
    M=s.Matrix([[T.get(v+w,0) for w in L] for v in L])
    if g==3:
        assert M.is_zero_matrix
        continue
    N=s.Matrix([[r.get(v,0) for v in L] for r in R[2*g:2*g+2]])
    assert M.col_join(N).rank()==2
    assert s.factor(N[:,(0,g or 1)].det())!=0
    h=s.factor(M[:2,:2].det())
    assert s.cancel(h-[(b-1)**2/(a*b),-4/a,(1+b)**2/b][g])==0
    print('middle',g,h,s.factor(N[:,(0,g or 1)].det()))
for x,y in product(range(4),repeat=2):
    if x^y!=3:assert (x,y,y,x) in T
print('PASS')
m,n,r=s.symbols('m n r')
f=(1-m*m)*(m*m-r*r)+m*m*n*n
for t in [r,-r]:
    z=(m+n+t/m)/(1+t)
    y=(z+1)/(z-1)
    assert s.rem(s.cancel(y-(m+1)*(m+t)/(m*n)).as_numer_denom()[0],f,n)==0
print('inverse PASS')
```

```text
normal 0 a*b + 1
normal 1 b*(a*b + 1)
normal 2 a*(a*b + 1)
normal 3 a*b*(a*b + 1)
middle 0 (b - 1)**2/(a*b) -1
middle 1 -4/a 2
middle 2 (b + 1)**2/b 2
PASS
inverse PASS
```
