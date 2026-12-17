# 一つの形式解からの全成分判定

[主原稿](../../sections/edge_single_arc_norm.tex)。[一辺の座標とノルム](../../sections/edge_component_norms.tex)と[一般点での滑らかさ](../../sections/local_component_test.tex)を使う。成分を一つずつ独立に処理できる。候補を通る成分名は接次元と一般の二枠軌道次元で決め、同じ組の開軌道だけ既知の代表と比較する。各成分の次数を事前に仮定しない。全成分の式をここで展開したわけではない。

次は節点三次曲線 y²=x(x−1)² を用いた Python 3 と SymPy の検算。滑らかな原点で y=t とする。この射影は有限で次数3、原点の分岐もない。線型形式 Ax+By の A,B は独立であり、候補探索ではまず x で解いてから可逆な一次変換で戻す。この例では次数1と2でも指定精度で解が一意に見える。いずれも微分して戻した座標が曲線上にない。次数3では逆代入に成功し、滑らかな点・節点・外点で重複度が順に1、2、0となる。一般の成分では原稿の通り射影の係数も方向も独立に取る。

```python
import sympy as s
t,Y,A,B=s.symbols('t Y A B')
# Translate neither coordinate. The node is (1,0).
X=0
for i in range(1,10):
    X-=s.expand(X*(X-1)**2-t**2).coeff(t,i)*t**i
def trunc(n):
    mons=[t**i*Y**(j-i) for j in range(n+1) for i in range(j+1)]
    values=[s.expand(h.subs(Y,X)) for h in mons]
    rows=s.Matrix([[h.coeff(t,i) for h in values] for i in range(n*n+1)])
    ker=rows.nullspace()
    print(n,len(ker))
    if len(ker)!=1:return
    h=s.expand(sum(u*v for u,v in zip(mons,ker[0])))
    if h.coeff(Y,n)==0:return
    h=h/h.coeff(Y,n)
    F=s.cancel(A**n*h.subs(Y,(Y-B*t)/A))
    assert F.subs({Y:0,t:0})==0 and F.diff(Y).subs({Y:0,t:0})!=0
    R=s.Poly(F,Y,domain=s.QQ.frac_field(A,B,t))
    inv=R.diff().invert(R)
    x,y=[(-s.Poly(F.diff(c),Y,domain=R.domain)*inv)%R for c in [A,B]]
    Z=s.Poly(Y,Y,domain=R.domain)
    assert ((x*A+y*B-Z)%R).is_zero and ((y-t)%R).is_zero
    ok=((x*(x-1)**2-y**2)%R).is_zero
    print('geometric check',ok)
    assert ok==(n==3)
    if ok:
        assert s.expand(F-(Y-B*t)*(Y-B*t-A)**2+A**3*t**2)==0
        for u,v in [(0,0),(1,0),(2,0)]:
            H=s.Poly(F.subs(t,v).subs(Y,Y+A*u+B*v),Y)
            print((u,v),min(i[0] for i in H.monoms()))
for n in [1,2,3]:trunc(n)
```

```text
1 1
geometric check False
2 1
geometric check False
3 1
geometric check True
(0, 0) 1
(1, 0) 2
(2, 0) 0
```
