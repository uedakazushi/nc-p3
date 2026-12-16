# 六次の局所生成と七次の検出

両側の点ファイバー条件を満たす標準有限Frobenius窓で、点グラフが一次元の場合に使う。
[一次係数の関係](../../sections/septic_linear_syzygy.tex)で七次を分ける。
[六次の局所生成](../../sections/sextic_cubic_generation.tex)では、前点を三関係で解いた残りが局所イデアル I を生成する。
四次の完全対合で得た三つの式を、極大イデアル m と I の積を法として読む。
最後の行が I、最後の列が m に入る基底では、右下以外の寄与が消える。
台が一本の直線でも、重複込みの部分曲線で係数を取る。被約点の値だけでは生成を結論できない。

平面の和では[平面三次の中心表示](../../sections/plane_cubic_mark_normality.tex)で平面切断に余分な長さがない。
二次錐は三超平面と同値、滑らかな二次曲面では型 (2,4) を唯一の候補として局所生成と比較する。
[三割線の条件](../../sections/quintic_septic_connection.tex)は滑らかな点を一つ固定する。
長さ二の有効Cartier因子上で余法加群が自由になるので、他の特異点の埋込み次元を制限しない。

## 検算

以下は任意の行列係数、次数六の全ての型、射影三空間二つの積のChow環に関する恒等式である。
最後の二つの積は七次の判定で一次係数の関係が階数四、階数三の場合を順に表す。
幾何学的な生成、正則列性、グラフ条件は本文で証明する。

~~~sh
python3 - <<'PY'
from sympy import Matrix, Poly, symbols, expand, binomial
a,b,c,d,u,v,r,s,t,h,k,x,y,z=symbols('a b c d u v r s t h k x y z')
# h marks I and k marks m in the two off-diagonal entries of the last column.
D=Matrix([[a,b,k*u],[c,d,k*v],[h*r,h*s,h*t]]).det()
assert expand(D-h*t*(a*d-b*c)-h*k*(u*(c*s-d*r)+v*(b*r-a*s)))==0
assert [(i,6-i) for i in range(4) if (i-1)*(5-i)==3]==[(2,4)]
assert (2*3*(2+3-4))//2+1==4
assert 0+(0-3)==-3 and 1-3==-2
# H(0)=1, H(n)=6n-2 for n>=1.
assert expand((1-z)**4+6*z*(1-z)**2-2*z*(1-z)**3)==1-4*z**3+3*z**4
def chow(f):
    return sum(c*x**i*y**j for (i,j),c in Poly(f,x,y,domain='ZZ').terms() if i<4 and j<4)
assert chow(sum(binomial(6,i)*(x+y)**i*(-2*x-y)**(5-i) for i in range(6)))==7*x**2*y**3+6*x**3*y**2
F=expand(((2*x+y)**2+(x+2*y)**2-3*(x+y)**2)/2)
assert F==x**2+x*y+y**2
assert chow(F*(x+y)**3)==7*x**2*y**3+7*x**3*y**2
print("Sextic and septic identities verified")
PY
~~~
