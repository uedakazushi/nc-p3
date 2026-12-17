# 一固定点の二次判定と例外族

[主原稿](../../sections/fixed_point_jets.tex)。[一固定点の微分](fixed-point-detector.md)の制限階数を外す。固定部分が有限なら他点の接次元も問わない。検査点は純曲線上に取る。接次元三では全グラフの局所環を使う。固定部分が正次元で純部分上に接次元三の点がある場合は適用範囲外。

Python 3 と SymPy で下をそのまま実行する。有理数上の多項式恒等式と商環で検査し、三直線は r³+1、三次対称群の対角作用は r³−1 で全根を扱う。二次までの反復では 1+uv の逆元を 1−uv に置き換えた。四次式の消去では a≠0 とし、三重根の逆向きでは b≠0 も条件から従う。a=0 の二つの二次式は本文で別に扱う。

```python
import sympy as s
x,y,z,t,a,b,c,r,h=s.symbols('x y z t a b c r h')
M=s.Matrix([[x,-z,y],[z,y,-x],[-y,x,0]])
assert M.det()==x**3+y**3
assert [M.minor(i,i) for i in range(3)]==[x**2,y**2,x*y+z**2]
assert all(s.rem(v,r**3+1,r)==0 for v in M.subs({x:1,y:r})*s.Matrix([1,r,z+r**2]))
u,v=x,y
for _ in range(4):
    # Exact step, truncated after degree two by simultaneous scaling
    den=1+u*v
    def jet(p):
        f=s.expand(p*(2-den)).subs({x:h*x,y:h*y})
        return s.expand(s.rem(f,h**3,h).subs(h,1))
    u,v=jet(u-v*v),jet(v+u*u)
assert (u,v)==(x-4*y**2,y+4*x**2)
print('determinant, minors, branch and fourfold jet',u,v)
phi=(x**3+y**3)/3-t*z**2/2-a*t*x*y-t**2*(b*x+c*y)
for X,Y,Z,B,C in [(r*x,r**2*y,z,r*b,r**2*c),(y,x,-z,c,b)]:
    D=phi.subs({x:X,y:Y,z:Z},simultaneous=True)-phi.subs({b:B,c:C},simultaneous=True)
    assert s.rem(D,r**3-1,r)==0
    assert s.rem(s.Matrix([X,Y,Z]).jacobian([x,y,z]).det()-1,r**3-1,r)==0
print('two generators preserve the alternating part and transform the potential')
P=(x*x-b)**2-a**3*x-a*a*c
Q=256*(b*c)**2-256*a*a*(b**3+c**3)+288*a**4*b*c-27*a**8
assert s.expand(s.discriminant(P,x)-a**4*Q)==0
T={b:3*r*r,c:12*r**4/a**2}
for f in [P-(x-r)**3*(x+3*r),64*b**3-27*a**6,64*c**3-27*a**6,16*b*c-9*a**4]:
    assert s.rem(s.cancel(f.subs(T)),8*r**3+a**3,r)==0
for f in [b-3*r*r,8*r**3+a**3,a**2*c-12*r**4]:
    num=s.fraction(s.cancel(f.subs({r:-3*a**3/(8*b),c:9*a**4/(16*b)})))[0]
    assert s.rem(num,64*b**3-27*a**6,b)==0
print('quartic discriminant and both directions for triple roots')
```

```text
determinant, minors, branch and fourfold jet x - 4*y**2 4*x**2 + y
two generators preserve the alternating part and transform the potential
quartic discriminant and both directions for triple roots
```
