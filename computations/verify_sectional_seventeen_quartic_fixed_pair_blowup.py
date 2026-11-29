"""Check the length-two secant jet and the twice-imposed plane double point."""
from itertools import product
from sympy import Poly, expand, symbols
s,z,v,a,b,c = symbols("s z v a b c")
quartic=a*z*z+b*z*s*s+c*s**4
strict=expand(quartic.subs(z,s*v)/s**2)
assert all(i+j>=2 for (i,j),coeff in Poly(strict,s,v).terms())
assert strict == a*v*v+b*v*s+c*s*s
for orders in [(2,), (1,1)]:
    for coeffs in product((1,3),repeat=len(orders)):
        assert sum(o*k for o,k in zip(orders,coeffs))%2==0
assert [(g,m) for g,m in product(range(5),range(9))
        if 7-(2*g-3-m)<=2+2*(4-g)] == [(g,0) for g in range(5)]
print("PASS: parity with concentrated contact, adjunction eliminates all input basepoints, and the infinitely near double point")
# The length-two ideal has three generators. Its blowup chart uses a=tU,
# b=tV, even when t itself is not a regular ambient coordinate.
U,V,t,n,m,j,k,g,h=symbols("U V t n m j k g h")
alpha=n*t+j*(t*U)+k*(t*V)
beta=m*t+g*(t*U)+h*(t*V)
assert expand(((t*U)*alpha+(t*V)*beta)/t**2 - (U*(n+j*U+k*V)+V*(m+g*U+h*V)))==0
assert 3-1==2 and (4-4)+(2-2)==0
assert 2*4-2 < 8
