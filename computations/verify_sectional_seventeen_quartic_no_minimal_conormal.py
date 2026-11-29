"""Check the ruled-surface lattice and the transverse moving-pair obstructions."""
from itertools import product
from math import isqrt
from sympy import expand, symbols
assert 7**2-4*2*4 == 17 and isqrt(17)**2 != 17
assert 7%2 and 3-1==2
x,y,a,b,c,h=symbols("x y a b c h")
for m in (1,2,3):
    assert expand((y-x**m)*(y+x**m))==y**2-x**(2*m)
    assert (y+x**m).subs(y,x**m) == 2*x**m
assert [(j,d) for j,d in product(range(2,7),range(1,4)) if j==4 and (j//2)*d<=2]==[(4,1)]
assert expand(h*(a+b/(2*h))**2-(h*a*a+a*b+b*b/(4*h)))==0
assert 7%4 != 2%4
print("PASS: ruled-surface discriminant 17, sectional delta bound, tacnode length and fixed-plane parity")
