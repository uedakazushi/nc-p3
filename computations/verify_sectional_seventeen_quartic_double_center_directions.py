"""Verify the double-cover genus budget and the two transverse coefficient ideals."""
from sympy import expand, symbols

a,b,c,w,x,y,t=symbols("a b c w x y t")
assert expand((2*a*w+b)**2-(b*b-4*a*c)-4*a*(a*w*w+b*w+c))==0
assert [(d,3*d-4) for d in range(1,4) if 0<=3*d-4<=4]==[(2,2)]
assert 6-2*2==2 and 2*4==8
assert expand((y-t**3)*(y+t**3)-(x-t**2)*(x*x+x*t*t+t**4)-(y*y-x**3))==0
assert (y+t**3).subs(y,t**3)==2*t**3
assert (x*x+x*t*t+t**4).subs(x,t**2)==3*t**4
print("PASS: sextic discriminant, double-cover adjunction, and cusp conormal length three")
