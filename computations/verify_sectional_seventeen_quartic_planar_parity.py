"""Verify the even-plane-cut intersection budgets and the two tangents through a point."""
from sympy import discriminant, expand, symbols
t,x,y=symbols("t x y")
assert expand(discriminant(t*t-2*x*t+y,t)-4*(x*x-y))==0
assert not any(2+2*k==7 for k in range(4))
assert not any(n>=2 and (7-n)%2==0 for n in range(3))
possible = [n for n in range(1,5) if (7-n)%4==0]
assert possible==[3] and 2*possible[0]>4
print("PASS: tangent incidence, odd septic cut and competing sheet budgets")
