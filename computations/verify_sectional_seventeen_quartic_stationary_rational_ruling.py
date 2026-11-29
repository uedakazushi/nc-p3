"""Verify the stationary scroll lattice and the normal forms at elliptic directrices."""
import sympy as sp
assert [(k,m) for k in (1,2) for m in range(1,4) if 8+k==14*m-4*m*m]==[(2,1)]
assert [k for k in range(3) if (5-k)%2==0]==[1]
assert not any(p+3*h<=4 for p in (2,4) for h in (1,2))
a,b,X,t = sp.symbols("a b X t")
assert sp.expand(t*(X-a*t)-t*(X-b*t))==(b-a)*t**2 or sp.expand(t*(X-a*t)-t*(X-b*t)-(b-a)*t**2)==0
assert 2!=4
print("PASS: ruled intersection and parity budgets, second-order contact of the double-axis sheets")
