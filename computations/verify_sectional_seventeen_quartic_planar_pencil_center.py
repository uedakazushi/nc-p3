"""Check the transverse valuation, residual-line pencil and endpoint degrees."""
from sympy import symbols, expand
s,u,r,t,d,l,m,n=symbols("s u r t d l m n")
F=s**4+u*s*s*l+u*u*s*m+u**3*n
rhs=d**3*(d*t**4+r*(t*t*l+r*t*m+r*r*n))
assert expand(F.subs({s:d*t,u:d*r})-rhs)==0
for a in range(1,8):
    for b in range(1,8):
        orders=(4*b,a+2*b,2*a)
        if a!=2*b:
            assert orders.count(min(orders))==1
assert 3 not in {a+b for a in (0,2) for b in (0,2)}
assert all((7-m)%4 for m in (0,1,2))
print("PASS: double transverse valuations, residual line and endpoint sheet budget")
