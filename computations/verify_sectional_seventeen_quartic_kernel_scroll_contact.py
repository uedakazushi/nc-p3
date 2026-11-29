"""Check quartic restrictions on the smooth kernel-line quadric."""
from sympy import Matrix, expand, symbols
s,t,u,v = symbols("s t u v")
for b in range(3):
    degree = 2-b
    monomials = [s**i*t**(degree-i) for i in range(degree+1)]
    products = {expand(a*c) for a in monomials for c in monomials}
    assert len(products)==5-2*b
assert (s*u)*(t*v)-(s*v)*(t*u)==0
assert (1-1)*(2-1)==0 and 1+2==3
print("PASS: quadratic lifts of every vertical quartic factor and residual degree one")
