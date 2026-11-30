"""Check the directed center budget and the polar quartic along a pencil plane."""
from itertools import product
import sympy as sp

for subtracted, other in product((0,1), range(4)):
    degree = 2 + other - subtracted
    if degree <= 1:
        assert (subtracted, other, degree) == (1,0,1)
r,t,u,v,k = sp.symbols("r t u v k")
coeffs = sp.symbols("a:3 b:3 c:7")
a,b,c = coeffs[:3],coeffs[3:6],coeffs[6:]
binary = (r*r,r*t,t*t)
A = sum(x*y for x,y in zip(a,binary))
B = sum(x*y for x,y in zip(b,binary))
C = sum(x*y for x,y in zip(c,(r*u,r*v,t*u,t*v,*binary)))
quartic = sp.Poly(A*C-B**2,r,t)
assert min(sum(monomial) for monomial in quartic.monoms()) >= 3
section = sp.cancel(quartic.as_expr().subs(t,k*r)/r**3)
assert sp.Poly(section,r,u,v).total_degree() == 1
print("PASS: directional center balance and the triple-line polar quartic")
