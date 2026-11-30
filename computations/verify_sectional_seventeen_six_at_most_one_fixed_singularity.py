"""Check the exceptional multiplicity shift and the degree-two restriction."""
from itertools import product
import sympy as sp

r,t = sp.symbols("r t")
# Monomial x^i z^j on the simple base blowup x=r, z=r*t,
# after removal of the fixed exceptional copy.
for i,j in product(range(5),repeat=2):
    if 0 < i+j <= 4:
        pull = sp.expand(r**i*(r*t)**j/r)
        assert pull.as_poly(r).degree() == i+j-1
        assert (pull.subs(r,0)==0 and sp.diff(pull,r).subs(r,0)==0) == (i+j>=3)
coeff = sp.symbols("a:3")
restriction = sum(coeff[i]*t**i for i in range(3))
jets = [sp.diff(restriction,t,k).subs(t,0) for k in range(3)]
assert sp.linear_eq_to_matrix(jets,coeff)[0].det() == 2
print("PASS: simple exceptional shift, vanishing normal differential and three jets on a conic fiber")
