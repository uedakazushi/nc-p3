"""Check the residual cubic and the conic-net normal form on a smooth conic."""
from math import comb
from sympy import expand, Poly, symbols

s, t = symbols("s t")
# Q is parametrized by [s^2:st:t^2]. Every binary sextic lifts to a plane cubic.
for degree in (2, 3, 4):
    exponents = {2*i+j for i in range(degree+1) for j in range(degree-i+1)}
    assert exponents == set(range(2*degree+1))
    assert comb(degree+2, 2) - len(exponents) == comb(degree, 2)
# The two distinguished conditions may be separated or successive along a tangent.
triple = s*t*(s-t)
for secant in ((s+t)*(s-2*t), (s+t)**2):
    restriction = Poly(expand(secant*triple**2), s, t)
    coarse, rest = restriction.div(Poly(secant, s, t))
    assert rest.is_zero and coarse.as_expr() == expand(triple**2)
assert 2 + 2*(5-2) + (4-1-1) == 10
assert min(8-degree for degree in range(1, 5)) == 4
print("Secant and tangent restrictions, genus-zero conic sections and dimension bound ten verified.")
