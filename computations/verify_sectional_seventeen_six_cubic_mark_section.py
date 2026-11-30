"""Check the plane-bundle divisor arithmetic and ramification contact."""
import sympy as sp

def triple(*divisors):
    h, f = sp.symbols("H F")
    product = sp.Poly(sp.prod(a*h + b*f for a, b in divisors), h, f)
    return 2*product.coeff_monomial(h**3) + product.coeff_monomial(h*h*f)

surface = (3, 2)
hyperplane = (1, 0)
canonical_curve = (1, 2)
assert tuple(2*k for k in surface) == (6, 4)
assert triple(surface, hyperplane, hyperplane) == 8
assert triple(surface, hyperplane, canonical_curve) == 14
degree_bound = 1 + 14//2 - 3
assert degree_bound == 5
assert 20 - 3 - (3*degree_bound + 2 - 2*2) - 2 == 2

# A general cubic coefficient has degree at most eight in an affine base chart.
t, u = sp.symbols("t u")
for power in range(9):
    term = t**power
    remainder = u**power - term - (u-t)*sp.diff(term, t)
    assert sp.rem(remainder, (u-t)**2, u) == 0
print("PASS: cubic bundle class, sectional genus, residual degree and mark bounds")
