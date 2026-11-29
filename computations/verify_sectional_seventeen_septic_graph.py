"""Hilbert polynomials of sectional septics and their residual degree-two curves."""
from sympy import symbols, expand

t = symbols("t")
assert expand((t+1)**2-(t-2)*(t-3)) == 7*t-5
assert [(a, (a-1)*(6-a)) for a in range(1,4) if (a-1)*(6-a)>=4] == [(2,4),(3,6)]
for residual_genus in (-1,0):
    # I_(J/Y) = omega_C(-2).  The complete intersection Y has genus ten.
    canonical_euler = 2*(t-2)+residual_genus-1
    assert expand(9*t-9-canonical_euler) == 7*t+1-(5+residual_genus)
assert [s for s in (4,5,6) if 2*6-2+7*(4-s)>=8] == [4]
assert 7+1-4 == 4 and 8+1-4 == 5 and 3*7+1-4 == 18
assert (2*4-7,2*4-1) == (1,7)
print("PASS: septic Hilbert polynomials, quadric classes, liaison genera and adjunction degrees")
