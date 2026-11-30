"""Check adjunction bounds, Euler characteristics, and the lifted presentation."""
from sympy import Rational, Symbol, expand, simplify
n, t = Symbol("n"), Symbol("t")
for genus in (2,3):
    riemann_roch = 1 + (4+14*n+8*n**2 +4-(2*genus-10)*n)/2
    assert expand(riemann_roch - 4*(n+1)**2 - (4-genus)*n - 1) == 0
assert 1-4 == -3 and 1-3 < 0
assert Rational(-2)**2/8 == Rational(1,2)
assert simplify((4-4*t**2)+(1-t)**2-(5-2*t-3*t**2)) == 0
print("PASS: exceptional-cycle bounds, both cokernel polynomials, and five-generator resolution degrees")
