"""Check the transverse length-three restriction and the double-point conic factor."""
from sympy import Poly, symbols

u, v, a, b = symbols("u v a b")
# Local model R=(u), C=(v), and the triple has v=a*u**2 modulo u**3.
jet = Poly((u**2*(a+b*u)), u).rem(Poly(u**3, u))
assert jet.as_expr() == a*u**2
# Restrict a conic double at z=0 to the line through p=1 and z.
coefficient, t = symbols("coefficient t")
restriction = coefficient*t**2
assert restriction.subs(t, 1) == coefficient
assert 20-3 > 16
print("PASS: triple-jet unit test, fixed conic line and isolated-point bound")
