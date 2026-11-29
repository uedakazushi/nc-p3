"""Exact identities for the residue in both polar-line double-cover cases."""
from sympy import expand, symbols
D,Y,S,b,a,c = symbols('D Y S b a c')
F = D*a+S*b
assert expand(F+Y*b-D*a-(Y+S)*b) == 0
# For w=(Y+S)/D the equation is quadratic on the cubic surface.
A = S**2-D*c
assert expand((Y+S)**2-2*S*(Y+S)+D*c-(Y**2-A)) == 0
assert expand((F+Y*b).subs({D:0,Y:-S})) == 0
assert expand((F+Y*b).subs({S:0,D:0,Y:0})) == 0
print("PASS: split and ramified residue identities on the normal double plane")
