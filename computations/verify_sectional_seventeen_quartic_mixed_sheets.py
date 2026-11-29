"""Verify the cubic evaluation and the two-jet obstruction symbolically."""
from sympy import Matrix, expand, symbols

# Basis of ker(d): p, v1, v2. At a rank-one mark N = w*w.T,
# a restricted to this subspace is a scalar multiple of w there.
wp, w1, w2, scale = symbols("wp w1 w2 scale")
values = Matrix([wp, w1, w2])
restricted = values * values.T
a = scale * values
assert expand(a[2]*restricted[0,1] - a[0]*restricted[2,1]) == 0

tau, h2, g1, g2, c, au, du, av, dv = symbols("tau h2 g1 g2 c au du av dv")
h = h2*tau**2
g = g1*tau + g2*tau**2
polar = c*h**2 + h*(tau*au + tau**2*av) + g*(tau*du + tau**2*dv)
assert expand(polar).coeff(tau, 2) == g1*du
print("PASS: marked cubic and moving-sheet second-order polar coefficient")
