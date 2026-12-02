#!/usr/bin/env python3
"""Exact coefficient checks for the genus-two cubic-cone descent chart.

The geometric hypotheses, descent and Picard injectivity are proved in the
manuscript.  This script checks the coordinate formulas, including the
cuspidal flex chart; it does not certify a window or an AS algebra.
"""

import sympy as s

t, U, V = s.symbols("t U V")
r, lam, tau = s.symbols("r lam tau", nonzero=True)
a, b, d = s.symbols("a b d")

# Nodal direction (1+t^3,t,t^2), kernel c=t-r.  The same old point has
# U_infinity=-r*U_zero, with V fixed.  The two quadratic columns glue by lam.
at_zero = lam*r**2*a*U**2 - lam*r*b*U*V + lam*d*V**2
at_infinity = a*(-r*U)**2 + b*(-r*U)*V + d*V**2
assert s.expand(at_zero-lam*at_infinity) == 0
vertex = -lam*r**2
partner = lam/r
assert s.simplify(r**3*partner/vertex + 1) == 0
assert s.simplify(partner-vertex-lam*(r**3+1)/r) == 0
assert s.simplify(vertex-r+r*(lam*r+1)) == 0

# Cuspidal direction (1,t^2,t^3), finite double-centre parameter r.
# Keeping the old ruling coordinate fixed gives dU/dt=U/r at t=0.
F = (a*(1+(tau-2/r)*t)*U**2
     + (b+(tau-1/r)*b*t)*U*V + (d+tau*d*t)*V**2)
old_derivative = s.diff(F,t).subs(t,0) + U/r*s.diff(F.subs(t,0),U)
assert s.simplify(old_derivative-tau*F.subs(t,0)) == 0
vertex_inverse = 2/r-tau
partner_inverse = -tau-1/r
assert s.simplify(3/r+partner_inverse-vertex_inverse) == 0
assert s.simplify(partner_inverse-vertex_inverse) == -3/r
assert s.simplify(1+(tau-2/r)*r) == r*tau-1

# Cuspidal flex b0=infinity: c=s=1 in this affine chart.  Here U is fixed.
flex_F = (1+tau*t)*(a*U**2+b*U*V+d*V**2)
assert s.expand(s.diff(flex_F,t).subs(t,0)-tau*flex_F.subs(t,0)) == 0
assert s.simplify((1+tau*t).subs(t,-1/tau)) == 0

print("PASS: nodal descent and partner formulas for arbitrary nonzero r, lambda.")
print("PASS: cuspidal finite and flex charts, including projective first jets.")
print("SCOPE: symbolic coordinate identities only; geometric existence is not tested.")
