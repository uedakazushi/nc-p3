#!/usr/bin/env python3
"""Exact local identities for the coincident-base residue obstruction.

2026-12-03 / v1.  The divisor support and curve-duality arguments are in
sectional_seventeen_cubic_cone_genus_two_joint_coincident_residue.tex.
This checks local identities, not a formal verification of that proof.
"""
import sympy as s

u, alpha, beta, p, b = s.symbols('u alpha beta p b')
q = (u-alpha)*(u-beta)
trace = 1/((p*alpha+b)*(alpha-beta)) + 1/((p*beta+b)*(beta-alpha))
assert s.cancel(trace + p/((p*alpha+b)*(p*beta+b))) == 0
K = s.QQ.frac_field(alpha,beta,p,b)
inv = s.invert(s.Poly(p*u+b,u,domain=K), s.Poly(q,u,domain=K))
assert s.cancel(inv.nth(1)-trace) == 0
print('PASS distinct roots: residue trace=-p/((p*alpha+b)(p*beta+b))')

c,D,S0,S1,g0,g1 = s.symbols('c D S0 S1 g0 g1')
z = -c*u**2/S0 + c*S1*u**3/S0**2
assert s.series(c*u**2+z*(S0+S1*u),u,0,4).removeO() == 0
h = z*D*(g0+g1*u)
product = s.series(h*(S0+S1*u),u,0,4).removeO()
assert s.expand(product+c*D*u**2*(g0+g1*u)) == 0
residue = s.residue(1/(-c*D*u**2*(g0+g1*u)),u,0)
assert s.cancel(residue-g1/(c*D*g0**2)) == 0
print('PASS double root: h F_z=-c D u^2 g(u)+O(u^4), residue=g1/(c D g0^2)')

zvar,v,w = s.symbols('z v w')
assert s.det(s.Matrix([[s.diff(u**2*w,t) for t in (w,u)], [0,1]])) == u**2
print('PASS repeated blow-up Jacobian z=u^2 w: dz wedge du=u^2 dw wedge du')
