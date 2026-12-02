#!/usr/bin/env python3
"""Exact local identities for the joint residue obstruction, 2026-12-03.

The geometric divisor identification and finite-duality argument are
proved in the corresponding manuscript section.  This checker verifies
the rational residue, gluing and first-jet identities used there.  It is
not a formal proof or a test of AS existence.
"""
import sympy as s

u,a,b,c,t,z,r,tau=s.symbols('u a b c t z r tau')
K=s.QQ.frac_field(a,b,c)
Q=s.Poly(u*u+a-c*(u+b),u,domain=K)
inverse=s.invert(s.Poly((u+b)*(2*u-c),u,domain=K),Q)
trace=s.cancel(2*inverse.nth(0)+c*inverse.nth(1))
assert s.cancel(trace+1/(a+b*b))==0
inverse=s.invert(s.Poly(2*u-c,u,domain=K),Q)
assert s.cancel(2*inverse.nth(0)+c*inverse.nth(1))==0
print('PASS quadratic residues: nonramified=-1/(a+b^2), constant frame=0')

g11,g12,g21,g22,B,C,H0,H1=s.symbols('g11 g12 g21 g22 B C H0 H1')
d=g12*u+g22
v=(g11*u+g21)/d
det=g11*g22-g12*g21
F=(g11*u+g21)*B+(g12*u+g22)*C
h=(g11*u+g21)*H0+(g12*u+g22)*H1
assert s.cancel(h-d*(H0*v+H1))==0
assert s.cancel(s.diff(F,u).subs(C,-B*v)-det*B/d)==0
eta=(t-tau)/(t*(t-r))
assert s.residue(eta,t,0)==tau/r
assert s.residue(-eta.subs(t,1/z)/z**2,z,0)==-1
print('PASS nodal gluing: h_minus F_minus_prime=detG h_plus F_plus_prime')

p=g11*u+g21;q=g12*u+g22
velocity=q*u-p
h0=H0*u+H1
h1=(g11*H0+g12*H1)*u+g21*H0+g22*H1+H0*velocity
assert s.expand(h1-q*h0)==0
Flog=g11-g12*u
assert s.expand(q+Flog-g11-g22)==0
eta=(t-tau)/(t*t*(t-r))
assert s.limit(t*t*eta,t,0)==tau/r
assert s.cancel(s.residue(eta,t,0)-(tau-r)/r**2)==0
assert s.cancel((tau-r)/r**2-(tau/r)*(1/r-1/tau))==0
print('PASS cuspidal jet: logarithmic derivative of h F_u is traceA')

# A finite double-cover pencil is unramified at infinity in the first
# chart, whereas the constant-section pencil is ramified there.
w=s.symbols('w')
ratio=w*(1+b*w)/(1+a*w*w)
assert s.diff(ratio,w).subs(w,0)==1
assert s.diff(w*w,w).subs(w,0)==0
print('PASS ramification distinction at the old-fibre attachment')
