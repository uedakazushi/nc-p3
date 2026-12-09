#!/usr/bin/env python3
"""Exact public point-curve identities for the zero-correction AS witness.

All formulas are polynomial in lambda. Smoothness certificates are powers
of lambda, so they apply to every nonzero lambda in characteristic zero.
Saturation, the automorphism upper bound and full graded-fiber exhaustion
use the Hilbert--Burch and curve arguments in the manuscript, not sampling.
No private AS relation table is stored or required.
"""
import json
import sympy as s
from verify_external_relation_deformations import K

a,b,c,d,L=s.symbols('a b c d lambda')
F=s.Matrix([a*b*b-c*(c*c+d*d)-L*a*a*d,
            d*(c*c+d*d)+L*a*a*c,
            d*b*b+L*a*(c*c-d*d)])
u=s.Matrix([d,c,-a]);v=s.Matrix([-L*a*c,b*b-L*a*d,-c*c-d*d])
assert (u.cross(v)-F).applyfunc(s.expand)==s.zeros(3,1)
assert s.expand(u.dot(F))==0
E=d*(c*c+d*d)+L*c;h=c*(c*c+d*d)+L*d
assert s.expand(d*h-c*E-L*(d*d-c*c))==0
jac=s.det(s.Matrix([[s.diff(h,c),s.diff(h,d)],[s.diff(E,c),s.diff(E,d)]]))
assert s.expand(jac.subs({c:0,d:0}))==-L**2
for sign in [-1,1]:
    result=s.rem(s.expand(jac.subs(c,sign*d)),d*d+sign*L/2,d)
    assert s.expand(result)==4*L**2
J=F.jacobian([a,b,c,d])
assert J.subs({a:0,b:1,c:0,d:0}).extract([0,2],[0,3]).det()==1
for sign in [-1,1]:
    value=J.subs({a:0,b:0,c:1,d:sign*s.I}).extract([0,2],[0,2]).det()
    assert s.simplify(value)==4*L
n=s.symbols('n')
choose3=lambda q:q*(q-1)*(q-2)/6
hilbert=s.expand(choose3(n+3)-3*choose3(n)+choose3(n-1)+choose3(n-2))
assert hilbert==7*n-4
zeta=(1+s.I)/s.sqrt(2)
change={a:a,b:zeta*b,c:-s.I*c,d:s.I*d}
weights=[s.I,-s.I,-1]
for f,weight in zip(F,weights):
    q=s.Poly(s.expand(f.subs(change,simultaneous=True)-weight*f),a,b,c,d,L)
    assert all(K.from_sympy(v)==K.zero for v in q.coeffs())
first=s.diag(1,zeta,-s.I,s.I);second=s.diag(1,-zeta,-s.I,s.I)
assert (first**5-second).applyfunc(s.simplify)==s.zeros(4)
assert (second**5-first).applyfunc(s.simplify)==s.zeros(4)
assert (first**8-s.eye(4)).applyfunc(s.simplify)==s.zeros(4)
for j in range(1,8):assert any(s.simplify((first**j)[k,k]-1)!=0 for k in range(4))
orbits=sorted({tuple(sorted({(j+4*k)%8 for k in range(8)}))for j in range(8)})
assert orbits==[(0,4),(1,5),(2,6),(3,7)]
print(json.dumps({'status':'PASS','coefficient_scope':'polynomial identities in lambda; lambda!=0, characteristic zero',
 'hilbert_burch_minors':'exact','linear_syzygy':'exact','affine_branch_minors':['-lambda^2','4*lambda^2'],
 'boundary_smooth_minors':['1','4*lambda'],'hilbert_polynomial':str(hilbert),
 'cyclic_projective_subgroup_order':8,'shift_exponent':5,'twisted_orbits':orbits,
 'full_automorphism_upper_bound':'structural proof, not inferred from enumeration'},indent=2))
