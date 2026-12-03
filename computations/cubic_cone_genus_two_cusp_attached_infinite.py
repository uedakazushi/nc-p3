#!/usr/bin/env python3
"""Original H5 for the genuine cusp attached jet at mother infinity.

2026-12-03 / v1.  Source coordinates t=T/S and product fibre U,V;
the mother-local coordinates are z=S/T and the same product fibre.
The root quadratic U^2+j V^2 is monic because the inverse-kernel point
is input-base-point-free.  The normal jet s is retained, including zero.
This is built directly from the original ten homogeneous coefficients,
not by specializing a finite-mother rational frame at a pole.
"""
from __future__ import annotations

import sympy as sp
from cubic_cone_genus_two_attached_general import relation_operator

t,U,V,z=sp.symbols('t U V z')
u,g12,v,j,jet=sp.symbols('u g12 v j s')
Y=sp.symbols('a b c d e')


def model(verify=True):
    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3')
    A=raw[0]+raw[1]*t
    B=sum(raw[2+i]*t**i for i in range(4))
    C=sum(raw[6+i]*t**i for i in range(4))
    original=t**2*A*U**2+B*U*V+C*V**2
    local=sp.expand(z**3*original.subs(t,1/z))
    conditions=[raw[3]-u*raw[2]-g12*raw[6],
                raw[7]-v*raw[2]+u*raw[6],
                raw[5],raw[9]-j*raw[1],raw[4]-jet*raw[1]]
    constraints=sp.Matrix(conditions).jacobian(raw)
    inputs=[t**2*U**2,
            t**3*(U**2+j*V**2)+jet*t**2*U*V,
            (1+u*t)*U*V+v*t*V**2,
            g12*t*U*V+(1-u*t)*V**2,
            t**2*V**2]
    old_kernel=[t**2*U,V,t**2*V,t**3*V]
    monomials=[t**(2+i)*U**2 for i in range(2)]+[
        t**i*U*V for i in range(4)]+[t**i*V**2 for i in range(4)]
    frame=sp.Matrix([[sp.Poly(f,t,U,V).coeff_monomial(mon)
                      for f in inputs] for mon in monomials])
    columns=[3,7,5,9,4]
    free=[0,1,2,6,8]
    if verify:
        assert constraints[:,columns].det()==1
        assert frame[free,:]==sp.eye(5)
        assert (constraints*frame).applyfunc(sp.expand).is_zero_matrix
        assert sp.expand(local-(raw[1]+raw[0]*z)*U**2
            -(raw[5]+raw[4]*z+raw[3]*z**2+raw[2]*z**3)*U*V
            -(raw[9]+raw[8]*z+raw[7]*z**2+raw[6]*z**3)*V**2)==0
        local_inputs=[sp.expand(z**3*f.subs(t,1/z)) for f in inputs]
        assert local_inputs[1].subs(z,0)==U**2+j*V**2
        assert all(local_inputs[i].subs(z,0)==0 for i in (0,2,3,4))
        for f in local_inputs:
            a=sp.Poly(f.subs(z,0),U,V).coeff_monomial(U**2)
            b=sp.Poly(sp.diff(f,z).subs(z,0),U,V).coeff_monomial(U*V)
            assert sp.expand(b-jet*a)==0
    return dict(kind='cusp-infinity',joint='general',r=sp.oo,weight=2,
        constant=j,jet=jet,source_variables=(t,U,V),variables=Y,
        parameters=(u,g12,v,j,jet),unit_factors=(),inputs=inputs,
        old_kernel=old_kernel,joint_matrix=sp.Matrix([[u,g12],[v,-u]]),
        raw_variables=raw,constraints=constraints,constraint_columns=columns,
        constraint_minor=sp.Integer(1),coefficient_frame=frame,
        free_coefficient_rows=free,input_frame_minor=sp.Integer(1),
        original_input=original,local_input=local)


if __name__=='__main__':
    data=model()
    print('Genuine cusp infinity jet: all-joint original H5 PASS; both minors 1')
