#!/usr/bin/env python3
"""Original H7 for the two free first-near centres (n0=2).

2026-12-03 / v1. After fibre scaling the roots are 1 and b, with
b*(b-1)*(b+1) a unit. Terminal jets and both residues are imposed.
Residual evaluation loses rank exactly at h=0,r=-rho. H6 there is kept.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_zero as common

t,U,V=common.t,common.U,common.V
b,g,r,h,ell,rho=sp.symbols('b g r h ell rho')
Y=sp.symbols('y0:7')


def model(verify=True):
    A,B,T,B3,C3,C4,C5=Y
    delta=1-b
    mu=-b*(r+rho)-g+g*h
    a1=r*A+h*B
    values=sp.Matrix([A,a1,-(1+b)*A,B-(1+b)*a1-g*A,
        (ell*A+mu*B-(1+b)*T)/b,B3,
        b*A,b*a1+g*A,T,C3,C4,C5])
    monomials=sp.Matrix([U**2,t*U**2]+[t**i*U*V for i in range(4)]
                        +[t**i*V**2 for i in range(6)])
    frame=values.jacobian(Y)
    inputs=[sp.expand((monomials.T*frame[:,i])[0]) for i in range(7)]
    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5')
    A0,A1,B0,B1,B2,bb3,C0,C1,C2,cc3,cc4,cc5=raw
    actual_B=A1+B1+C1
    conditions=sp.Matrix([B0+(1+b)*A0,C0-b*A0,
        C1-b*A1-g*A0,A1-r*A0-h*actual_B,
        b*B2+(1+b)*C2-ell*A0-mu*actual_B]).jacobian(raw)
    free=sp.Matrix([A0,actual_B,C2,bb3,cc3,cc4,cc5]).jacobian(raw)
    certificate={}
    if verify:
        common.zero(conditions*frame)
        common.zero(free*frame-sp.eye(7))
        determinant,pivots=common.unit_determinant(conditions.col_join(free),
            [b,b-1,b+1])
        certificate['determinant']=str(determinant)
        z=sp.symbols('z')
        F0=(U-1)*(U-b)*A
        F1=a1*(U-1)*(U-b)+B*U+g*A*(1-U)
        F2=values[4]*U+T
        common.zero(F1.subs(U,b)-delta*g*A-b*B)
        Cx=A*z*z+sp.diff(F1,U).subs(U,1)*z+F2.subs(U,1)
        Cy=A*z*z+sp.diff(F1,U).subs(U,b)*z+F2.subs(U,b)
        diff=sp.expand(Cy.subs(z,g-b*z)-b*b*Cx)
        d0=delta*(ell-g*r);e0=g+delta*(mu-g*h)
        d1=b*delta**2*r-g*b*delta;e1=b*delta**2*h-b*(1+b)
        common.zero(diff-((d0+d1*z)*A+(e0+e1*z)*B))
        common.zero(d1/delta+e0+b*delta*rho)
        total=sp.expand((monomials.T*values)[0])
        common.zero(total.subs(V,1)-(F0+t*F1+t*t*F2+t**3*(B3*U+C3)+t**4*C4+t**5*C5))
        evaluated=common.evaluate(values,rho)
        common.zero(evaluated[0]-((rho+r)*A+h*B))
        common.zero(evaluated.diff(B3)-sp.Matrix([0,1,0]))
        common.zero(evaluated.diff(C5)-sp.Matrix([0,0,1]))
        certificate.update(original_five_conditions_and_seven_free_coordinates=True,
            terminal_first_jet_identity=True,leading_beta_equals_b=True,
            simple_residue_identity=True,residual_rank_drop='h=0,r=-rho',
            residual_H6_retained=True)
    return dict(inputs=inputs,coefficient_frame=frame,parameters=(b,g,r,h,ell,rho),
        source_variables=(t,U,V),variables=Y,old_kernel=[t*U,V,t**2*V,t**3*V],
        raw_coefficients=values,constraints=conditions,free_matrix=free,
        units=(b,b-1,b+1),mu=mu,certificate=certificate)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    result=model()['certificate']
    print('two free first-near centres: full original H7, terminal jets, residues and exact rank drop PASS',flush=True)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,indent=2)+'\n')
