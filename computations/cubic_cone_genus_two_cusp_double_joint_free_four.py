#!/usr/bin/env python3
"""Original H5 for two length-two free chains over the joint double centre.

2026-12-03 / v1. Roots are 1,b, where b*(b-1)*(b+1) is a unit.
Second-centre coordinates xi,eta may be zero. Both tacnode residues and
the exact terminal first jet are imposed; no existence of a window is
asserted. The complete five-frame comes from seven original conditions.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_zero as common
from cubic_cone_genus_two_attached_general import relation_operator

t,U,V=common.t,common.U,common.V
b,g,xi,eta,r,h,ell=sp.symbols('b g xi eta r h ell')
Y=sp.symbols('y0:5')


def model(verify=True):
    A,B,T,C4,C5=sp.symbols('Z0:5')
    free_values=(A,B,T,C4,C5)
    delta=1-b
    mu=(g+(1+b)*xi*eta)*h-b*r-b*xi-eta
    a1=r*A+h*B
    values=sp.Matrix([A,a1,-(1+b)*A,-(1+b)*a1-(xi+eta)*A,
        B-(xi+eta)*a1-g*A,(ell*A+mu*B-(1+b)*T)/b,
        b*A,b*a1+(eta+b*xi)*A,
        (eta+b*xi)*a1+(g+xi*eta)*A,T,C4,C5])
    frame=values.jacobian(free_values)
    mons=sp.Matrix([U**2,t*U**2]+[t**i*U*V for i in range(4)]
                   +[t**i*V**2 for i in range(6)])
    inputs=[sp.expand((mons.T*frame[:,i])[0]) for i in range(5)]
    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5')
    A0,A1,B0,B1,B2,B3,C0,C1,C2,C3,cc4,cc5=raw
    F1=A1*U**2+B1*U+C1;F2=B2*U+C2
    bx=xi**2*A0+xi*sp.diff(F1,U).subs(U,1)+F2.subs(U,1)
    by=eta**2*A0+eta*sp.diff(F1,U).subs(U,b)+F2.subs(U,b)
    conditions=sp.Matrix([B0+(1+b)*A0,C0-b*A0,
        F1.subs(U,1)+delta*xi*A0,F1.subs(U,b)-delta*eta*A0,
        by-delta*g*A0-b*bx,A1-r*A0-h*bx,
        b*B3+(1+b)*C3-ell*A0-mu*bx]).jacobian(raw)
    free=sp.Matrix([A0,bx,C3,cc4,cc5]).jacobian(raw)
    certificate={}
    if verify:
        common.zero(conditions*frame)
        common.zero(free*frame-sp.eye(5))
        determinant,_=common.unit_determinant(conditions.col_join(free),[b,b-1,b+1])
        z=sp.symbols('z')
        f0=A*(U-1)*(U-b)
        f1=a1*(U-1)*(U-b)+A*(-(xi+eta)*U+eta+b*xi)
        f2=values[4]*U+values[8];f3=values[5]*U+T
        def C(root,shift):
            return (2*shift*A+sp.diff(f1,U).subs(U,root))*z+shift**2*a1+shift*values[4]+f3.subs(U,root)
        difference=sp.expand(C(b,eta).subs(z,g-b*z)-b*b*C(1,xi))
        d0=delta*(ell-(g+(1+b)*xi*eta)*r-g*(1+b)*xi)
        e0=delta*(mu-(g+(1+b)*xi*eta)*h)+eta-b*b*xi
        d1=b*delta**2*r+b*delta*(xi-eta);e1=b*delta**2*h
        common.zero(difference-((d0+d1*z)*A+(e0+e1*z)*B))
        common.zero(d1/delta+e0)
        total=sp.expand((mons.T*values)[0]).subs(V,1)
        common.zero(total-(f0+t*f1+t**2*f2+t**3*f3+t**4*C4+t**5*C5))
        for root,shift,terminal0 in [(sp.Integer(1),xi,delta*z*A+B),
                                    (b,eta,-delta*z*A+delta*g*A+b*B)]:
            pull=sp.Poly(sp.expand(total.subs(U,root+shift*t+t*t*z)),t)
            common.zero(pull.coeff_monomial(1));common.zero(pull.coeff_monomial(t))
            common.zero(pull.coeff_monomial(t*t)-terminal0)
            common.zero(pull.coeff_monomial(t**3)-C(root,shift))
        certificate=dict(original_augmented_determinant=str(determinant),
            original_seven_constraints=True,free_identity=True,
            both_length_two_terminal_expansions=True,
            common_u_first_jet=True,both_residue_conditions=True,
            all_h_and_zero_second_centres_retained=True)
    return dict(kind='cusp_double_joint_free_four',inputs=inputs,
        coefficient_frame=frame,source_variables=(t,U,V),variables=Y,
        parameters=(b,g,xi,eta,r,h,ell),unit_factors=(b,b-1,b+1),
        old_kernel=[t*U,V,t**2*V,t**3*V],raw_coefficients=values,
        constraints=conditions,free_matrix=free,mu=mu,certificate=certificate)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--json',type=Path)
    args=p.parse_args();result=model()['certificate']
    print('two length-two free chains: original H5, seven conditions, full jets and residues PASS',flush=True)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,indent=2)+'\n')
