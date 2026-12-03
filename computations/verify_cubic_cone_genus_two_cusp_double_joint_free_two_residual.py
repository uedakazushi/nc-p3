#!/usr/bin/env python3
"""All residual charts, full sigma descent and the old (2,3) base ideal.

2026-12-03 / v1.  No residual discriminant, rho or b^2+1 is inverted.
The nonmonic rank-three charts have terminal coefficient rank one, so
they cannot contain actual four-input systems.  H6 on the rank-drop
locus is retained; no five-input projection bound is used for H6.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_free_two_residual as source

zero=source.common.zero


def verify():
    result=source.verify_all()
    b,g,r,h,ell,rho=source.b,source.g,source.r,source.h,source.ell,source.rho
    t,U,V=source.t,source.U,source.V
    expected_minors={('monic','all'):b,('linear','h'):b*h,
        ('linear','rho_r'):-b*(r+rho),('square','h'):-b*h,
        ('square','rho_r'):b*(r+rho),('linear','rank_drop'):b,
        ('square','rank_drop'):-b}
    for factor,chart in source.CHARTS:
        data=source.model(factor,chart)
        zero(data['augmented_determinant']-expected_minors[factor,chart])
        if factor!='monic' and chart!='rank_drop':
            base=source.parent.model()
            terminal=(base['free_matrix'][:2,:]*data['coefficient_frame']).applyfunc(sp.cancel)
            for columns in combinations(range(5),2):zero(terminal[:,columns].det())
            assert any(entry==1 for entry in terminal)
        if chart=='rank_drop':
            # This is genuinely six inputs in the relation API.
            op,powers,denominator,_=source.relation_operator(data,1)
            assert op.shape==(23,24) and len(powers)==6
            assert source.common.unit_on_chart(denominator,data['unit_factors'])
            terminal=source.parent.model()['free_matrix'][:2,:]*data['coefficient_frame']
            zero(terminal[:,:2]-sp.eye(2))

    monic=source.model()
    closed_frame=monic['coefficient_frame'].subs({h:0,r:-rho},simultaneous=True)
    raw=sp.Matrix(monic['raw_variables'])
    evaluation=source.common.evaluate(raw,rho).jacobian(raw)
    zero(evaluation*closed_frame)

    # Full unknown sigma: remove actual inputs to set A=Bx=0.  Value
    # gluing makes By=0, and the remaining first-jet difference recovers
    # precisely the original two jet equations.
    z,zx,As,Bx,By,A1,B2,C2=sp.symbols('z zx As Bx By A1 B2 C2')
    delta=1-b
    zero((-delta*(g-b*zx)*As+By)-b*(delta*zx*As+Bx)
         -(By-delta*g*As-b*Bx))
    F1=A1*(U-1)*(U-b);F2=B2*U+C2
    Cx=sp.diff(F1,U).subs(U,1)*z+F2.subs(U,1)
    Cy=sp.diff(F1,U).subs(U,b)*z+F2.subs(U,b)
    difference=sp.expand(Cy.subs(z,g-b*z)-b*b*Cx)
    zero(difference-delta*(b*delta*A1*z-g*A1+b*B2+(1+b)*C2))
    zero(difference.subs({A1:0,B2:-(1+b)*C2/b},simultaneous=True))

    base=source.parent.model()
    old_u=sp.symbols('old_u')
    old=[sp.expand(sp.cancel(t**2*f.subs(U,old_u/t)).subs(V,1))
         for f in base['inputs']]
    def initial(f,degree):
        return sp.expand(sum(coef*old_u**powers[0]*t**powers[1]
            for powers,coef in sp.Poly(f,old_u,t).terms()
            if sum(powers)==degree))
    q2=(old_u-t)*(old_u-b*t)
    zero(initial(old[0],2)-q2)
    zero(initial(old[1],3)-h*t*q2-t**2*old_u)
    corrected=sp.expand(old[1]-h*t*old[0])
    zero(initial(corrected,3)-t**2*old_u)
    zero(initial(corrected,3).subs(old_u,t)-t**3)
    zero(initial(corrected,3).subs(old_u,b*t)-b*t**3)
    for f in old[2:]:
        for degree in range(4):zero(initial(f,degree))

    print('free n0=2 residuals: all charts, full sigma descent, terminal-rank obstruction and CI(2,3) PASS',flush=True)
    return dict(charts=result,
        nonmonic_H5_terminal_coefficient_rank=1,
        nonmonic_actual_windows_require_rank_drop=True,
        monic_rank_drop_has_fixed_whole_mother=True,
        rank_drop_H6_terminal_coefficient_rank=2,
        H6_operator_uses_all_six_inputs=True,
        full_unknown_value_and_jet_verified=True,
        local_CI_initial_degrees=[2,3],joint_local_base_length=6,
        residual_local_length=2,
        conditional_End_dimensions=[5,6],
        no_H6_five_input_bound_claimed=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
