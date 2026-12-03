#!/usr/bin/env python3
"""Complete H5 after a monic residual factor in the n0=2 satellite model.

2026-12-03 / v1. Original H7 and two independent residual equations.
Only a is inverted; repeated roots, rho=0 and all joint strata remain.
The h=0,r=-rho subspace has a fixed residual mother and is not actual.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import verify_cubic_cone_genus_two_cusp_double_joint_satellite_two as parent
from cubic_cone_genus_two_attached_general import relation_operator
from cubic_cone_genus_two_cusp_double_joint_zero import unit_determinant

t,U,V=parent.t,parent.U,parent.V
a,p,r,h,ell,rho=parent.a,parent.p,parent.r,parent.h,parent.ell,parent.rho
qb,qc=sp.symbols('qb qc');Y=sp.symbols('y0:5');zero=parent.zero


def model(verify=True):
    d=parent.seven_model();E=d['residual_evaluation']
    cut=E[1,:]-qb*E[0,:]
    cut=cut.col_join(E[2,:]-qc*E[0,:])
    free=[0,1,2,4,5];M=sp.zeros(7,5)
    for i,j in enumerate(free):M[j,i]=1
    # The eliminated B3,C5 residual coefficient block is identity.
    zero(cut[:,[3,6]]-sp.eye(2))
    for i,j in enumerate(free):M[3,i]=-cut[0,j];M[6,i]=-cut[1,j]
    frame=d['frame']*M
    inputs=list((sp.Matrix(1,7,d['inputs'])*M))
    inputs=list(map(sp.expand,inputs))
    raw=sp.Matrix(d['raw_variables']);ev=sp.Matrix([
        sum(raw[i]*rho**(1-i) for i in range(2)),
        sum(raw[2+i]*rho**(3-i) for i in range(4)),
        sum(raw[6+i]*rho**(5-i) for i in range(6))])
    extra=sp.Matrix([ev[1]-qb*ev[0],ev[2]-qc*ev[0]]).jacobian(raw)
    C=d['constraints'].col_join(extra)
    F=d['coefficient_change'][[0,7,8,9,10],:]
    cert={}
    if verify:
        zero(C*frame);zero(F*frame-sp.eye(5))
        det,_=unit_determinant(C.col_join(F),[a])
        zero(ev.jacobian(raw)*frame-sp.Matrix([1,qb,qc])*(E*M)[0,:])
        zero((E*M)[0,:]-sp.Matrix([[rho+r,h,0,0,0]]))
        cert=dict(original_augmented_determinant=str(det),all_seven_constraints=True,
            identity_free_coordinates=True,residual_monic_factor=True,
            only_a_inverted=True,fixed_mother_closed_stratum='h=0,r=-rho')
    return dict(inputs=inputs,source_variables=(t,U,V),variables=Y,
        parameters=(a,p,r,h,ell,rho,qb,qc),unit_factors=(a,),
        old_kernel=[t*U,V,t*t*V,t**3*V],coefficient_frame=frame,
        constraints=C,free_matrix=F,certificate=cert)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();d=model();print('n0=2 satellite monic residual: full original H5 PASS',flush=True)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(d['certificate'],indent=2)+'\n')
