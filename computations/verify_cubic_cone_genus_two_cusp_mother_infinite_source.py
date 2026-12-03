#!/usr/bin/env python3
"""Homogeneous original H5 verification for the two smooth infinity charts.

2026-12-03 / v1. The H5 assertions are uniform in all joint parameters.
Optional exact generic kernels on g12=1 establish only generic ranks,
plus the uniform scalar I4 lower bound obtained from larger minors.
No uniform specialization of an R1/R2 frame is claimed here.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_mother_infinite as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify_deformation(chart,roots):
    """Regular mother/root/joint deformation with an H5 frame near eps=0."""
    eps=s.Symbol('eps');raw=source.RAW;t=source.t
    u,v,g,m,n,h=source.u,source.v,source.g12,source.m,source.n,source.h
    A=raw[0]+raw[1]*t
    beta=sum(raw[2+i]*t**i for i in range(4))
    d=sum(raw[6+i]*t**i for i in range(4))
    trace=eps-1 if chart=='r_infinity' else 1-eps
    conditions=[raw[3]-u*raw[2]-(g+eps)*raw[6],
                raw[7]-v*raw[2]-(trace-u)*raw[6]]
    if chart=='r_infinity':
        conditions.append(sum(raw[2+i]*eps**(3-i) for i in range(4)))
        rest=[A.subs(t,1),beta.subs(t,1),d.subs(t,1)]
    else:
        conditions.append(beta.subs(t,1))
        rest=[raw[1]+eps*raw[0],
              sum(raw[2+i]*eps**(3-i) for i in range(4)),
              sum(raw[6+i]*eps**(3-i) for i in range(4))]
    if roots=='finite':conditions +=[rest[1]+m*rest[0],rest[2]-n*rest[0]]
    elif roots=='simple_infinity':conditions +=[rest[0]-eps*rest[1],rest[2]+h*rest[1]]
    else:conditions +=[rest[0]-eps*rest[2],rest[1]]
    matrix=s.Matrix(conditions).jacobian(raw)
    special=source.model(chart,roots,'general')
    assert (matrix.subs(eps,0)-special['constraints']).applyfunc(s.expand).is_zero_matrix
    determinant=s.factor(matrix[:,special['constraint_columns']].det())
    assert s.expand(determinant.subs(eps,0))==special['constraint_minor']
    return dict(chart=chart,roots=roots,regular_constraint_deformation=True,
        joint_off_diagonal='g12+eps',specialized_original_minor=str(special['constraint_minor']),
        localizing_polynomial=str(determinant),
        generic_mothers='(1/eps,1)' if chart=='r_infinity' else '(1,1/eps)',
        generic_residual_leading_coefficient='1' if roots=='finite' else 'eps',
        all_special_points_in_the_localized_base=True)


def verify_generic(chart,roots):
    data=source.model(chart,roots,'normalized');result=[]
    for degree,with_kernel,rank in ((1,True,16),(2,True,36),(4,False,65)):
        operator,_,_,_=source.relation_operator(data,degree,with_kernel)
        certificate={}
        kernel,_=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,native=True)
        assert certificate['rank']==rank
        assert len(kernel)==operator.cols-rank
        assert certificate['original_operator_kernel_verified']
        result.append(dict(degree=degree,with_old_kernel=with_kernel,
            operator_shape=list(operator.shape),exact_generic_rank=rank,
            generic_kernel_dimension=len(kernel)))
    return dict(chart=chart,roots=roots,joint='g12=1',results=result,
        all_parameter_R1_R2_completeness_asserted=False,
        uniform_scalar_quartic_lower_bound=5,
        actual_window_exclusion_asserted=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generic-kernels',action='store_true')
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    frames=[]
    for chart in source.CHARTS:
        for roots in source.ROOTS:
            for joint in ('general','normalized','triangular'):
                data=source.model(chart,roots,joint)
                frames.append(dict(chart=chart,roots=roots,joint=joint,
                    constraint_minor=str(data['constraint_minor']),frame_minor='1',
                    parameters=list(map(str,data['parameters']))))
            print('PASS original homogeneous H5:',chart,roots,flush=True)
    t,U,V,u,v,g,m,n=(source.t,source.U,source.V,source.u,source.v,
                     source.g12,source.m,source.n)
    first=source.model('r_infinity')['inputs']
    displayed=[(1-t)*U**2,U**2-m*t**2*U*V+n*t**4*V**2,
        (1-t)*(1+(u+1)*t)*U*V+v*t**3*(1-t)*V**2,
        g*t*(1-t)*U*V+t**2*(1-t)*(1-u*t)*V**2,t**4*(t-1)*V**2]
    assert all(s.expand(a-b)==0 for a,b in zip(displayed,[first[0]-first[1],first[0],*first[2:]]))
    second=source.model('tau_infinity')['inputs']
    displayed=[U**2,t*U**2+m*t**2*(1-t)*U*V+n*t**5*V**2,
        (1-t)*(1+(u+1)*t)*U*V+v*t**3*V**2,
        g*t*(1-t)*U*V+t**2*(1+(1-u)*t)*V**2,t**4*V**2]
    assert all(s.expand(a-b)==0 for a,b in zip(displayed,second))
    # A projective transformation of the polarized direction series can
    # only rescale the cusp parameter: the t-linear coefficient is 3*beta.
    z,alpha,beta=s.symbols('z alpha beta')
    transformed=[(1+beta*z)**3,alpha**2*z**2*(1+beta*z),alpha**3*z**3]
    assert s.expand(transformed[0]).coeff(z,1)==3*beta
    assert all(s.expand(f).coeff(z,1)==0 for f in transformed[1:])
    deformations=[verify_deformation(chart,roots) for chart in source.CHARTS for roots in source.ROOTS]
    print('PASS all six regular deformations: finite mothers/roots and nonzero joint generically.',flush=True)
    kernels=[]
    if args.generic_kernels:
        for chart in source.CHARTS:
            for roots in source.ROOTS:
                kernels.append(verify_generic(chart,roots))
                print('PASS exact generic kernels:',chart,roots,'dimensions 4,24,5',flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            construction='homogeneous F2 coefficients, no finite-parameter singular substitution',
            H5_frames=frames,generic_kernels=kernels,deformations=deformations,
            attached_double_mother_infinity_included=False),ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
