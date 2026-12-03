#!/usr/bin/env python3
"""Uniform I4>=11 on both exceptional finite triangular cusp families.

2026-12-03 / v1. The original source has g12=0, m!=0 and tau*(tau-1)!=0.
Family A: u=-(tau+2)/(3*tau), v=-m*u*(u-3)/(tau*(tau-1)),
          n=m*tau^3*v/(tau-1).
Family B: tau=-1/5,u=3,v=0, with m,n free.
The exact generic original scalar ranks are 15,33,59 in degrees 2,3,4.
The generic polynomial kernels verify all original coefficient rows.
Vanishing larger minors proves the lower bound at every specialization;
specialized frame independence and universal exact ranks are not claimed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify(branch,verbose=True):
    tau,m,n=source.tau,source.m,source.n
    if branch=='A':
        u0=-(tau+2)/(3*tau)
        v0=-m*u0*(u0-3)/(tau*(tau-1))
        n0=m*tau**3*v0/(tau-1)
        substitution={source.u:u0,source.v:v0,source.n:n0}
        parameters=(tau,m)
        parameter_base='QQ[tau,m,{tau*(tau-1)*m}^-1]'
    elif branch=='B':
        substitution={source.tau:-s.Rational(1,5),source.u:3,source.v:0}
        parameters=(m,n)
        parameter_base='QQ[m,n,m^-1]'
    else:raise ValueError(branch)
    data=source.model('triangular')
    data['inputs']=[s.factor(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
    data['parameters']=parameters
    output=[]
    for degree,shape,rank in [(2,(29,15),15),(3,(58,35),33),(4,(97,70),59)]:
        operator,_,denominator,_=source.relation_operator(data,degree,with_kernel=False)
        assert operator.shape==shape and source.unit_on_chart(denominator)
        certificate={}
        rows,_=polynomial_kernel_flint(operator,parameters,certificate=certificate,
            verbose=verbose,name='cusp triangular exception '+branch+' I'+str(degree),native=True)
        assert certificate['rank']==rank and len(rows)==shape[1]-rank
        assert certificate['original_operator_kernel_verified']
        output.append(dict(degree=degree,operator_shape=list(shape),
            exact_generic_rank=rank,generic_kernel_dimension=shape[1]-rank,
            uniform_kernel_lower_bound=shape[1]-rank,
            all_original_kernel_identities_verified=True))
    return dict(branch=branch,substitution={str(k):str(s.factor(v)) for k,v in substitution.items()},
        integral_parameter_base=parameter_base,results=output,
        uniformity='all larger minors vanish identically on the integral base',
        root_collisions_and_v_zero_retained=True,
        specialized_frame_independence_claimed=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch',choices=['A','B','both'],default='both')
    parser.add_argument('--json',type=Path);parser.add_argument('--quiet',action='store_true')
    args=parser.parse_args()
    branches=('A','B') if args.branch=='both' else (args.branch,)
    result=[verify(branch,not args.quiet) for branch in branches]
    print('PASS exceptional triangular cusp families: generic nullities 0,2,11; uniform I4>=11.',flush=True)
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
        results=result),ensure_ascii=False,indent=2)+'\n')
