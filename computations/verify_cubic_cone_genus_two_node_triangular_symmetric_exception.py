#!/usr/bin/env python3
"""Original scalar kernels on the exceptional nodal triangular m=0 stratum.

2026-12-03 / v1. The two-parameter family is
v=m=0, u=-r^3, tau=-r^-5, w=r^3; r*(r^6+1) is invertible.
Exact generic ranks in degrees 2,3,4 are 15,33,59. Thus I4 has
dimension at least 11 at every permitted (r,n). No specialized
independence of the generic polynomial frame is asserted.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s
import cubic_cone_genus_two_node_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify(verbose=True):
    r,n=source.r,source.n
    data=source.model('triangular')
    substitution={source.v:0,source.m:0,source.u:-r**3,source.tau:-r**-5}
    data['inputs']=[s.factor(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
    data['parameters']=(r,n);data['unit_factors']=(r,)
    assert s.cancel((source.r/(source.tau*source.u)).subs(substitution,simultaneous=True)-r**3)==0
    output=[]
    for degree,shape,rank in [(2,(29,15),15),(3,(58,35),33),(4,(97,70),59)]:
        operator,powers,denominator,_=source.relation_operator(data,degree,with_kernel=False)
        assert operator.shape==shape
        assert source.unit_on_chart(denominator,(r,))
        certificate={}
        rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
            verbose=verbose,name='node triangular exception I'+str(degree),native=True)
        assert certificate['rank']==rank and len(rows)==shape[1]-rank
        assert certificate['original_operator_kernel_verified']
        output.append(dict(degree=degree,operator_shape=list(shape),
            exact_generic_rank=rank,generic_nullity=shape[1]-rank,
            uniform_kernel_lower_bound=shape[1]-rank,
            all_original_kernel_identities_verified=True))
    return dict(date='2026-12-03',version=1,
        family={str(k):str(v) for k,v in substitution.items()},
        integral_parameter_base='QQ[r,n,r^-1,(r^6+1)^-1]',
        n_zero_and_all_permitted_r_retained=True,results=output,
        uniformity='all larger minors vanish identically on the integral parameter base',
        specialized_frame_independence_claimed=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);parser.add_argument('--quiet',action='store_true')
    args=parser.parse_args();result=verify(not args.quiet)
    print('PASS node triangular symmetric exception: generic nullities 0,2,11; uniform I4>=11.',flush=True)
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
