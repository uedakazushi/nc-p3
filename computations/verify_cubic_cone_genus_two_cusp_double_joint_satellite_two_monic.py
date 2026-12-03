#!/usr/bin/env python3
"""Uniform monic H5 obstruction for two satellite successors.

2026-12-03 / v1. Original rank15 on h=0 (rank upper bound at every
specialization), complete unit R1 on h!=0, projective line containment,
and original I4>=9. Only a,h are inverted in the open-stratum frames.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_satellite_two_monic as source
from cubic_cone_genus_two_prescribed_kernel_flint import prescribed_kernel_flint
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
from cubic_cone_genus_two_cusp_double_joint_zero import unit_on_chart
zero=source.zero
PIVOTS=[[0, 5], [3, 6], [4, 0], [10, 1], [9, 10], [7, 7], [19, 14], [11, 8], [12, 2], [13, 15], [16, 16], [14, 9], [15, 3], [17, 13], [18, 4], [21, 19]]


def frame():
    data=source.model();M,powers,denominator,monomials=source.relation_operator(data,1)
    zero(denominator-source.a**2)
    K,cert=prescribed_kernel_flint(M,data['parameters'],PIVOTS)
    zero(cert['determinant']+3*source.a**38*source.h**3)
    assert cert['rank']==16 and K.rows==4
    assert all(unit_on_chart(v,[source.a,source.h]) for v in cert['free_coordinates'])
    K=sp.Matrix([list(K.row(i)/cert['free_coordinates'][i]) for i in range(K.rows)])
    n=len(powers);Y=data['variables']
    L=sp.Matrix(4,4,lambda i,j:sp.factor(sum(K[j,n*i+k]*sp.prod(Y[z] for z in ix) for k,ix in enumerate(powers))))
    return data,L,cert


def verify(verbose=False):
    d=source.model();closed=dict(d,inputs=[f.subs(source.h,0) for f in d['inputs']],
        parameters=tuple(x for x in d['parameters'] if x!=source.h))
    M,pp,den,mm=source.relation_operator(closed,1);cert={}
    K,ctx=polynomial_kernel_flint(M,closed['parameters'],certificate=cert,native=True)
    assert cert['rank']==15 and len(K)==5
    print('sat2 monic h0: original generic rank15 and uniform rank<=15 PASS',flush=True)
    d,L,c=frame();a,rho=source.a,source.rho
    x0,x1,x2,x3,x4=d['variables']
    zero(L[:,1]-sp.Matrix([-2*(x3-rho*x4)/a,x4,rho*x3+x2,0]))
    zero(L[:,2]-sp.Matrix([-2*x4/a,0,x3,rho**2*x4+x2]))
    zero(L[:,3]-sp.Matrix([0,0,-x4,x3-rho*x4]))
    zero(L[[0,1,2],[1,2,3]].det()+2*x4**3/a)
    E=L.subs(x4,0);zero(E[[0,2,3],[1,2,3]].det()+2*x3**3/a)
    E=E.subs(x3,0);zero(E[[0,2,3],[0,1,2]].det()+x2**3/(3*a))
    print('sat2 monic h!=0: complete R1 and projective line containment PASS',flush=True)
    Q,pp,den,mm=source.relation_operator(d,4,False)
    assert Q.shape==(117,70);zero(den-a**8)
    cq={};Kq,ctx=polynomial_kernel_flint(Q,d['parameters'],certificate=cq,native=True,verbose=verbose,name='sat2_monic_I4')
    assert cq['rank']==61 and len(Kq)==9
    print('sat2 monic all parameters: original I4 generic rank61 and uniform nullity>=9 PASS',flush=True)
    return dict(source=d['certificate'],h_zero=dict(generic_original_rank=15,
        uniform_rank_upper_bound=15,all_original_rows_verified=True),
        h_nonzero=dict(maximal_unit_minor=str(sp.factor(c['determinant'])),
        free_coordinates=list(map(str,c['free_coordinates'])),full_R1=True,
        D2_and_D3_contained_in='x2=x3=x4=0',all_projective_boundary=True,
        no_higher_support_equality_claimed=True),
        quartics=dict(shape=[117,70],denominator=str(den),generic_rank=61,
        uniform_lower_bound=9,all_original_kernel_rows_verified=True,
        specialized_generic_frame_independence_claimed=False),
        actual_window_bounds=dict(quartic_upper=8,quartic_lower=9))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--json',type=Path)
    p.add_argument('--verbose',action='store_true');args=p.parse_args();out=verify(args.verbose)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(out,indent=2)+'\n')
