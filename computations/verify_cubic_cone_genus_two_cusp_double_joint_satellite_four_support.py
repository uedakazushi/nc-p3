#!/usr/bin/env python3
"""Complete projective support and uniform quartics for four satellites.

2026-12-03 / v1.  On h!=0 the complete low-degree support is one line,
and its rank-one locus is one point.  The original quartic operator has
generic rank 61 on all seven parameters; hence nullity>=9 everywhere.
The closed h=0 stratum is treated by the original rank-15 certificate in
the companion relation verifier, not by specialization of a generic frame.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_satellite_four as source
from verify_cubic_cone_genus_two_cusp_double_joint_satellite_four_relations import construct_frames
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def changed(matrix,substitution):
    return matrix.applyfunc(lambda x:sp.factor(x.xreplace(substitution)))


def support():
    data,frames=construct_frames()
    L,N=frames[1]['matrix'],frames[2]['matrix'];M=L.row_join(N)
    x0,x1,x2,x3,x4=data['variables']
    a,b,h,r=source.a,source.beta,source.h,source.r
    source.zero(L[:,0]-sp.Matrix([-2*x3/a,x4,x2,0]))
    source.zero(L[:,2]-sp.Matrix([-2*x4/a,0,x3,x2]))
    source.zero(L[:,3]-sp.Matrix([0,0,-x4,x3]))
    source.zero(L[[0,1,2],[0,2,3]].det()+2*x4**3/a)
    Le=changed(L,{x4:sp.Integer(0)})
    source.zero(Le[[0,2,3],[0,2,3]].det()+2*x3**3/a)
    Led=changed(Le,{x3:sp.Integer(0)})
    source.zero(Led[[0,2,3],[0,1,2]].det()-x2**3/(3*a*b*h))
    theta=-r/h+2/(3*a**2*b*h**2)
    source.zero(Led[:,1]-sp.Matrix([-x2/(3*a*b*h),0,b*x1/h,x0+theta*x1]))
    # Every possible D2 point therefore lies on this single projective line.
    line=changed(M,{x2:sp.Integer(0),x3:sp.Integer(0),x4:sp.Integer(0)})
    expected=sp.zeros(4,28)
    expected[2,1]=b*x1/h;expected[3,1]=x0+theta*x1
    expected[2,14]=b*x1*(x0-theta*x1)/h;expected[3,14]=x0**2
    expected[2,15]=b*x1**2/h;expected[3,15]=x0*x1
    expected[3,19]=x1**2
    source.zero(line-expected)
    # The line is all of D2; its only rank-one point is [1:0:0:0:0].
    source.zero(line[[2,3],[1,19]].det()-b*x1**3/h)
    point=changed(line,{x0:sp.Integer(1),x1:sp.Integer(0)})
    source.zero(point[:3,:]);source.zero(point[3,1]-1)
    print('four satellites h!=0: exact D2 line and D3 point PASS',flush=True)
    return dict(original_full_frames_reconstructed=True,
        geometric_units=['a','beta'],stratum_unit='h',
        D2='line y2=y3=y4=0',D3='point [1:0:0:0:0]',
        boundary_covered_by_global_homogeneous_minors=True,
        projected_mark_bounds=dict(D2=3,D3=1),
        assertion='Exact reduced low-degree support; no scheme-ideal equality asserted')


def quartics(verbose=False):
    data=source.model()
    operator,powers,denominator,monomials=source.relation_operator(data,4,False)
    assert operator.shape==(117,70)
    source.zero(denominator-source.a**12*source.beta**16)
    assert source.unit_on_chart(denominator,data['unit_factors'])
    certificate={}
    frame,context=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='cusp_double_satellite_four_quartics')
    assert certificate['rank']==61 and len(frame)==9
    print('four satellites all parameters: original quartic rank61 and uniform I4>=9 PASS',flush=True)
    return dict(original_shape=[117,70],denominator=str(denominator),
        parameters=list(map(str,data['parameters'])),generic_rank=61,
        generic_kernel_dimension=9,uniform_quartic_lower_bound=9,
        every_original_kernel_row_verified=True,
        uniformity='rank specialization on the integral base a*beta!=0',
        includes_h_zero=True,specialized_generic_frame_independence_claimed=False)


def verify(verbose=False):
    return dict(support=support(),quartics=quartics(verbose))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--verbose',action='store_true');args=parser.parse_args()
    result=verify(args.verbose)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
