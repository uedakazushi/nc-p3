#!/usr/bin/env python3
"""All-parameter original relation frames for four free successors.

2026-12-03 / v1. Geometric units b,b-1,b+1; the actual End theorem
excludes h=0 by rank15. On h!=0 every original row and unit minor is
checked, giving complete kernels of dimensions4,24 at every point.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_free_four as source
from cubic_cone_genus_two_prescribed_kernel_flint import prescribed_kernel_flint
zero=source.common.zero
unit_on_chart=source.common.unit_on_chart
PIVOTS={('h_zero', 1): [[14, 8], [22, 19], [8, 6], [7, 10], [13, 1], [15, 11], [17, 9], [19, 13], [20, 4], [21, 14], [0, 5], [4, 0], [18, 3], [11, 7], [16, 2]], ('h_nonzero', 1): [[22, 19], [14, 8], [17, 9], [19, 13], [20, 4], [21, 14], [0, 5], [6, 0], [7, 10], [18, 3], [3, 6], [8, 1], [16, 16], [11, 7], [13, 15], [15, 11]], ('h_nonzero', 2): [[0, 15], [5, 16], [6, 0], [16, 1], [22, 5], [52, 59], [11, 20], [51, 44], [21, 31], [17, 17], [18, 30], [49, 43], [27, 35], [23, 18], [24, 45], [50, 14], [32, 50], [28, 19], [29, 3], [31, 21], [47, 29], [36, 4], [40, 8], [33, 23], [34, 22], [35, 46], [37, 25], [38, 33], [39, 7], [44, 28], [48, 13], [46, 53], [43, 38], [41, 26], [42, 10], [45, 12]]}


def construct_frames(stratum='h_nonzero',degrees=None):
    if stratum not in ('h_zero','h_nonzero'):raise ValueError(stratum)
    data=source.model()
    if stratum=='h_zero':
        data=dict(data,inputs=[sp.expand(f.subs(source.h,0)) for f in data['inputs']],
            parameters=tuple(x for x in data['parameters'] if x!=source.h))
        degrees=(1,) if degrees is None else degrees
        if tuple(degrees)!=(1,):raise ValueError('Only linear rank needed on h=0')
    else:
        data=dict(data,unit_factors=data['unit_factors']+(source.h,))
        degrees=(1,2) if degrees is None else degrees
    b,h=source.b,source.h
    minors={('h_zero',1):-b**17*(b+1),('h_nonzero',1):b**20*h**3,
            ('h_nonzero',2):-2*b**86*h**11}
    frames={}
    for degree in degrees:
        operator,powers,denominator,monomials=source.relation_operator(data,degree)
        zero(denominator-b**degree)
        frame,cert=prescribed_kernel_flint(operator,data['parameters'],PIVOTS[stratum,degree])
        zero(cert['determinant']-minors[stratum,degree])
        assert unit_on_chart(cert['determinant'],data['unit_factors'])
        assert all(unit_on_chart(x,data['unit_factors']) for x in cert['free_coordinates'])
        rank=15 if stratum=='h_zero' else 16 if degree==1 else 36
        assert cert['rank']==rank and frame.rows==operator.cols-rank
        normalized=sp.Matrix([list(frame.row(i)/cert['free_coordinates'][i]) for i in range(frame.rows)])
        n=len(powers);Y=data['variables']
        evaluation=sp.Matrix(4,frame.rows,lambda i,j:sp.factor(sum(
            normalized[j,n*i+k]*sp.prod(Y[z] for z in indices)
            for k,indices in enumerate(powers))))
        cert['free_coordinates']=list(map(sp.factor,cert['free_coordinates']))
        frames[degree]=dict(operator=operator,powers=powers,denominator=denominator,
            monomials=monomials,frame=normalized,polynomial_frame=frame,
            certificate=cert,matrix=evaluation,complete_on_entire_stratum=True)
    return data,frames


def verify():
    result={}
    for stratum in ('h_zero','h_nonzero'):
        data,frames=construct_frames(stratum);result[stratum]={}
        for degree,entry in frames.items():
            c=entry['certificate']
            result[stratum][str(degree)]=dict(original_shape=list(entry['operator'].shape),
                denominator=str(entry['denominator']),rank=c['rank'],
                kernel_dimension=entry['frame'].rows,
                maximal_unit_minor=str(sp.factor(c['determinant'])),
                free_coordinates=list(map(str,c['free_coordinates'])),
                all_original_rows_checked=True,complete_on_entire_stratum=True)
            print(stratum,'degree',degree,'original rank',c['rank'],'complete frame PASS',flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--json',type=Path)
    args=p.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,indent=2)+'\n')
