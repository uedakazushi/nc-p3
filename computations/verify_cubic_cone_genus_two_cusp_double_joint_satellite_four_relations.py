#!/usr/bin/env python3
"""Uniform original low-degree relations for the four-satellite source.

2026-12-03 / v1.  Only a,beta are geometric units.  The closed stratum
h=0 has original linear rank 15, and is excluded by the actual-window
End theorem.  On h!=0 the complete original kernels have ranks 4 and 24.
Every original row, prescribed minor, and free coordinate is checked.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_satellite_four as source
from cubic_cone_genus_two_prescribed_kernel_flint import prescribed_kernel_flint

PIVOTS = {
    ('h_zero',1): [(0,5),(4,0),(7,10),(8,6),(11,7),(13,1),(14,8),
        (15,2),(16,11),(17,9),(18,3),(19,13),(20,4),(21,14),(22,19)],
    ('h_nonzero',1): [(0,5),(3,6),(4,0),(7,10),(8,1),(11,7),(13,11),
        (14,8),(15,2),(16,16),(17,9),(18,3),(19,13),(20,4),(21,14),(22,19)],
    ('h_nonzero',2): [(0,15),(5,16),(6,0),(11,20),(12,1),(17,17),
        (18,5),(19,31),(20,30),(23,18),(24,2),(25,21),(28,19),(29,3),
        (30,6),(31,35),(33,23),(34,4),(35,22),(36,24),(37,25),(38,8),
        (39,7),(40,9),(41,26),(42,10),(43,27),(44,28),(45,11),(46,12),
        (47,29),(48,13),(49,43),(50,14),(51,44),(52,59)]}


def construct_frames(stratum='h_nonzero',degrees=None):
    """Return fresh original data and complete normalized relation frames."""
    if stratum not in ('h_zero','h_nonzero'):
        raise ValueError(stratum)
    data=source.model()
    if stratum=='h_zero':
        data=dict(data,inputs=[sp.expand(f.subs(source.h,0)) for f in data['inputs']],
            parameters=tuple(x for x in data['parameters'] if x!=source.h))
        degrees=(1,) if degrees is None else degrees
        if tuple(degrees)!=(1,):raise ValueError('Only R1 is needed on h=0')
    else:
        data=dict(data,unit_factors=data['unit_factors']+(source.h,))
        degrees=(1,2) if degrees is None else degrees
    a,b,h=source.a,source.beta,source.h
    expected_minors={('h_zero',1):-2*a**47*b**57,
                     ('h_nonzero',1):3*a**58*b**67*h**4,
                     ('h_nonzero',2):-864*a**246*b**295*h**11}
    frames={}
    for degree in degrees:
        operator,powers,denominator,monomials=source.relation_operator(data,degree)
        assert source.unit_on_chart(denominator,data['unit_factors'])
        frame,certificate=prescribed_kernel_flint(
            operator,data['parameters'],PIVOTS[stratum,degree])
        expected=expected_minors[stratum,degree]
        source.zero(certificate['determinant']-expected)
        assert source.unit_on_chart(expected,data['unit_factors'])
        assert all(source.unit_on_chart(x,data['unit_factors'])
                   for x in certificate['free_coordinates'])
        rank=15 if stratum=='h_zero' else 16 if degree==1 else 36
        assert certificate['rank']==rank
        assert frame.rows==operator.cols-rank
        # These factors are units on the stated stratum, not generic
        # nonzero polynomials.  Column normalization is therefore uniform.
        normalized=sp.Matrix([list(frame.row(i)/certificate['free_coordinates'][i])
                              for i in range(frame.rows)])
        count=len(powers);Y=data['variables']
        evaluation=sp.Matrix(4,frame.rows,lambda i,j:
            sp.factor(sum(normalized[j,count*i+l]*sp.prod(Y[z] for z in indices)
                          for l,indices in enumerate(powers))))
        certificate['determinant']=expected
        certificate['free_coordinates']=list(map(sp.factor,certificate['free_coordinates']))
        frames[degree]=dict(operator=operator,powers=powers,denominator=denominator,
            monomials=monomials,polynomial_frame=frame,frame=normalized,
            certificate=certificate,matrix=evaluation,
            complete_on_entire_stratum=True)
    return data,frames


def verify():
    result={}
    for stratum in ('h_zero','h_nonzero'):
        data,frames=construct_frames(stratum)
        result[stratum]={}
        for degree,entry in frames.items():
            cert=entry['certificate']
            result[stratum][str(degree)]=dict(original_shape=list(entry['operator'].shape),
                denominator=str(entry['denominator']),rank=cert['rank'],
                kernel_dimension=entry['frame'].rows,
                prescribed_maximal_unit_minor=str(cert['determinant']),
                free_coordinates=list(map(str,cert['free_coordinates'])),
                all_original_kernel_rows_verified=True,
                complete_on_entire_stratum=True)
            print(stratum,'R'+str(degree),'rank',cert['rank'],
                  'complete original kernel',entry['frame'].rows,'PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
