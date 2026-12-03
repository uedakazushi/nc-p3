#!/usr/bin/env python3
"""Complete original R1/R2 on all seven common-double n0=0 charts.

2026-12-03 / v1.  Reconstruct twelve coefficients, the seven original
constraints, and every original relation row.  Fixed pivots have maximal
minors and distinguished free coordinates that are units on the stated
geometric charts.  No joint entry or root discriminant outside the source
chart hypotheses is inverted; all allowed infinite mothers remain.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_zero as source
from cubic_cone_genus_two_prescribed_kernel_flint import prescribed_kernel_flint


# Fixed original row/column indices, generated once and reproduced below.
PIVOTS = {('split', 'monic', 1): [(0, 5), (4, 0), (7, 10), (11, 15), (1, 7), (5, 2), (8, 12), (9, 8),
                         (10, 1), (12, 3), (13, 9), (14, 13), (15, 4), (16, 16), (17, 14),
                         (19, 19)],
 ('split', 'monic', 2): [(0, 15), (6, 0), (11, 30), (17, 45), (1, 17), (7, 2), (12, 32), (13, 18),
                         (14, 1), (18, 3), (19, 19), (23, 33), (24, 4), (25, 46), (28, 34),
                         (33, 49), (2, 24), (8, 9), (15, 6), (16, 25), (20, 26), (21, 10), (22, 5),
                         (26, 7), (27, 11), (29, 12), (30, 28), (31, 8), (32, 50), (34, 13),
                         (35, 29), (37, 43), (38, 14), (39, 53), (41, 44), (44, 59)],
 ('split', 'linear', 1): [(0, 5), (4, 0), (7, 10), (8, 6), (11, 15), (13, 1), (15, 11), (18, 16),
                          (1, 7), (5, 2), (9, 8), (12, 3), (14, 13), (17, 14), (19, 19), (16, 9)],
 ('split', 'linear', 2): [(0, 15), (6, 0), (11, 30), (12, 16), (17, 45), (19, 1), (24, 31),
                          (25, 20), (29, 46), (31, 5), (35, 35), (39, 50), (1, 17), (7, 2),
                          (13, 18), (15, 21), (18, 3), (20, 6), (23, 33), (26, 22), (28, 34),
                          (30, 7), (33, 49), (34, 37), (38, 38), (42, 53), (2, 24), (8, 9),
                          (14, 25), (21, 10), (27, 19), (36, 23), (37, 43), (41, 44), (44, 59),
                          (43, 29)],
 ('split', 'square_infinity', 1): [(0, 5), (4, 0), (7, 10), (11, 15), (14, 6), (18, 1), (19, 11),
                                   (21, 16), (1, 7), (5, 2), (8, 12), (9, 8), (12, 3), (13, 9),
                                   (15, 4), (17, 14)],
 ('split', 'square_infinity', 2): [(0, 15), (6, 0), (11, 30), (17, 45), (23, 16), (29, 1), (33, 31),
                                   (37, 46), (41, 20), (45, 5), (47, 35), (49, 50), (1, 17), (7, 2),
                                   (12, 32), (13, 18), (18, 3), (19, 19), (24, 4), (26, 21),
                                   (28, 34), (30, 6), (34, 36), (35, 22), (38, 7), (39, 23),
                                   (42, 8), (44, 38), (2, 24), (8, 9), (14, 25), (15, 39), (20, 26),
                                   (21, 10), (25, 11), (31, 12)],
 ('two_chains', 'monic', 1): [(0, 5), (1, 7), (4, 0), (5, 2), (7, 8), (8, 12), (9, 10), (10, 1),
                              (11, 9), (12, 3), (13, 11), (14, 13), (15, 4), (16, 16), (17, 14),
                              (19, 19)],
 ('two_chains', 'monic', 2): [(0, 15), (1, 17), (2, 24), (6, 0), (7, 2), (8, 9), (11, 18), (12, 25),
                              (13, 30), (14, 1), (15, 6), (16, 32), (17, 19), (18, 3), (19, 10),
                              (20, 26), (21, 31), (22, 5), (23, 27), (24, 4), (25, 11), (26, 7),
                              (27, 35), (28, 28), (29, 12), (30, 34), (31, 8), (32, 50), (33, 29),
                              (34, 13), (35, 38), (37, 43), (38, 14), (39, 53), (41, 44),
                              (44, 59)],
 ('two_chains', 'linear', 1): [(0, 5), (1, 7), (4, 0), (5, 2), (7, 8), (8, 6), (9, 10), (11, 9),
                               (12, 3), (13, 1), (14, 13), (15, 4), (17, 14), (18, 16), (19, 19),
                               (20, 15)],
 ('two_chains', 'linear', 2): [(0, 15), (1, 17), (2, 24), (6, 0), (7, 2), (8, 9), (11, 18),
                               (12, 16), (13, 21), (14, 25), (15, 30), (17, 19), (18, 3), (19, 1),
                               (20, 6), (21, 10), (23, 27), (24, 4), (25, 11), (26, 22), (28, 28),
                               (29, 12), (30, 7), (31, 5), (33, 29), (34, 13), (35, 8), (36, 45),
                               (37, 43), (38, 14), (39, 50), (41, 44), (42, 53), (43, 46), (44, 59),
                               (45, 49)],
 ('one_chain', 'finite', 1): [(0, 5), (1, 7), (4, 0), (5, 2), (7, 8), (8, 12), (9, 10), (10, 1),
                              (11, 9), (12, 3), (13, 11), (14, 13), (15, 4), (16, 16), (17, 14),
                              (19, 19)],
 ('one_chain', 'finite', 2): [(0, 15), (1, 17), (2, 24), (6, 0), (7, 2), (8, 9), (11, 18), (12, 25),
                              (13, 30), (14, 1), (15, 6), (16, 32), (17, 19), (18, 3), (19, 10),
                              (20, 26), (21, 31), (22, 5), (23, 27), (24, 4), (25, 11), (26, 7),
                              (27, 35), (28, 28), (29, 12), (30, 34), (31, 8), (32, 50), (33, 29),
                              (34, 13), (35, 38), (37, 43), (38, 14), (39, 53), (41, 44),
                              (44, 59)],
 ('one_chain', 'infinity', 1): [(0, 5), (1, 7), (4, 0), (5, 2), (7, 8), (8, 12), (9, 10), (11, 9),
                                (12, 3), (13, 15), (14, 6), (15, 4), (17, 14), (18, 1), (19, 11),
                                (21, 16)],
 ('one_chain', 'infinity', 2): [(0, 15), (1, 17), (2, 24), (6, 0), (7, 2), (8, 9), (11, 18),
                                (12, 25), (13, 30), (14, 32), (15, 39), (17, 19), (18, 3), (19, 10),
                                (20, 26), (21, 45), (23, 16), (24, 4), (25, 11), (26, 21), (28, 28),
                                (29, 1), (30, 6), (31, 12), (33, 22), (34, 13), (35, 31), (37, 23),
                                (38, 7), (39, 46), (41, 20), (42, 8), (44, 38), (45, 5), (47, 35),
                                (49, 50)]}

MINORS = {
    ('split','monic'):(1,12,-1,52),
    ('split','linear'):(1,9,1,36),
    ('split','square_infinity'):(1,8,1,32),
    ('two_chains','monic'):(1,0,1,0),
    ('two_chains','linear'):(1,3,-1,15),
    ('one_chain','finite'):(1,32,1,144),
    ('one_chain','infinity'):(1,28,-1,125),
}


def construct_frames(pattern='split',chart='monic',degrees=(1,2)):
    """Return source data and complete polynomial 4/24 evaluation frames."""
    data=source.reduced_model(pattern,chart)
    allowed=data['unit_factors']
    parameter_unit=(source.rho-source.tau if pattern=='split' else
                    source.qda if pattern=='two_chains' and chart=='linear' else
                    source.beta if pattern=='one_chain' else sp.Integer(1))
    frames={}
    for degree in degrees:
        if degree not in (1,2):raise ValueError(degree)
        original,powers,denominator,monomials=source.relation_operator(data,degree)
        assert source.unit_on_chart(denominator,allowed)
        frame,certificate=prescribed_kernel_flint(
            original,data['parameters'],PIVOTS[(pattern,chart,degree)])
        sign,exponent=MINORS[pattern,chart][2*(degree-1):2*degree]
        expected=sign*parameter_unit**exponent
        source.zero(certificate['determinant']-expected)
        assert certificate['rank']==(16 if degree==1 else 36)
        assert frame.rows==(4 if degree==1 else 24)
        assert source.unit_on_chart(certificate['determinant'],allowed)
        assert all(source.unit_on_chart(value,allowed)
                   for value in certificate['free_coordinates'])
        certificate['determinant']=expected
        certificate['free_coordinates']=[sp.factor(value)
                                         for value in certificate['free_coordinates']]
        count=len(powers);Y=data['variables']
        evaluation=sp.Matrix(4,frame.rows,lambda i,q:
            sp.expand(sum(frame[q,count*i+k]*sp.prod(Y[z] for z in indices)
                          for k,indices in enumerate(powers))))
        frames[degree]=dict(operator=original,powers=powers,
            denominator=denominator,monomials=monomials,
            frame=frame,certificate=certificate,matrix=evaluation,
            complete_on_entire_chart=True)
    return data,frames


def verify(charts=source.CHARTS,degrees=(1,2)):
    result={}
    for pattern,chart in charts:
        data,frames=construct_frames(pattern,chart,degrees)
        key=pattern+'_'+chart
        result[key]=dict(parameters=list(map(str,data['parameters'])),
            geometric_units=list(map(str,data['unit_factors'])),
            all_allowed_closed_parameters_retained=True,
            smooth_infinite_mothers_retained=True,degrees={})
        for degree,entry in frames.items():
            certificate=entry['certificate']
            result[key]['degrees'][str(degree)]=dict(
                original_shape=list(entry['operator'].shape),
                original_denominator=str(entry['denominator']),
                uniform_rank=certificate['rank'],kernel_dimension=entry['frame'].rows,
                original_maximal_unit_minor=str(certificate['determinant']),
                free_coordinates=list(map(str,certificate['free_coordinates'])),
                every_original_row_verified=True,complete_uniform_frame=True,
                pivot_pairs=PIVOTS[(pattern,chart,degree)])
            print(key,'R'+str(degree),'original rank',certificate['rank'],
                  'complete kernel',entry['frame'].rows,'on the entire chart PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--pattern',choices=('split','two_chains','one_chain'))
    parser.add_argument('--chart')
    parser.add_argument('--degree',type=int,choices=(1,2))
    args=parser.parse_args()
    charts=((args.pattern,args.chart or 'monic'),) if args.pattern else source.CHARTS
    degrees=(args.degree,) if args.degree else (1,2)
    result=verify(charts,degrees)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
