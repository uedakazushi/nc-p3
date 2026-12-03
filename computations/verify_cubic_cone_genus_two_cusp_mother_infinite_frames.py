#!/usr/bin/env python3
"""Uniform complete R1/R2 frames on all six cuspidal mother-infinity charts.

2026-12-03 / v1. This verifier sets g12=1 and keeps every other joint
and root coefficient, including repeated/zero roots. Fixed ORIGINAL
pivot pairs reconstruct all rows from H5; all selected maximal minors
and all free coordinates are nonzero constants. Hence the ranks16/36
and the kernel frames4/24 hold at every parameter point, not only
generically. This is a low-degree relation statement, not an exclusion.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_mother_infinite as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOTS={('r_infinity', 'finite', 1): [(19, 19), (2, 0), (5, 1), (14, 16), (0, 7), (3, 8), (1, 5), (11, 11), (12, 9), (16, 4), (18, 14), (17, 18), (4, 6), (7, 12), (10, 13), (8, 3)], ('r_infinity', 'finite', 2): [(44, 59), (3, 0), (12, 5), (26, 50), (39, 53), (7, 1), (0, 24), (17, 27), (4, 25), (2, 15), (21, 35), (41, 14), (43, 44), (1, 17), (16, 45), (30, 8), (6, 16), (27, 28), (11, 30), (36, 38), (42, 58), (38, 56), (5, 18), (9, 39), (18, 26), (34, 29), (25, 4), (14, 40), (28, 41), (33, 13), (31, 57), (19, 11), (23, 42), (10, 12), (15, 10), (24, 19)], ('r_infinity', 'simple_infinity', 1): [(2, 0), (14, 15), (11, 10), (8, 2), (19, 19), (0, 6), (3, 8), (1, 5), (16, 4), (7, 7), (4, 3), (12, 9), (18, 14), (13, 12), (10, 16), (15, 18)], ('r_infinity', 'simple_infinity', 2): [(3, 0), (26, 45), (21, 30), (39, 49), (44, 59), (16, 2), (0, 20), (17, 27), (4, 22), (2, 15), (30, 4), (41, 14), (1, 16), (6, 3), (36, 34), (43, 44), (5, 18), (27, 28), (25, 32), (20, 9), (9, 21), (33, 48), (10, 17), (15, 46), (34, 29), (18, 23), (31, 57), (38, 41), (42, 58), (19, 19), (29, 39), (14, 50), (23, 42), (28, 26), (24, 11), (32, 43)], ('r_infinity', 'double_infinity', 1): [(19, 19), (2, 0), (12, 8), (14, 15), (11, 10), (18, 14), (16, 4), (17, 13), (0, 6), (3, 7), (15, 9), (13, 3), (10, 12), (7, 11), (1, 5), (4, 2)], ('r_infinity', 'double_infinity', 2): [(44, 59), (39, 49), (43, 44), (3, 0), (26, 45), (21, 30), (41, 14), (42, 43), (38, 13), (40, 29), (37, 28), (0, 20), (17, 24), (34, 27), (4, 21), (35, 12), (32, 38), (28, 37), (31, 26), (23, 23), (27, 25), (18, 22), (36, 34), (2, 15), (30, 4), (25, 3), (1, 16), (6, 2), (33, 11), (20, 46), (9, 35), (19, 18), (5, 6), (14, 36), (10, 9), (24, 8)], ('tau_infinity', 'finite', 1): [(1, 5), (2, 0), (13, 9), (20, 19), (18, 14), (0, 7), (3, 8), (8, 10), (12, 15), (5, 1), (15, 16), (17, 4), (16, 18), (4, 6), (7, 12), (11, 13)], ('tau_infinity', 'finite', 2): [(2, 15), (3, 0), (44, 59), (7, 1), (11, 30), (16, 45), (42, 44), (0, 24), (18, 27), (36, 29), (4, 25), (12, 5), (27, 50), (20, 19), (34, 49), (30, 34), (1, 17), (28, 28), (5, 18), (6, 3), (19, 26), (22, 46), (9, 39), (31, 8), (38, 53), (40, 14), (39, 58), (26, 4), (25, 48), (32, 57), (21, 33), (10, 32), (37, 43), (24, 42), (29, 13), (14, 12)], ('tau_infinity', 'simple_infinity', 1): [(1, 5), (2, 0), (12, 9), (19, 19), (17, 14), (0, 6), (3, 8), (8, 10), (11, 15), (14, 2), (18, 17), (4, 3), (16, 4), (15, 18), (7, 7), (10, 13)], ('tau_infinity', 'simple_infinity', 2): [(2, 15), (3, 0), (11, 30), (15, 45), (20, 2), (41, 59), (39, 44), (0, 20), (16, 27), (32, 9), (38, 54), (33, 29), (4, 22), (31, 49), (18, 19), (27, 34), (1, 16), (6, 3), (25, 28), (28, 47), (5, 18), (35, 11), (40, 56), (24, 4), (23, 48), (10, 17), (9, 21), (14, 33), (17, 23), (37, 14), (36, 58), (29, 57), (26, 26), (13, 37), (22, 42), (30, 43)], ('tau_infinity', 'double_infinity', 1): [(19, 19), (1, 5), (2, 0), (12, 8), (17, 4), (18, 14), (8, 10), (11, 15), (16, 13), (0, 6), (3, 7), (14, 9), (7, 11), (4, 2), (10, 12), (13, 3)], ('tau_infinity', 'double_infinity', 2): [(41, 59), (2, 15), (3, 0), (27, 4), (39, 14), (40, 44), (11, 30), (15, 45), (33, 49), (38, 43), (36, 29), (34, 28), (0, 20), (16, 24), (30, 34), (31, 27), (4, 21), (18, 18), (22, 19), (26, 33), (37, 13), (1, 16), (6, 2), (24, 25), (23, 3), (5, 17), (9, 35), (17, 22), (28, 26), (14, 32), (10, 31), (35, 12), (32, 11), (13, 50), (25, 10), (21, 23)]}
MINORS={('r_infinity', 'finite', 1): -1, ('r_infinity', 'finite', 2): -1, ('r_infinity', 'simple_infinity', 1): -1, ('r_infinity', 'simple_infinity', 2): 1, ('r_infinity', 'double_infinity', 1): 1, ('r_infinity', 'double_infinity', 2): 1, ('tau_infinity', 'finite', 1): 1, ('tau_infinity', 'finite', 2): 2, ('tau_infinity', 'simple_infinity', 1): -1, ('tau_infinity', 'simple_infinity', 2): -1, ('tau_infinity', 'double_infinity', 1): -1, ('tau_infinity', 'double_infinity', 2): -1}


def construct_frames(chart,roots):
    data=source.model(chart,roots,'normalized');results={}
    for degree in (1,2):
        key=(chart,roots,degree)
        operator,powers,denominator,monomials=source.relation_operator(data,degree)
        frame,certificate=prescribed_kernel(operator,data['parameters'],PIVOTS[key])
        assert certificate['rank']==(16 if degree==1 else 36)
        assert frame.shape==((4,20) if degree==1 else (24,60))
        assert s.cancel(certificate['determinant']-MINORS[key])==0
        assert all(s.sympify(z).is_number and z!=0 for z in certificate['free_coordinates'])
        Y=data['variables']
        N=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,len(powers)*i+k]*
              s.prod(Y[z] for z in term) for k,term in enumerate(powers)))
        results[degree]=dict(operator=operator,powers=powers,frame=frame,
            N=N,certificate=certificate,denominator=denominator,monomials=monomials)
    return data,results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--chart',choices=source.CHARTS+('all',),default='all')
    parser.add_argument('--roots',choices=source.ROOTS+('all',),default='all')
    parser.add_argument('--json',type=Path);args=parser.parse_args();output=[]
    for chart in source.CHARTS if args.chart=='all' else (args.chart,):
        for roots in source.ROOTS if args.roots=='all' else (args.roots,):
            data,results=construct_frames(chart,roots)
            output.append(dict(chart=chart,roots=roots,g12=1,
                frames={str(d):dict(operator_shape=list(R['operator'].shape),
                    rank=R['certificate']['rank'],kernel_dimension=R['frame'].rows,
                    original_constant_minor=str(R['certificate']['determinant']),
                    all_free_coordinates_constant_units=True)
                    for d,R in results.items()}))
            print('PASS constant-unit complete frames:',chart,roots,flush=True)
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
        results=output,scope='all parameters on the six original g12=1 charts'),
        ensure_ascii=False,indent=2)+'\n')
