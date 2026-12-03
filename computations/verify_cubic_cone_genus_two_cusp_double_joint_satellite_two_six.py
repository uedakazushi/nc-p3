#!/usr/bin/env python3
"""Uniform original H6 relations on the n0=2 satellite rank-drop boundary.

2026-12-03 / v1.  Rebuilds the source and all original operators, retaining
rho=0,c=0.  Fixed pivot indices are certificates, never cached kernel rows.
No H5 endomorphism theorem or actual-window exclusion is asserted.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_satellite_two_six as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOTS={'linear': {'1_1': [[0, 6], [5, 0], [4, 7], [9, 1], [16, 3], [19, 17], [7, 8], [11, 10], [14, 11], [18, 5], [15, 4], [13, 2], [12, 9], [17, 16], [20, 21], [21, 23]], '2_1': [[0, 21], [9, 0], [6, 22], [13, 27], [15, 1], [20, 6], [40, 15], [11, 23], [33, 39], [49, 83], [17, 25], [23, 32], [24, 30], [25, 48], [18, 28], [31, 8], [19, 2], [27, 3], [46, 78], [30, 69], [35, 36], [43, 57], [44, 81], [26, 7], [28, 34], [41, 60], [37, 40], [29, 31], [36, 12], [38, 18], [34, 37], [39, 16], [47, 62], [45, 20], [42, 19], [48, 80]], '2_0': [[0, 0], [6, 1], [10, 2], [12, 6], [15, 4], [18, 3], [16, 7], [28, 15], [26, 18], [19, 11], [20, 9], [21, 8], [23, 13], [24, 10], [25, 12], [27, 16], [29, 19], [31, 20], [30, 17]]}, 'square': {'1_1': [[22, 23], [19, 16], [21, 17], [11, 9], [14, 10], [17, 11], [20, 5], [15, 3], [18, 4], [0, 6], [5, 0], [4, 7], [12, 13], [7, 8], [9, 1], [13, 2]], '2_1': [[52, 83], [51, 62], [49, 61], [50, 20], [47, 41], [44, 40], [48, 19], [33, 36], [37, 37], [41, 38], [45, 17], [0, 21], [9, 0], [6, 22], [42, 16], [34, 31], [24, 29], [38, 15], [29, 30], [28, 33], [13, 27], [11, 23], [17, 24], [23, 25], [14, 42], [20, 6], [43, 14], [18, 28], [30, 8], [25, 32], [19, 2], [26, 3], [31, 4], [35, 9], [36, 5], [39, 10]], '2_0': [[33, 19], [34, 20], [29, 16], [31, 17], [26, 15], [0, 0], [10, 2], [15, 3], [6, 1], [12, 6], [16, 7], [20, 8], [30, 14], [23, 12], [24, 9], [19, 4], [21, 11], [25, 5], [27, 10]]}}


def quadrics(chart):
    A,B,C,D,E,F=source.Y
    r,c=source.rho,source.c
    if chart=='linear':
        return [A*F+3*B*D-2*B*E+r*B*F-C*C+r*C*D-2*r*C*E
            -r*r*D*D-3*c*D*E+r*r*D*E+6*c*r*D*F-r*r*E*E
            -3*c*r*E*F+3*c*c*F*F+2*c*r*r*F*F,
            C*F-2*D*E+2*r*D*F+E*E-r*E*F+(2*c+r*r)*F*F]
    return [2*B*F-C*E-r*C*F-D*D-r*D*E,D*F-E*E]


def construct_frames(chart='linear',verify_source=True):
    data=source.model(chart,verify_source)
    frames={}
    for degree in (1,2):
        original,powers,den,_=source.relation_operator(data,degree,True)
        frame,cert=prescribed_kernel(original,data['parameters'],PIVOTS[chart][f'{degree}_1'])
        assert cert['rank']==(16 if degree==1 else 36)
        assert cert['determinant'].is_number and cert['determinant']!=0
        assert all(x.is_number and x!=0 for x in cert['free_coordinates'])
        mon=[sp.prod(data['variables'][i] for i in pp) for pp in powers]
        matrix=sp.Matrix(4,frame.rows,lambda i,j:
            sp.expand(sum(frame[j,i*len(mon)+k]*m for k,m in enumerate(mon))))
        frames[degree]=dict(matrix=matrix,frame=frame,certificate=cert,
                            original_shape=list(original.shape))
    return data,frames


def verify():
    result={'normalization':source.verify_normalization(),'charts':{}}
    for chart in ('linear','square'):
        data,frames=construct_frames(chart)
        original,powers,_,_=source.relation_operator(data,2,False)
        frame,cert=prescribed_kernel(original,data['parameters'],PIVOTS[chart]['2_0'])
        assert cert['rank']==19 and frame.rows==2
        assert cert['determinant'].is_number and cert['determinant']!=0
        assert all(x.is_number and x!=0 for x in cert['free_coordinates'])
        qs=quadrics(chart)
        for q in qs:
            source.zero(q.subs(dict(zip(source.Y,data['inputs'])),simultaneous=True))
        mon=[sp.prod(source.Y[i] for i in pp) for pp in powers]
        qcoeff=sp.Matrix([[sp.Poly(q,*source.Y).coeff_monomial(m) for m in mon] for q in qs])
        selected=([mon.index(source.Y[0]*source.Y[5]),mon.index(source.Y[2]*source.Y[5])]
                  if chart=='linear' else [mon.index(source.Y[1]*source.Y[5]),mon.index(source.Y[3]*source.Y[5])])
        assert sp.factor(qcoeff[:,selected].det()) in (sp.Integer(1),sp.Integer(2))
        entry=dict(source_dimension=6,source_coefficient_minor=-1,
            parameters=list(map(str,data['parameters'])),inverted_parameters=[],
            scalar_quadratic_kernel_dimension=2,quadrics=list(map(str,qs)),
            scalar_quadratic_original_minor=str(cert['determinant']),
            relation_operators={})
        for degree,f in frames.items():
            certificate=f['certificate']
            entry['relation_operators'][str(degree)]=dict(
                original_shape=f['original_shape'],rank=certificate['rank'],
                kernel_dimension=f['frame'].rows,
                original_minor=str(certificate['determinant']),
                all_original_kernel_rows_verified=True,
                free_coefficient_values=list(map(str,certificate['free_coordinates'])))
        result['charts'][chart]=entry
        print('satellite n0=2 H6 '+chart+': original uniform kernels 8/48 and scalar quadrics 2 PASS',flush=True)
    result['actual_window_exclusion_claimed']=False
    result['H5_endomorphism_theorem_used']=False
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
