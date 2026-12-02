#!/usr/bin/env python3
"""Uniform original quadratic relation frames, one finite root h and infinity.

2026-12-03 / v1. All allowed parameters are retained. Each original 48-by-60
coefficient operator has rank 36 and a polynomial 24-row kernel frame over
the whole parameter base. The only nonzero assumptions are r*tau*(r-tau)
for node and tau*(tau-1) for cusp. Double infinity is not included.
The prescribed pivot pairs are the entire input certificate; no cache or
specialization is read. The actual-window hypothesis is not used here.
"""
from __future__ import annotations
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_nontriangular_infinite_source as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOT_PAIRS = {
    'node': [(3, 0), (0, 20), (9, 27), (4, 22), (2, 15), (7, 30), (13, 45), (30, 3), (1, 16), (15, 42), (39, 59), (42, 29), (26, 44), (5, 35), (12, 4), (6, 31), (10, 23), (33, 49), (38, 18), (18, 32), (11, 33), (34, 17), (37, 19), (17, 34), (36, 14), (21, 43), (41, 57), (40, 58), (16, 26), (43, 28), (45, 25), (32, 41), (23, 39), (19, 2), (24, 9), (28, 11)],
    'cusp': [(47, 59), (3, 0), (0, 20), (18, 27), (4, 22), (2, 15), (27, 45), (45, 14), (41, 49), (11, 30), (35, 4), (46, 44), (1, 16), (6, 3), (5, 18), (28, 28), (9, 21), (10, 17), (36, 29), (38, 34), (19, 23), (32, 57), (31, 32), (15, 46), (20, 19), (43, 41), (44, 58), (25, 48), (14, 37), (24, 42), (29, 26), (33, 43), (30, 54), (16, 1), (21, 9), (34, 11)],
}


def quadratic_operator(data):
    variables=data['source_variables']
    ring=sp.QQ.poly_ring(*data['parameters'])
    input_polys=[sp.Poly(f,*variables) for f in data['inputs']]
    denominator=sp.lcm([sp.denom(c) for f in input_polys for c in f.coeffs()])
    assert source.unit_on_chart(denominator,data['kind'])
    inputs=[sp.Poly(sp.expand(f.as_expr()*denominator),*variables,domain=ring)
            for f in input_polys]
    kernels=[sp.Poly(f,*variables,domain=ring) for f in data['old_kernel']]
    powers=list(combinations_with_replacement(range(5),2))
    products=[(k*inputs[i]*inputs[j]).as_dict() for k in kernels for i,j in powers]
    monomials=sorted(set().union(*(p.keys() for p in products)))
    return sp.Matrix([[p.get(m,0) for p in products] for m in monomials]),powers,denominator**2


def construct_frame(kind):
    data=source.model(kind)
    operator,powers,denominator=quadratic_operator(data)
    assert operator.shape==(48,60)
    frame,certificate=prescribed_kernel(operator,data['parameters'],PIVOT_PAIRS[kind])
    assert frame.shape==(24,60) and certificate['rank']==36
    r,tau=source.r,source.tau
    expected=(-r**79*tau**157*(r-tau)**8 if kind=='node'
              else -2*tau**307*(tau-1)**8)
    assert sp.cancel(certificate['determinant']-expected)==0
    assert source.unit_on_chart(expected,kind)
    assert all(source.unit_on_chart(x,kind) for x in certificate['free_coordinates'])
    variables=data['variables']
    N=sp.Matrix(4,24,lambda i,j:sum(frame[j,15*i+k]*variables[p]*variables[q]
                    for k,(p,q) in enumerate(powers)))
    return dict(data=data,operator=operator,frame=frame,N=N,
                certificate=certificate,powers=powers,denominator=denominator)


def verify(kind):
    result=construct_frame(kind)
    certificate=result['certificate']
    return dict(kind=kind,scope='one finite root h and one infinity, all allowed parameters',
       operator_shape=list(result['operator'].shape),
       full_operator_rank_everywhere=36,full_quadratic_kernel_dimension_everywhere=24,
       original_maximal_minor=str(sp.factor(certificate['determinant'])),
       original_identities_verified=True,all_free_coordinates_are_units=True,
       actual_window_used=False,double_infinity_included=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind',choices=['node','cusp','both'],default='both')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    results=[]
    for kind in (['node','cusp'] if args.kind=='both' else [args.kind]):
        results.append(verify(kind))
        print('PASS',kind,'all parameters: full original R2 kernel dimension 24;',
              'rank 36 with unit original minor.',flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            arithmetic='exact original coefficient rings; fixed pivot certificate, no cache',
            results=results),ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
