#!/usr/bin/env python3
"""Negative-section common zeros and the compact line-stratum quartics.

2026-12-03 / v1. Every boundary is checked on complete original R1/R2,
not on an incomplete specialization of a generic frame. The uniform I4
bound is by rank specialization of the original affine-family operator.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_compact as compact
from verify_cubic_cone_genus_two_cusp_double_joint_zero_relations import construct_frames
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint

BOUNDARIES=(('split','linear'),('split','square_infinity'),
            ('two_chains','linear'),('one_chain','infinity'))


def negative_section_common_zeros():
    result={}
    for pattern,chart in BOUNDARIES:
        data,frames=construct_frames(pattern,chart)
        point=dict(zip(data['variables'],(1,0,0,0,0)))
        for degree,entry in frames.items():
            value=entry['matrix'].subs(point)
            assert value==sp.zeros(4,4 if degree==1 else 24)
        result[pattern+'_'+chart]=dict(complete_original_frames=True,
            all_linear_and_quadratic_entries_zero=True,
            point=[1,0,0,0,0],all_geometric_chart_units_retained=True)
        print(pattern,chart,'full original R1/R2 vanish at Pa PASS',flush=True)
    return result


def line_quartic_bound(verbose=False):
    data=compact.model()
    data['inputs']=[sp.expand(f.subs(compact.p,compact.u)) for f in data['inputs']]
    data['parameters']=tuple(x for x in data['parameters'] if x!=compact.p)
    matrix,_,denominator,_=compact.relation_operator(data,4,False)
    assert matrix.shape==(117,70) and denominator==1
    certificate={}
    frame,_=polynomial_kernel_flint(matrix,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='cusp_double_zero_compact_line_quartics')
    assert certificate['rank']==62 and len(frame)==8
    return dict(original_shape=[117,70],original_denominator=1,
        parameters=list(map(str,data['parameters'])),
        closed_condition='p=u',generic_rank=62,uniform_quartic_lower_bound=8,
        all_original_kernel_rows_verified=True,
        uniform_bound_uses='rank specialization over the entire eight-dimensional affine base',
        specialized_generic_frame_independence_claimed=False)


def verify(verbose=False):
    result={'negative_section':negative_section_common_zeros(),
            'compact_line':line_quartic_bound(verbose)}
    print('compact p=u: original rank62 and uniform I4>=8 PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args();result=verify(args.verbose)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
