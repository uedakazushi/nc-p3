#!/usr/bin/env python3
"""Global support containment and quartic obstruction for four free centres.

2026-12-03 / v1. The complete R1 frame forces D2 and D3 into one
projective line using homogeneous minors with geometric unit factors.
No precise D3 is needed, including b^2+b+1=0. Original I4 has generic
dimension9, so rank specialization gives I4>=9 everywhere. In an actual
window the finite quartic bound is at most5+3+sigma(3)=8.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_free_four as source
from verify_cubic_cone_genus_two_cusp_double_joint_free_four_relations import construct_frames
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
zero=source.common.zero


def support():
    data,frames=construct_frames(degrees=(1,))
    L=frames[1]['matrix'];y0,y1,y2,y3,y4=data['variables']
    b=source.b;k=(b+1)/b
    zero(L[:,1]-sp.Matrix([k*y3,-y4,y2,0]))
    zero(L[:,2]-sp.Matrix([k*y4,0,-y3,y2]))
    zero(L[:,3]-sp.Matrix([0,0,-y4,y3]))
    zero(L[[0,1,2],[1,2,3]].det()+k*y4**3)
    E=L.subs(y4,0)
    zero(E[[0,2,3],[1,2,3]].det()+k*y3**3)
    D=E.subs(y3,0)
    zero(D[[0,2,3],[0,1,2]].det()-y2**3)
    print('four free centres: all-parameter projective D2/D3 contained in one line PASS',flush=True)
    return dict(full_original_R1_reconstructed=True,
        D2_containment='y2=y3=y4=0',D3_containment='y2=y3=y4=0',
        global_homogeneous_minors=True,
        units_used=['b','b+1','h'],
        b_squared_plus_b_plus_one_not_inverted=True,
        exact_support_equality_claimed=False,
        actual_window_mark_bounds=dict(D2=3,D3=3))


def quartics(verbose=False):
    data=source.model()
    M,powers,denominator,monomials=source.relation_operator(data,4,False)
    assert M.shape==(117,70)
    zero(denominator-source.b**4)
    cert={}
    frame,ctx=polynomial_kernel_flint(M,data['parameters'],certificate=cert,
        native=True,verbose=verbose,name='cusp_double_free_four_quartics')
    assert cert['rank']==61 and len(frame)==9
    print('four free centres: original quartic rank61 and uniform I4>=9 PASS',flush=True)
    return dict(original_shape=[117,70],denominator=str(denominator),
        parameters=list(map(str,data['parameters'])),generic_rank=61,
        original_kernel_dimension=9,all_original_rows_verified=True,
        uniform_lower_bound=9,includes_h_zero=True,
        method='rank specialization on the integral geometric parameter base',
        specialized_generic_frame_independence_claimed=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--json',type=Path)
    p.add_argument('--verbose',action='store_true');args=p.parse_args()
    result=dict(support=support(),quartics=quartics(args.verbose))
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,indent=2)+'\n')
