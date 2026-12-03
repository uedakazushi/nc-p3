#!/usr/bin/env python3
"""Exact projective low-degree support of the satellite H6 boundary.

2026-12-03 / v1.  Rebuilds the original 8/48 relation frames on both
affine parameter charts.  D2 consists of two points and D3 is empty.
The target is P5 and a four-input projection has a line centre.  No
five-input quartic bound or actual-window exclusion is invoked here.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_satellite_two_six as source
from verify_cubic_cone_genus_two_cusp_double_joint_satellite_two_six import construct_frames


def changed(matrix,substitution):
    return matrix.applyfunc(lambda f:sp.expand(f.xreplace(substitution)))


def schur(matrix,rows,columns):
    other=[i for i in range(4) if i not in rows]
    pivot=matrix[rows,columns]
    assert pivot.det().is_number and pivot.det()!=0
    return (matrix[other,:]-matrix[other,columns]*pivot.inv()*matrix[rows,:]).applyfunc(sp.expand)


def linear_chart():
    data,frames=construct_frames('linear')
    L,N=frames[1]['matrix'],frames[2]['matrix'];M=L.row_join(N)
    A,B,C,D,E,F=data['variables'];rho=source.rho
    assert M.shape==(4,56)
    source.zero(L[[0,1,2],[2,3,7]].det()+F**3)
    f_zero=changed(L,{F:sp.Integer(0)})
    source.zero(f_zero[[0,2,3],[5,6,7]].det()+E**3)
    fe_zero=changed(f_zero,{E:sp.Integer(0)})
    # D!=0 chart: a constant 2x2 pivot, followed by three unit equations.
    d_one=changed(fe_zero,{D:sp.Integer(1)})
    R=schur(d_one,[1,2],[1,3])
    source.zero(R[0,4]+C-2*rho)
    source.zero(R[0,0]+2*B-C*rho)
    solved=changed(R,{C:2*rho,B:rho**2})
    source.zero(solved[1,4]-2*A)
    # D=0 chart is exhausted by two further homogeneous cubic minors.
    fed_zero=changed(fe_zero,{D:sp.Integer(0)})
    source.zero(fed_zero[[1,2,3],[0,2,6]].det()-2*C**3)
    fedc_zero=changed(fed_zero,{C:sp.Integer(0)})
    source.zero(fedc_zero[[0,2,3],[0,1,5]].det()+2*B**3)
    # Verify every original quadratic column at both remaining points.
    Pa=dict(zip(data['variables'],map(sp.Integer,(1,0,0,0,0,0))))
    Q=dict(zip(data['variables'],(sp.Integer(0),rho**2,2*rho,sp.Integer(1),sp.Integer(0),sp.Integer(0))))
    Mp=changed(M,Pa);Mq=changed(M,Q)
    source.zero(Mp[:2,:])
    source.zero(Mp[[2,3],[0,4]].det()-4)
    source.zero(Mq[[1,2],[1,3]].det()+1)
    source.zero(schur(Mq,[1,2],[1,3]))
    print('satellite H6 linear: complete original D2 two points, D3 empty PASS',flush=True)
    return dict(parameters=list(map(str,data['parameters'])),inverted_parameters=[],
        D2=['[1:0:0:0:0:0]','[0:rho^2:2*rho:1:0:0]'],
        D3='empty',point_rank_minors=[4,-1],
        entire_original_quadratic_frame_checked=True)


def square_chart():
    data,frames=construct_frames('square')
    L,N=frames[1]['matrix'],frames[2]['matrix'];M=L.row_join(N)
    A,B,C,D,E,F=data['variables'];rho=source.rho
    assert M.shape==(4,56)
    # F!=0: normalize F=1; the pivot is constant throughout this chart.
    f_one=changed(L,{F:sp.Integer(1)})
    R=schur(f_one,[1,2],[2,7])
    source.zero(R[0,5]+2*(E-rho))
    source.zero(R[0,4]+D-rho**2)
    source.zero(R[1,4]-B)
    source.zero(R[1,5]-C-D*E)
    solved=changed(R,{E:rho,D:rho**2,B:sp.Integer(0),C:-rho**3})
    source.zero(solved[1,3]-2*A)
    # F=0: four homogeneous cubic minors cover every further boundary.
    f_zero=changed(L,{F:sp.Integer(0)})
    source.zero(f_zero[[0,2,3],[5,6,7]].det()-2*E**3)
    fe_zero=changed(f_zero,{E:sp.Integer(0)})
    source.zero(fe_zero[[0,2,3],[1,2,6]].det()+2*D**3)
    fed_zero=changed(fe_zero,{D:sp.Integer(0)})
    source.zero(fed_zero[[1,2,3],[0,1,5]].det()-2*C**3)
    fedc_zero=changed(fed_zero,{C:sp.Integer(0)})
    source.zero(fedc_zero[[0,2,3],[0,3,4]].det()+6*B**3)
    # Both points have full low-degree rank exactly two, uniformly in rho.
    Pa=dict(zip(data['variables'],map(sp.Integer,(1,0,0,0,0,0))))
    Q=dict(zip(data['variables'],(sp.Integer(0),sp.Integer(0),-rho**3,rho**2,rho,sp.Integer(1))))
    Mp=changed(M,Pa);Mq=changed(M,Q)
    source.zero(Mp[:2,:])
    source.zero(Mp[[2,3],[0,3]].det()-4)
    source.zero(Mq[[1,2],[2,7]].det()-1)
    source.zero(schur(Mq,[1,2],[2,7]))
    print('satellite H6 square: complete original D2 two points, D3 empty PASS',flush=True)
    return dict(parameters=list(map(str,data['parameters'])),inverted_parameters=[],
        D2=['[1:0:0:0:0:0]','[0:0:-rho^3:rho^2:rho:1]'],
        D3='empty',point_rank_minors=[4,1],
        entire_original_quadratic_frame_checked=True)


def verify():
    return dict(linear=linear_chart(),square=square_chart(),
        original_frames_reconstructed=True,target='P5',projection_centre='line',
        all_projective_boundaries_covered=True,rho_zero_and_c_zero_retained=True,
        conditional_projected_mark_bounds=dict(D2=2,D3=0),
        assertion='Exact reduced low-degree support; no scheme-ideal equality asserted',
        actual_window_exclusion_claimed=False,five_input_quartic_bound_used=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
