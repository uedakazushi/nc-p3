#!/usr/bin/env python3
"""Complete projective D2/D3 support of the compact monic n0=0 model.

2026-12-03 / v1.  Fresh original coefficient operators and all 4/24
relations over QQ[S,P,p,q,m,n,u,k,w].  No parameter is inverted.  Six
possible boundary points have a marked-point bound of five because four
are collinear; the p=u affine line increases that bound to eight.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_compact as source


def zero(value):
    entries=list(value) if isinstance(value,sp.MatrixBase) else [value]
    for entry in entries:assert sp.expand(entry)==0,sp.factor(entry)


def changed(matrix,substitution):
    return matrix.applyfunc(lambda f:sp.expand(f.xreplace(substitution)))


def schur(matrix,rows,columns):
    other=[i for i in range(4) if i not in rows]
    pivot=matrix[rows,columns]
    assert sp.expand(pivot.det()) in (sp.Integer(1),sp.Integer(-1))
    return (matrix[other,:]-matrix[other,columns]*pivot.inv()*matrix[rows,:]).applyfunc(sp.expand)


def verify():
    data,frames=source.construct_frames()
    L,N=frames[1]['matrix'],frames[2]['matrix']
    M=L.row_join(N)
    a,b,c,d,e=source.Y
    S,P,p,q,m,n,u,k,w=source.S,source.P,source.p,source.q,source.m,source.n,source.u,source.k,source.w
    K=S+k
    expected_L=sp.Matrix([
        [-c+d*(k*(p-u)-K*w-q)-e*K*q,e*(p-u),-d-K*e,0],
        [b-d*k+e*(k**2+w*(p-w)),-e,0,0],
        [(P-S*K)*b+a*k+(w-p)*c-d*m-e*(K*m+n),-b+d*k,-d*w,-e],
        [K*(P*b-e*n),a,c,d]])
    zero(L-expected_L)

    # e=1: first two linear Schur equations solve d,c; a quadratic
    # relation then gives p=u and solves a with coefficient -1.
    affine=changed(M,{e:sp.Integer(1)})
    E=schur(affine,[1,2],[3,1])
    zero(E[:,2]-sp.Matrix([-d-K,c-d**2*w]))
    Er=changed(E,{d:-K,c:K**2*w})
    zero(Er[0,15]-(u-p))
    zero(Er[1,15]+a+K*b+K**2*(S+2*k))
    zero(changed(Er,{p:u,a:-K*b-K**2*(S+2*k)}))

    # e=0,d=1: the full quadratic frame contains the constant 1.
    d_one=changed(M,{e:sp.Integer(0),d:sp.Integer(1)})
    Ed=schur(d_one,[0,3],[2,3])
    zero(Ed[1,1]+b-k)
    zero(changed(Ed,{b:k})[1,15]-1)

    # e=d=0: rank L<=2 first forces b*c=0 on reduced support.
    boundary=changed(M,{e:sp.Integer(0),d:sp.Integer(0)})
    zero(boundary[[0,2,3],[0,1,2]].det()-b*c**2)
    zero(boundary[[1,2,3],[0,1,2]].det()+b**2*c)

    # c=1,b=0: the entire Schur matrix has just two proportional entries.
    c_one=changed(boundary,{b:sp.Integer(0),c:sp.Integer(1)})
    Ec=schur(c_one,[0,3],[0,2])
    expected=sp.zeros(2,28)
    expected[1,12]=1-a**2
    expected[1,6]=(1-a**2)*(p-w)
    zero(Ec-expected)

    # b=1,c=0: a monic cubic describes all boundary candidates, including
    # repeated roots and a collision with the affine line's endpoint.
    b_one=changed(boundary,{b:sp.Integer(1),c:sp.Integer(0)})
    Eb=schur(b_one,[1,2],[0,1])
    H=(a**2-S*a+P)*(a+K)
    expected=sp.zeros(2,28)
    expected[1,12]=-H
    expected[1,6]=-H*(p-w)
    zero(Eb-expected)
    assert sp.Poly(H,a).LC()==1
    assert sp.Poly(H,a).degree()==3
    zero(H.subs(a,-K))

    # b=c=0 gives Pa, which is in D2 for every parameter.
    Pa=changed(boundary,{a:sp.Integer(1),b:sp.Integer(0),c:sp.Integer(0)})
    zero(Pa[:2,:])

    # D3 is empty throughout the entire affine parameter space.
    zero(L[[1,2],[1,3]].det()-e**2)
    zero(changed(L,{e:sp.Integer(0)})[[0,3],[2,3]].det()+d**2)
    zero(boundary[[0,3],[0,2]].det()+c**2)
    zero(boundary[[1,2],[0,1]].det()+b**2)
    zero(Pa[[2,3],[0,1]].det()-k)
    Pa_k_zero=changed(Pa,{k:sp.Integer(0)})
    zero(Pa_k_zero[2,12]+1)
    zero(Pa_k_zero[3,1]-1)
    zero(Pa_k_zero[2,1])
    print('compact monic model: original full projective D2 and empty D3 PASS',flush=True)
    return dict(original_operators_reconstructed=True,
        parameters=list(map(str,data['parameters'])),no_parameter_is_inverted=True,
        original_R1_unit_minor=1,original_R2_unit_minor=1,
        complete_frames=[4,24],
        D3='empty for every parameter',
        boundary=['P_a=(1:0:0:0:0)','P_plus=(1:0:1:0:0)',
                  'P_minus=(-1:0:1:0:0)',
                  'Q_x=(x:1:0:0:0), (x^2-S*x+P)*(x+S+k)=0'],
        affine='empty if p!=u; if p=u, d=-(S+k), c=(S+k)^2*w, a=-(S+k)*b-(S+k)^2*(S+2*k)',
        affine_line_endpoint='Q_{-(S+k)} already in the boundary',
        boundary_points_at_most=6,
        boundary_mark_bound=5,
        boundary_mark_reason='P_a and all three Q_x are collinear; at most three marks there, plus P_plus/P_minus',
        with_affine_line_mark_bound=8,
        all_cubic_collisions_retained=True,
        statement='Exact reduced low-degree support; no scheme-ideal equality asserted')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
