#!/usr/bin/env python3
"""Exact D2/D3 support for the two cusp mother-infinity V^2 charts.

2026-12-03 / v1. Reconstructs the complete constant-unit R1/R2 frames
from original H5, and checks a projective chart cover without parameter
inversions. All u,v are kept. g12=1; no triangular assertion.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
from verify_cubic_cone_genus_two_cusp_mother_infinite_frames import construct_frames
from cubic_cone_genus_two_cusp_mother_infinite import CHARTS,u,v,t,U,V


def zero(x):
    if isinstance(x,s.MatrixBase):assert x.applyfunc(s.expand).is_zero_matrix
    else:assert s.expand(x)==0


def schur(T,sub,rows,cols):
    A=T.subs(sub);remaining=[i for i in range(4) if i not in rows]
    determinant=s.factor(A[rows,cols].det());assert determinant in (-1,1)
    E=(A[remaining,:]-A[remaining,cols]*A[rows,cols].inv()*A[rows,:]).applyfunc(s.expand)
    return E


def verify(chart):
    data,F=construct_frames(chart,'double_infinity')
    L=F[1]['N'];T=L.row_join(F[2]['N']);a,b,c,d,e=data['variables']
    first=chart=='r_infinity'
    # e=1, with a constant rank-two pivot of the original linear columns.
    E=schur(T,{e:1},[1,2],[2,3])
    zero(E[0,16]-(d-1 if first else -d))
    d0=1 if first else 0;c0=-u if first else 0;b0=v if first else 0
    zero(E[1,16].subs(d,d0)+c+(u if first else 0))
    zero(E[1,22].subs(d,d0)-(b-b0))
    zero(E[1,12].subs({d:d0,c:c0,b:b0})-a)
    zero(E.subs({a:0,b:b0,c:c0,d:d0}))
    # e=0,d=1 is empty: a linear Schur coefficient is the constant 1.
    E=schur(T,{e:0,d:1},[0,3],[2,3]);zero(E[0,1]-1)
    # e=d=0,c=1: linear columns force a=0,b=u+/-1,
    # while one original quadratic column has a nonzero constant remainder.
    E=schur(T,{e:0,d:0,c:1},[2,3],[1,2]);b1=u+1 if first else u-1
    zero(E[0,0]-(b-b1));zero(E[1,0]-(-a if first else a))
    zero(E[0,10 if first else 9].subs({a:0,b:b1})-(-1 if first else 1))
    # e=d=c=0,b=1: one quadratic coefficient forces a=0.
    E=schur(T,{e:0,d:0,c:0,b:1},[0,3],[0,1])
    zero(E[1,10 if first else 9]-a);zero(E.subs(a,0))
    # Remaining point Pa has exactly rank1, whereas the other two have
    # constant 2-minors from the displayed chart pivots.
    pa=T.subs({a:1,b:0,c:0,d:0,e:0})
    assert pa.rank()==1
    assert any(z in (-1,1) for z in pa)
    # Check the original inputs used by the all-order full-tangent proof.
    fa=(1-t)*U**2 if first else U**2
    fb=(1-t)*(1+(u+1)*t)*U*V+v*t**3*V**2
    fc=t*(1-t)*U*V+t**2*(1+(-u-1 if first else 1-u)*t)*V**2
    expected=[fa,fb,fc,t**4*V**2,t**5*V**2]
    for f,g in zip(data['inputs'],expected):zero(f-g)
    return dict(chart=chart,all_parameters=['u','v'],g12=1,
        D2_points=['Pa','Pb', '[0:v:-u:1:1]' if first else 'Pe'],
        D3_points=['Pa'],all_projective_charts_verified=True,
        original_inputs_for_full_tangent_verified=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();results=[]
    for chart in CHARTS:
        results.append(verify(chart));print('PASS full D2/D3 and tangent inputs:',chart,flush=True)
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
        results=results,scope='g12=1, residual V^2, all u,v; no triangular claim'),
        indent=2,ensure_ascii=False)+'\n')
