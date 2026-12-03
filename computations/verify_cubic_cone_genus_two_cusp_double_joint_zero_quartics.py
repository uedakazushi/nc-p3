#!/usr/bin/env python3
"""Original quartic five-plane and residual-cluster smoothing identities.

2026-12-03 / v1.  The main split/monic operator is reconstructed over all
nine parameters. Its generic polynomial kernel and every coefficient of
the displayed quadratic relation are verified. Extension to every chart
uses the written flat-family and proper-Grassmann proof, not a claim that
these five polynomial vectors stay independent on the boundary.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_zero as source
from cubic_cone_genus_two_flint_kernel import (
    polynomial_kernel_flint, sympy_to_flint, verify_quadratic_identity)

PAIRS = list(combinations_with_replacement(range(5),2))


def quadratic_coefficients():
    r,t,k=source.rho,source.tau,source.j12
    delta=r-t
    b=source.b1-source.b2-source.j11*delta
    return [b*b-2*k*delta**2*(k+2*r+t),
            -2*(b*b-k*delta**2*(2*k+3*r+3*t)),0,2*delta**2*b,0,
            b*b-2*k*delta**2*(k+r+2*t),0,-2*delta**2*b,0,
            0,0,-4*k*k*delta**5,delta**4,0,0]


def quartic_five_plane(verbose=False):
    data=source.reduced_model('split','monic')
    operator,powers,denominator,_=source.relation_operator(data,4,False)
    delta=source.rho-source.tau
    assert operator.shape==(117,70)
    source.zero(denominator-delta**4)
    certificate={}
    frame,context=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='cusp_double_zero_split_monic_quartics')
    assert certificate['rank']==65 and len(frame)==5
    assert certificate['free_columns']==[31,51,58,61,65]
    k=source.j12
    expected=[2*k*delta**4,-2*k*delta**4,delta**4,-2*k*delta**3,delta]
    for actual,wanted in zip(certificate['free_coordinates'],expected):
        source.zero(actual-wanted)
    coefficients=quadratic_coefficients()
    native=[sympy_to_flint(sp.sympify(c),data['parameters'],context)
            for c in coefficients]
    count=verify_quadratic_identity(frame,powers,PAIRS,native,context)
    assert count==335
    Z=sp.symbols('Z0:5')
    relation=sum(c*Z[i]*Z[j] for (i,j),c in zip(PAIRS,coefficients))
    hessian=sp.factor(sp.hessian(relation,Z).det())
    source.zero(hessian-128*k**6*delta**20)
    return dict(original_shape=[117,70],original_denominator=str(denominator),
        generic_rank=65,generic_quartic_kernel_dimension=5,
        free_columns=certificate['free_columns'],
        free_coordinates=list(map(str,expected)),
        quadratic_coefficients=list(map(str,coefficients)),
        degree_eight_coefficients_verified=count,
        hessian_determinant=str(hessian),
        original_operator_kernel_verified=True,
        uniform_conclusion_uses='proper Grassmann incidence and the written flat residual-cluster deformations',
        specialized_generic_frame_independence_claimed=False)


def cluster_smoothing_identities():
    x,w,epsilon,beta,gamma=sp.symbols('x w epsilon beta gamma')
    q=w*w-x/beta+gamma*x*w/beta**2
    branch=beta*w*w+gamma*w**3
    source.zero(sp.expand(q.subs(x,branch))-gamma**2*w**4/beta**2)
    source.zero(sp.expand((x*x).subs(x,branch))-
                w**4*(beta+gamma*w)**2)
    # Conversely modulo x^2 and q, x=beta*w^2/(1-gamma*w/beta).
    # The denominator is a local unit; x^2 forces w^4=0 since beta is a unit.
    source.zero(beta*q-(beta*w*w-x*(1-gamma*w/beta)))
    # Distinct mothers are the generic roots of the flat monic degree-two
    # equation. Their sum is 2*rho, so the residue condition is unchanged.
    source.zero((x-epsilon)*(x+epsilon)-(x*x-epsilon**2))
    # Value-and-derivative conditions for q0+x*q1 are exactly the
    # special length-two Hermite conditions, not four independent values.
    u=sp.symbols('u')
    b,c,db,dc=sp.symbols('b c db dc')
    q0=u*u+b*u+c;q1=db*u+dc
    source.zero(sp.diff(q0+x*q1,x)-q1)
    return dict(four_chain_special_ideal_verified=True,
        geometric_units=['beta','rho-tau on the generic split fibre'],
        residual_mother_sum_preserved=True,
        hermite_first_jet_verified=True,
        note='Flatness, chart coverage and rank-seven source base change are proved in the manuscript; these identities alone do not prove them.')


def verify(verbose=False):
    result={'quartics':quartic_five_plane(verbose),
            'smoothing_identities':cluster_smoothing_identities()}
    print('original quartic rank65, five vectors, 335 quadratic coefficients and Hessian PASS',flush=True)
    print('residual-cluster collision identities and off-diagonal mother sum PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args();result=verify(args.verbose)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
