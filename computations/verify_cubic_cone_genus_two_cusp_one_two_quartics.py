#!/usr/bin/env python3
"""Original quartic identities and uniform bounds for cuspidal j=1,d=2.

2026-12-03 / v1. Reconstruct every operator from the original homogeneous
source, including rho=0. Generic polynomial frames are checked in every
original row. Uniform bounds use rank specialization on the stated affine
base, not the independence of a specialized generic frame. Existence of
some independent dependent five-plane uses proper Grassmann incidence.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_one_two as source
from cubic_cone_genus_two_flint_kernel import (
    polynomial_kernel_flint, sympy_to_flint, verify_quadratic_identity)

PAIRS=list(combinations_with_replacement(range(5),2))


def relation_coefficients():
    g,h,v,l,r=source.gamma,source.j11,source.j21,source.lam,source.rho
    A=g*h-g*r-2*r
    B=g*g*l-g*g*r*r+2*g*r*r+v-r*r
    return [0,0,1,0,0,0,-1,0,-1,0,A,B,1,0,0]


def dependent_five_plane(verbose=False):
    data=source.normalized_model('nontriangular')
    operator,powers,denominator,_=source.relation_operator(data,4,False)
    assert operator.shape==(97,70) and denominator==1
    certificate={}
    frame,context=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,
        name='cusp_one_two_nontriangular_quartics')
    assert certificate['rank']==65 and len(frame)==5
    assert certificate['free_columns']==[31,42,44,51,65]
    g=source.gamma
    expected=[-g*g,-g*g,-g**4,g,-1]
    assert all(s.cancel(a-b)==0 for a,b in zip(certificate['free_coordinates'],expected))
    coefficients=relation_coefficients()
    native=[sympy_to_flint(s.sympify(c),data['parameters'],context) for c in coefficients]
    rows=verify_quadratic_identity(frame,powers,PAIRS,native,context)
    assert rows==296
    Z=s.symbols('Z0:5')
    quadratic=sum(c*Z[i]*Z[j] for (i,j),c in zip(PAIRS,coefficients))
    hessian=s.factor(s.hessian(quadratic,Z).det())
    assert hessian==2
    return dict(original_shape=[97,70],original_denominator=1,generic_rank=65,
        generic_kernel_dimension=5,free_columns=certificate['free_columns'],
        free_coordinates=list(map(str,certificate['free_coordinates'])),
        quadratic_relation_coefficients=list(map(str,coefficients)),
        degree_eight_coefficients_verified=rows,quadratic_hessian_determinant=2,
        all_original_kernel_rows_verified=True,
        uniform_conclusion='some independent Jacobian-dependent quartic five-plane on the whole six-dimensional affine trace-condition base',
        uniform_conclusion_uses='fibre scaling and proper Grassmann incidence over an integral affine base',
        specialized_frame_independence_claimed=False,
        full_special_quartic_kernel_jet_rank_claimed=False)


def original_bound(joint,substitution,expected_shape,expected_rank,name,verbose=False):
    data=source.normalized_model(joint)
    data['inputs']=[s.expand(f.subs(substitution,simultaneous=True))
                    for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(
        *(f.free_symbols for f in data['inputs']),
        *(f.free_symbols for f in data['old_kernel']))
        -{source.t,source.U,source.V},key=s.default_sort_key))
    operator,_,denominator,_=source.relation_operator(data,4,False)
    assert operator.shape==expected_shape and denominator==1
    certificate={}
    frame,_=polynomial_kernel_flint(operator,data['parameters'],
        certificate=certificate,native=True,verbose=verbose,name=name)
    assert certificate['rank']==expected_rank and len(frame)==70-expected_rank
    return dict(original_shape=list(operator.shape),generic_rank=expected_rank,
        uniform_quartic_lower_bound=70-expected_rank,original_denominator=1,
        parameters=list(map(str,data['parameters'])),
        substitutions={str(k):str(v) for k,v in substitution.items()},
        all_original_kernel_rows_verified=True,
        uniform_bound_uses='rank specialization over the entire stated affine parameter ring',
        specialized_frame_independence_claimed=False)


def triangular_bound(verbose=False):
    return original_bound('triangular',{},(97,70),61,
        'cusp_one_two_triangular_quartics',verbose)


def nontriangular_curve_bounds(verbose=False):
    g,h,v,l,r=source.gamma,source.j11,source.j21,source.lam,source.rho
    specs=[('line',{v:0},(97,70),63),
           ('conic',{l:0,g:0,v:9*r*r-h*h},(77,70),61),
           ('extra_line',{l:0,h:3*r,v:0},(87,70),61)]
    return {name:original_bound('nontriangular',sub,shape,rank,
                'cusp_one_two_nontriangular_'+name+'_quartics',verbose)
            for name,sub,shape,rank in specs}


def triangular_curve_bounds(verbose=False):
    g,h,v,l,r=source.gamma,source.j11,source.j21,source.lam,source.rho
    specs=[('A',{l:1,v:0,g:h*(h-3*r)},(97,70),54),
           ('B',{l:1,h:3*r,g:0},(87,70),54)]
    return {name:original_bound('triangular',sub,shape,rank,
                'cusp_one_two_triangular_'+name+'_quartics',verbose)
            for name,sub,shape,rank in specs}


def verify(verbose=False):
    result={'dependent_five_plane':dependent_five_plane(verbose)}
    print('original rank65; five independent quartics; quadratic relation, Hessian2 PASS',flush=True)
    result['triangular']=triangular_bound(verbose)
    print('whole triangular family: uniform original I4>=9 PASS',flush=True)
    result['nontriangular_curve_strata']=nontriangular_curve_bounds(verbose)
    print('nontriangular line/conic/extra-line: uniform I4>=7/9/9 PASS',flush=True)
    result['triangular_curve_strata']=triangular_curve_bounds(verbose)
    print('triangular curve families A/B: uniform original I4>=16 PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args();result=verify(args.verbose)
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
