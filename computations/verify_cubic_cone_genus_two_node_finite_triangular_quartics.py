#!/usr/bin/env python3
"""Uniform quartic bounds 7/9/11 for finite triangular nodal strata.

Every branch is substituted into the ORIGINAL five-section model.
Exact generic ranks give uniform lower bounds by polynomial-rank
specialization. No chosen generic frame is asserted to survive every
specialization. The parameter m is not inverted in this computation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s

import cubic_cone_genus_two_node_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint

BRANCHES=('line','two_lines','zero_main','zero_plus','zero_minus')


def chart(branch):
    r,tau,u,v,m,n=source.r,source.tau,source.u,source.v,source.m,source.n
    z=s.Symbol('z')
    if branch=='line':
        sub={v:(r-tau*u**2)*z/(tau**2*u),n:m*z-z**2}
        base=(r,tau,r-tau,u);expected=7
    elif branch=='two_lines':
        sub={r:tau*u**2,v:0}
        base=(tau,u,u**2-1);expected=9
    elif branch=='zero_main':
        rv=-1/(tau**2*u**3);delta=rv-tau;B=rv**3+u
        sub={r:rv,v:m*B*(1-u**2)/(2*delta),
             n:m**2*tau**2*B*(1-u**4)/(4*delta**2*u)}
        base=(tau,u,tau**3*u**3+1);expected=11
    elif branch in ('zero_plus','zero_minus'):
        sign=1 if branch=='zero_plus' else -1
        sub={u:-r**3,tau:sign/r**5,v:0}
        base=(r,r**6-sign);expected=11
    else:
        raise ValueError(branch)
    units=tuple(f for factor in base for f,_ in s.factor_list(factor)[1])
    return sub,base,units,expected


def verify(branch,verbose=True):
    substitution,base,units,expected=chart(branch)
    data=source.model('triangular')
    data['inputs']=[s.factor(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
        -set(data['source_variables']),key=s.default_sort_key))
    data['unit_factors']=units
    operator,_,denominator,_=source.relation_operator(data,4,with_kernel=False)
    assert operator.shape==(97,70)
    assert source.unit_on_chart(denominator,units)
    certificate={}
    frame,_=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
        verbose=verbose,name='node triangular '+branch+' quartics',native=True)
    assert len(frame)==expected and certificate['rank']==70-expected
    assert certificate['original_operator_kernel_verified']
    return dict(branch=branch,substitution={str(k):str(v) for k,v in substitution.items()},
        parameters=list(map(str,data['parameters'])),
        inverted_factors=list(map(str,base)),operator_shape=[97,70],
        exact_generic_rank=70-expected,uniform_quartic_lower_bound=expected,
        original_kernel_identities_checked=True,
        proof_of_uniformity='all larger minors vanish over the integral parameter ring',
        m_zero_and_root_collisions_retained=True,
        special_fibre_frame_independence_asserted=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch',choices=BRANCHES+('all',),default='all')
    parser.add_argument('--quiet',action='store_true')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    results=[verify(branch,not args.quiet) for branch in
             (BRANCHES if args.branch=='all' else (args.branch,))]
    print('PASS node triangular quartics:',
          [(item['branch'],item['uniform_quartic_lower_bound']) for item in results],flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            arithmetic='exact original QQ polynomial operators; no cache',results=results),
            ensure_ascii=False,indent=2)+'\n')
