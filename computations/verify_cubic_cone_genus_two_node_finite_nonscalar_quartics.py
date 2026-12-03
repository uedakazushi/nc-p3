#!/usr/bin/env python3
"""Uniform quartic lower bounds on finite-node line strata.

Each original operator is defined over the stated integral parameter ring.
Exact generic ranks 63/61 imply vanishing of every larger minor in that
ring, hence uniform lower bounds 7/9 at ALL specializations. Independence
of the selected generic kernel frame after specialization is not asserted.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify(branch,verbose=True):
    r,tau,u,w,m,n=source.r,source.tau,source.u,source.w,source.m,source.n
    X=s.symbols('X')
    if branch=='line':
        substitution={w:-X-u-r/(tau*X),n:m*tau*(u+X)-tau**2*(u+X)**2}
        units=(r,tau,r-tau,X);expected=7
    elif branch=='two_lines':
        substitution={m:tau*(u-w),n:tau*r-tau**2*u*w}
        units=(r,tau,r-tau);expected=9
        F=tau*X**2+tau*(u+w)*X+r
        q=tau**2*(u+X)**2-m*tau*(u+X)+n
        assert s.expand(q.subs(substitution,simultaneous=True)-tau*F)==0
    else:raise ValueError(branch)
    data=source.model()
    data['inputs']=[s.factor(g.subs(substitution,simultaneous=True)) for g in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(g.free_symbols for g in data['inputs']))-
                              set(data['source_variables']),key=s.default_sort_key))
    data['unit_factors']=units
    operator,powers,denominator,_=source.relation_operator(data,4,with_kernel=False)
    assert operator.shape==(97,70)
    assert source.unit_on_chart(denominator,units)
    certificate={}
    rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
                verbose=verbose,name='node finite '+branch+' quartics',native=True)
    assert len(rows)==expected and certificate['rank']==70-expected
    assert certificate['original_operator_kernel_verified']
    return dict(branch=branch,parameters=list(map(str,data['parameters'])),
        inverted_factors=list(map(str,units)),operator_shape=[97,70],
        cleared_operator_denominator=str(s.factor(denominator)),
        exact_generic_rank=70-expected,uniform_quartic_lower_bound=expected,
        generic_polynomial_kernel_identities_checked=True,
        proof_of_uniformity='all larger minors vanish over an integral parameter ring',
        m_zero_and_root_collisions_retained=True,
        special_fibre_frame_independence_asserted=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch',choices=['line','two_lines','both'],default='both')
    parser.add_argument('--quiet',action='store_true')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    branches=['line','two_lines'] if args.branch=='both' else [args.branch]
    results=[verify(branch,not args.quiet) for branch in branches]
    print('PASS finite node line strata: uniform quartic lower bounds',
          [(r['branch'],r['uniform_quartic_lower_bound']) for r in results],flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            arithmetic='exact QQ polynomial operators; python-flint; no cache',
            results=results),ensure_ascii=False,indent=2)+'\n')
