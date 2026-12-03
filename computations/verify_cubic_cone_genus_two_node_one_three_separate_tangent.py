#!/usr/bin/env python3
"""Full tangent at the contracted negative section for separate lambda=0.

2026-12-03 / v1. Original normalized g12=1 model; all r!=0, alpha,u,w.
Three first normal coefficients are uniformly independent and vanish
at t=r. The remaining coordinate starts with t^2 q^2. These facts force
the linear term of EVERY original ideal relation to vanish at Pc.
The passage from all relations to the tangent statement is proved in TeX.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_one_three as source


def verify():
    data=source.normalized_model('separate','nontriangular')
    t,U,V=data['source_variables'];r=source.r;u=source.g11
    q=s.Symbol('q')
    inputs=[s.cancel(f.subs(source.lam,0)) for f in data['inputs']]
    source.zero(inputs[2]-t*U**2)
    local=[s.cancel(f.subs({U:1,V:q},simultaneous=True)/t) for f in inputs]
    source.zero(local[2]-1)
    affine=[local[i] for i in (0,1,3,4)]
    assert all(s.Poly(f,q).coeff_monomial(1)==0 for f in affine)
    first=[s.Poly(f,q).coeff_monomial(q) for f in affine]
    expected=[1/t-(1+u*r**3)*t/r**2+u*t*t,t*t-r*t,1-t/r,s.Integer(0)]
    source.zero(s.Matrix(first)-s.Matrix(expected))
    coefficient=s.Matrix([[s.expand(t*f).coeff(t,n+1) for f in first[:3]]
                          for n in (-1,2,0)])
    source.zero(coefficient.det()-1)
    assert all(s.cancel(f.subs(t,r))==0 for f in first)
    second=s.Poly(affine[3],q).coeff_monomial(q*q)
    source.zero(second-t*t)
    source.zero(second.subs(t,r)-r*r)
    return dict(scope='separate pattern, g12=1, lambda=0; r invertible; alpha,g11,g22 arbitrary',
        local_source_chart='U=1, V=q, divide by f_c=t',
        first_coefficients=list(map(str,first)),
        uniform_first_coefficient_minor=1,
        all_first_coefficients_zero_at_t_r=True,
        fourth_coordinate_second_coefficient_at_t_r='r^2',
        full_tangent_conclusion='all original ideal relations have zero first jet at Pc',
        proof_uses_all_relation_normal_order=True,
        low_D3_support_needed_separately_for_zero_linear_quartic_remainder=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS original separate lambda=0; uniform 3-normal coefficient minor1;',
          'fourth direction at t=r has coefficient r^2; full tangent proof in manuscript.')
