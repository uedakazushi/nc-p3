#!/usr/bin/env python3
"""Uniform full tangent at Pa on all four triangular infinite-root charts.

2026-12-03 / v1. Uses the ORIGINAL H5 inputs with g12=0. First-order
UV coefficient minors are constant units. The q^2 coefficient matrix
has either a constant maximal minor or two explicitly comaximal
maximal minors in QQ[u]. This retains all u,v,h, including the linear
relation rank-drop parameters. No g12=1 argument is specialized.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_mother_infinite as source


def eq(x):assert s.expand(x)==0


def verify(chart,roots):
    data=source.model(chart,roots,'triangular')
    u,t,U,V=source.u,source.t,source.U,source.V
    first=chart=='r_infinity';simple=roots=='simple_infinity';f=data['inputs']
    A=1-t if first else s.Integer(1);eq(f[0]-A*U**2)
    beta=[s.Poly(z,U,V).coeff_monomial(U*V) for z in f[1:]]
    k=2 if simple else 1
    expected_beta=([1+u*t,t*t,0,0] if first and simple else
        [(1-t)*(1+(u+1)*t),t*t*(t-1),0,0] if simple else
        [(1-t)*(1+(u+1)*t),0,0,0])
    for x,y in zip(beta,expected_beta):eq(x-y)
    assert all(s.Poly(z,U,V).coeff_monomial(U**2)==0 for z in f[1:])
    pure=[s.cancel(z/V**2) for z in f[k+1:]]
    expected_pure=([t*t*(1-t)*(1-u*t),t**4*(t-1)] if first and simple else
        [t*t*(1+(1-u)*t),t**4] if simple else
        [t*t*(1-(u+1)*t),t**4,t**5] if first else
        [t*t*(1+(1-u)*t),t**4,t**5])
    for x,y in zip(pure,expected_pure):eq(x-y)
    # First-order UV map: original unit minor, so precisely these pure
    # V^2 inputs remain in a possible tangent linear form.
    first_rows=[0,2] if first and simple else [0,3] if simple else [0]
    B=s.Matrix([[s.expand(beta[j]).coeff(t,i) for j in range(k)] for i in first_rows])
    eq(B.det()-1)
    # After multiplication by A^2 the q^2 coefficient is
    # A*sum(lambda_i*pure_i)+Q(beta_1,...,beta_k).
    polys=[s.expand(A*z) for z in pure]+[s.expand(beta[i]*beta[j]) for i in range(k) for j in range(i,k)]
    C=s.Matrix([[z.coeff(t,i) for z in polys] for i in range(max(s.degree(z,t) for z in polys)+1)])
    assert C.free_symbols<={u}
    if simple:
        rows1=[0,2,3,4,5];rows2=[0,2,4,5,6]
        m1=s.factor(C[rows1,:].det());m2=s.factor(C[rows2,:].det())
        if first:
            eq(m1-4*(u+1));eq(m2-u);weights=[s.Rational(1,4),-1]
        else:
            eq(m1+4*(u-1));eq(m2+u+1);weights=[s.Rational(1,8),-s.Rational(1,2)]
        eq(weights[0]*m1+weights[1]*m2-1)
        certificate=dict(row_sets=[rows1,rows2],maximal_minors=[str(m1),str(m2)],
            bezout_coefficients=list(map(str,weights)),bezout_sum=1)
    else:
        rows=[0,2,4,5];minor=s.factor(C[rows,:].det());eq(minor+1)
        certificate=dict(row_sets=[rows],maximal_minors=['-1'])
    return dict(chart=chart,roots=roots,g12=0,original_H5_verified=True,
        first_order_original_unit_minor=1,second_order_matrix_shape=list(C.shape),
        second_order_certificate=certificate,all_u_v_h_retained=True,
        full_tangent_at_Pa=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();out=[]
    for chart in source.CHARTS:
        for roots in ('simple_infinity','double_infinity'):
            out.append(verify(chart,roots));print('PASS original triangular full tangent:',chart,roots,flush=True)
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,results=out),indent=2,ensure_ascii=False)+'\n')
