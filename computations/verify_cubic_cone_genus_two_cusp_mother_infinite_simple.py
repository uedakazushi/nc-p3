#!/usr/bin/env python3
"""Complete support and quartic certificates for simple-infinity residual roots.

2026-12-03 / v1. All u,v,h on both genuine cusp mother-infinity charts,
g12=1. Exact original R1/R2 frames, all projective boundary charts,
a two-equation root model with no parameter division, and original
quartic lower bounds on every positive-dimensional support stratum.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_mother_infinite as source
from verify_cubic_cone_genus_two_cusp_mother_infinite_frames import construct_frames
from verify_cubic_cone_genus_two_cusp_mother_infinite_double import zero,schur
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify_support(chart):
    data,F=construct_frames(chart,'simple_infinity')
    T=F[1]['N'].row_join(F[2]['N']);a,b,c,d,e=data['variables']
    u,v,h=source.u,source.v,source.h;x=s.Symbol('x');first=chart=='r_infinity'
    E=schur(T,{e:1},[0,1],[2,3])
    v0=x*x+2*u*x+(-h if first else h)
    c0=h+x if first else x
    b0=-d*x if first else -x*d-x*h-h*u-h
    if first:
        zero(E[0,26].subs(c,c0)+x*x+2*u*x-h-v)
        zero(E[0,1].subs(c,c0)-(b-b0))
    else:
        zero(E[0,27].subs(c,c0)-(x*x+2*u*x+h-v))
        zero(E[1,27].subs(c,c0)-(b-b0))
    EE=E.subs({c:c0,b:b0,v:v0},simultaneous=True).applyfunc(s.expand)
    A=a+x*x if first else a-x*x
    D=d if first else d+h+1
    Y=u+x if first else u+x-3
    H=h+x;K=H if first else h-x
    g1=Y*A-2*x*H;g2=D*A-K*H
    zero(EE[0,20]-g1);zero(EE[1,11]-g2)
    G=s.groebner([g1,g2],a,d,x,h,u,order='lex')
    for z in EE:zero(G.reduce(s.expand(z))[1])
    # e=0,d=1; r=infinity needs two c charts, with only c inverted
    # on its explicitly named c!=0 chart.
    B=T.subs({e:0,d:1})
    if first:
        zero(B[[0,1,2],[0,1,2]].det()+c*(b-u-1))
        B1=B.subs(b,u+1);rows=[1,2];cols=[1,2];rem=[0,3]
        zero(B1[rows,cols].det()+c)
        EE=(B1[rem,:]-B1[rem,cols]*B1[rows,cols].inv()*B1[rows,:]).applyfunc(s.cancel)
        zero(EE[0,9]+c*(c-1));zero(EE[1,9].subs(c,1)+a)
        zero(EE.subs({a:0,c:1}))
    else:
        EE=schur(T,{e:0,d:1},[0,2],[3,10]);zero(EE[0,1]-c)
    # In the c=0 subchart a second original quadratic gives a constant pivot.
    EE=schur(T,{e:0,d:1,c:0},[0,2],[2,10] if first else [3,10])
    zero(EE[0,0]-(-a if first else a))
    Broot=b*b-2*u*b+(-h if first else h)-v
    zero(EE[1,1]-Broot)
    EE=EE.subs({a:0,v:b*b-2*u*b+(-h if first else h)},simultaneous=True).applyfunc(s.expand)
    zero(EE[1,0]+2*b*(b-h))
    G=s.groebner([b*(b-h)],b,h,u)
    for z in EE:zero(G.reduce(z)[1])
    # e=d=0,c=1 and e=d=c=0,b=1.
    EE=schur(T,{e:0,d:0,c:1},[1,2],[1,3] if first else [1,2])
    if first:zero(EE[0,9]+1)
    else:
        zero(EE[0,0]-b);zero(EE[1,0]-2*a);zero(EE.subs({a:0,b:0}))
    EE=schur(T,{e:0,d:0,c:0,b:1},[0,2],[0,1])
    zero(EE[1,2 if first else 3]-(-1 if first else 1))
    assert T.subs({a:1,b:0,c:0,d:0,e:0}).rank()==1
    # The UV=0 subspace used in the all-order tangent argument.
    f=data['inputs'];lam=s.symbols('l0:5');comb=sum(z*q for z,q in zip(lam,f))
    uv=s.expand(comb).coeff(source.U,1).coeff(source.V,1)
    coeff=s.Matrix([s.expand(uv).coeff(source.t,i) for i in range(4)]).jacobian(lam[1:])
    assert coeff.rank()==3
    ker=coeff.nullspace();assert len(ker)==1
    pure=s.factor(sum(ker[0][i]*f[i+1] for i in range(4)))
    expected=source.t**4*(source.t-1)*source.V**2 if first else source.t**4*source.V**2
    assert s.cancel(pure/expected).is_number and s.cancel(pure/expected)!=0
    zero(f[0]-((1-source.t) if first else 1)*source.U**2)
    return dict(chart=chart,affine_canonical_ideal=[str(g1),str(g2)],
        root_polynomial=str(x*x+2*u*x+(-h if first else h)-v),
        boundary_root_condition='x*(x+h)=0',D3_contained_in='Pa',
        all_parameters_retained=True,all_projective_charts_verified=True)


def verify_quartics(chart,branch):
    u,v,h=source.u,source.v,source.h
    first=chart=='r_infinity'
    sub=({v:h*h-(2*u+(1 if first else -1))*h} if branch=='line'
         else {u:0,v:-h} if first else {u:3,v:h})
    expected=7 if branch=='line' else 9
    data=source.model(chart,'simple_infinity','normalized')
    data['inputs']=[s.factor(f.subs(sub,simultaneous=True)) for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
        -set(data['source_variables']),key=s.default_sort_key))
    operator,_,denominator,_=source.relation_operator(data,4,False);assert denominator==1
    cert={};rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=cert,
        verbose=False,name=chart+' simple '+branch+' quartics',native=True)
    assert len(rows)==expected and cert['rank']==70-expected
    assert cert['original_operator_kernel_verified']
    return dict(chart=chart,branch=branch,parameters=list(map(str,data['parameters'])),
        substitution={str(k):str(z) for k,z in sub.items()},
        operator_shape=list(operator.shape),generic_exact_rank=cert['rank'],
        uniform_quartic_lower_bound=expected,all_closed_parameter_values_retained=True,
        uniformity='vanishing larger minors over the integral polynomial base',
        special_fibre_kernel_frame_independence_asserted=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();results=[]
    for chart in source.CHARTS:
        support=verify_support(chart);print('PASS complete simple-root support:',chart,flush=True)
        quartics=[verify_quartics(chart,z) for z in ('line','conic')]
        print('PASS uniform simple-root quartics:',chart,[z['uniform_quartic_lower_bound'] for z in quartics],flush=True)
        results.append(dict(support=support,quartics=quartics))
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,results=results),
        indent=2,ensure_ascii=False)+'\n')
