#!/usr/bin/env python3
"""Finite nonsymmetric roots on both genuine cusp mother-infinity charts.

2026-12-03 / v1. g12=1,m!=0. A unit Schur reduction gives a cubic R
and an affine-linear equation G in d. The cubic never vanishes
identically: its leading coefficient may vanish, but then its quadratic
coefficient is 2 or 4. Every projective boundary is assigned to the
same three projective roots, plus two fixed points. Exact original
quartic kernels give uniform 7/9 lower bounds on line/two-line strata.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_mother_infinite as source
from verify_cubic_cone_genus_two_cusp_mother_infinite_frames import construct_frames
from verify_cubic_cone_genus_two_cusp_mother_infinite_double import zero,schur
from verify_cubic_cone_genus_two_cusp_mother_infinite_finite_symmetric import same_ideal
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify_support(chart):
    data,F=construct_frames(chart,'finite');a,b,c,d,e=data['variables']
    u,v,m,n=source.u,source.v,source.m,source.n;first=chart=='r_infinity';x=s.Symbol('x')
    T=F[1]['N'].row_join(F[2]['N']);B=T.subs(e,1);rows=[0,1];cols=[2,3]
    zero(B[rows,cols].det()-(-m if first else m))
    E=(B[[2,3],:]-B[[2,3],cols]*B[rows,cols].inv()*B[rows,:]).applyfunc(s.cancel)
    J=x*x-(2*u+(1 if first else 0))*x-v;Jplus=J if first else J+x
    q=m*(J+x)-x*x-n if first else m*J+x*x+n
    aa=-m*J-(0 if first else n);bb=m*x-(n if first else 0)
    relation=m*(E[0,16]+E[0,25]) if first else m*E[0,24]
    zero(s.cancel(relation.subs(b,bb)-(m*(a-aa) if first else -m*(a-aa))))
    after=E.subs({a:aa,b:bb},simultaneous=True).applyfunc(s.cancel)
    cc=x*d+(x-u-1)*J if first else x*d-(x-u-1)*J
    zero(s.cancel(after[0 if first else 1,24]-(m if first else -m)*(c-cc)))
    after=after.subs(c,cc).applyfunc(s.cancel)
    R=-(x-u)*q-2*x*Jplus if first else (x-u+3)*q-2*x*Jplus
    G=q*(d+J)+J*J if first else q*(d-J+1)+J*J-x*x
    zero(s.cancel(after[0,1]-R));zero(s.cancel(after[1,1]+G))
    eta=m+1 if first else m-1
    zero(s.Poly(R,x).coeff_monomial(x**3)-(-eta if first else eta))
    special=R.subs(m,-1 if first else 1)
    assert s.Poly(special,x).degree()==2
    zero(s.Poly(special,x).LC()-(2 if first else 4))
    # Line fibres are exactly the only possible positive-dimensional fibres:
    # q=0 and Jplus=0. Their n,v parametrization has no exceptional division.
    zero(q-(m-1 if first else m+1)*Jplus-
         ((m-(2*u+1))*x-(n+v) if first else ((2*u-1)-m)*x+(n+v)))
    z=s.Symbol('z');delta=2*u+(1 if first else -1)
    linesub={n:z*(m-z),v:z*z-delta*z}
    zero(Jplus.subs(x,z).subs(linesub,simultaneous=True))
    zero(q.subs(x,z).subs(linesub,simultaneous=True))
    # Full e=0,d=1 Schur ideal: only q(c)=c*Jplus(c)=0 remains.
    E=schur(T,{e:0,d:1},[0,2],[1,3])
    zero(E[1,25 if first else 24]-b)
    zero(E[1,22 if first else 21]-a)
    same_ideal(list(E.subs({a:0,b:0})),[q.subs(x,c),c*Jplus.subs(x,c)],(n,c,m,u,v))
    # Degree loss of R is accompanied by precisely Pc at infinity.
    E=schur(T,{e:0,d:0,c:1},[0,3],[0,3])
    same_ideal(list(E),[a,b,eta],(a,b,m,u,v,n))
    # Two fixed points on the ab-line; the last coordinate point is rank3.
    E=schur(T,{e:0,d:0,c:0,b:1},[1,2],[1,2])
    f=a*a*(a-1) if first else a*(a-1)**2
    zero(E[1,0]-(-f if first else 2*f))
    for z0 in E:zero(s.rem(s.Poly(z0,a),s.Poly(f,a)).as_expr())
    assert T.subs({a:1,b:0,c:0,d:0,e:0}).rank()==3
    return dict(chart=chart,m_nonzero=True,delta=str(delta),J=str(J),q=str(q),
        coordinate_substitution={'a':str(aa),'b':str(bb),'c':str(cc)},R=str(s.expand(R)),G=str(G),
        leading_cubic_coefficient=str(-eta if first else eta),quadratic_coefficient_at_degree_drop=2 if first else 4,
        R_identically_zero_stratum='empty',boundary_ideal=['q(c)','c*Jplus(c)'],
        degree_drop_point='Pc',fixed_points=['[0:1:0:0:0]','[1:1:0:0:0]'],
        D3_empty=True,source_support_cover='three projective root fibres and two fixed points',
        mark_bounds={'no_line':5,'one_line':7,'two_lines':9})


def verify_quartics(chart,branch):
    u,v,m,n=source.u,source.v,source.m,source.n;z=s.Symbol('z');first=chart=='r_infinity'
    delta=2*u+(1 if first else -1)
    sub=({n:z*(m-z),v:z*z-delta*z} if branch=='line' else {m:delta,n:-v})
    expected=7 if branch=='line' else 9
    data=source.model(chart,'finite','normalized')
    data['inputs']=[s.factor(f.subs(sub,simultaneous=True)) for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
        -set(data['source_variables']),key=s.default_sort_key))
    operator,_,denominator,_=source.relation_operator(data,4,False);assert denominator==1
    cert={};rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=cert,
        verbose=False,name=chart+' finite '+branch+' quartics',native=True)
    assert len(rows)==expected and cert['rank']==70-expected and cert['original_operator_kernel_verified']
    return dict(chart=chart,branch=branch,parameters=list(map(str,data['parameters'])),
        substitution={str(k):str(x) for k,x in sub.items()},operator_shape=list(operator.shape),
        exact_generic_rank=cert['rank'],uniform_quartic_lower_bound=expected,
        includes_m_zero_repeated_roots_zero_roots_and_degree_drop=True,
        uniformity='all larger minors vanish over an integral polynomial base',
        special_fibre_kernel_frame_independence_asserted=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();out=[]
    for chart in source.CHARTS:
        support=verify_support(chart);print('PASS finite asymmetric full support:',chart,flush=True)
        bounds=[verify_quartics(chart,b) for b in ('line','two_lines')]
        print('PASS finite asymmetric uniform quartics:',chart,[z['uniform_quartic_lower_bound'] for z in bounds],flush=True)
        out.append(dict(support=support,quartics=bounds))
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,results=out),indent=2,ensure_ascii=False)+'\n')
