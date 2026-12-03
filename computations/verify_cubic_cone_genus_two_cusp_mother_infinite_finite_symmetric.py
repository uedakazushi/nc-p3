#!/usr/bin/env python3
"""All symmetric finite-root cusp mother-infinity charts, g12=1.

2026-12-03 / v1. Original relations force a plane; its linear relation
matrix gives a nonzero cubic and all line degenerations. Boundary ideals
are computed in polynomial rings, without dropping n=0 or repeated
roots. Quartic lower bounds follow from original kernels on integral
bases, never from independence of a specialized generic frame.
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


def same_ideal(expressions,generators,variables):
    G=s.groebner([s.expand(z) for z in generators],*variables)
    for f in expressions:zero(G.reduce(s.expand(f))[1])
    H=s.groebner([s.expand(z) for z in expressions],*variables)
    for f in generators:zero(H.reduce(s.expand(f))[1])


def verify_support(chart):
    data,F=construct_frames(chart,'finite');a,b,c,d,e=data['variables']
    u,v,m,n=source.u,source.v,source.m,source.n;first=chart=='r_infinity'
    T=F[1]['N'].row_join(F[2]['N']).subs(m,0)
    Q=T.subs(e,1);K=(Q[[0,2,3],:]-Q[[0,2,3],[3]]/Q[1,3]*Q[[1],:]).applyfunc(s.expand)
    zero(Q[1,3]-(-1 if first else 1))
    if first:
        zero(K[:,2]-s.Matrix([0,-b-n,a]));zero(K[0,24]-(a+(u+1)*(b+n)))
        d0=b-2*u*u-3*u-v-1;c0=a+b*u+(u+1)*v
        zero(K[0,1]-(d-d0));zero(K[0,0].subs(d,d0)-(c-c0))
        # If (a,b+n)!=0, rank K<=1 forces the full first row zero.
        # Its displayed entries then imply b+n=0 and a=0, contradiction.
        zero(K[0,25].subs({d:d0,c:c0},simultaneous=True).subs(a,-(u+1)*(b+n))-(b+n))
        forced={a:0,b:-n}
    else:
        zero(K[:,2]-s.Matrix([0,b,-a-n]))
        zero(K[[0,1],[2,24]].det()+b*b)
        zero(K[[0,2],[2,14]].det().subs(b,0)+(a+n)**2)
        forced={a:-n,b:0}
    K=K.subs(forced)
    X,Y,z,P=s.symbols('X Y z P');delta=2*u+(1 if first else -1)
    p=(n+v)**2+n*delta**2
    if first:
        c0=-n*u+(u+1)*v;k=n+2*u*u+3*u+v+1
        subs={c:X+c0,d:Y-k}
        canonical=s.Matrix([[X-(u+1)*Y,Y],[(u+1)*X+n*Y-p,-X],
            [-k*X-c0*Y,delta*X+(n+v)*Y-p]])
        cubic=z**3-(3*u+2)*z*z-(n+2*v)*z+n*u
    else:
        subs={c:X+n*u-3*n-(u+1)*v,d:Y+n+2*u*u+2*u+v}
        canonical=s.Matrix([[X,Y],[-n*Y-p,X],
            [(n+v)*X-2*n*(u-1)*Y-(u+1)*p,-2*u*X-(n+v)*Y-p]])
        cubic=z**3-(3*u+1)*z*z-(n+2*v)*z+n*(u-3)
    K=K.subs(subs,simultaneous=True).applyfunc(s.expand)
    zero(K[:,:2]-canonical)
    conic=X*X+n*Y*Y+(-p if first else p)*Y
    zero(canonical[:2,:].det()-(-conic if first else conic))
    # For p!=0 the origin is rank2, hence Y!=0 on the conic rank-one locus.
    assert canonical.subs({X:0,Y:0})[1 if first else 1,0]==-p
    # Use an independent symbol for p in the elementary conic identity.
    if first:
        formal=s.Matrix([[X-(u+1)*Y,Y],[(u+1)*X+n*Y-P,-X],[-k*X-c0*Y,delta*X+(n+v)*Y-P]])
    else:
        formal=s.Matrix([[X,Y],[-n*Y-P,X],[(n+v)*X-2*n*(u-1)*Y-(u+1)*P,-2*u*X-(n+v)*Y-P]])
    C=formal.subs({X:z*Y,P:(1 if first else -1)*Y*(z*z+n)},simultaneous=True)
    rel=C[2,0]-(z-u-1 if first else z)*C[2,1]
    zero(rel-(1 if first else -1)*Y*cubic)
    # Every p=0 point is covered by n=-z^2,v=z^2-delta*z.
    rootsub={n:-z*z,v:z*z-delta*z};zero(p.subs(rootsub,simultaneous=True))
    on=canonical.subs(rootsub,simultaneous=True).subs(X,z*Y)
    for i in range(3):
        for j in range(i+1,3):zero(on[[i,j],:].det())
    other=canonical.subs(rootsub,simultaneous=True).subs(X,-z*Y)
    zero(other[[0,2],:].det()-(4 if first else -4)*delta*z*z*Y*Y)
    # Projective boundary e=0,d=1: exact original Schur ideal.
    E=schur(T,{e:0,d:1},[0,2],[1,3])
    zero(E[1,25 if first else 24]-b)
    zero(E[1,22 if first else 14]-(a if first else -a))
    boundary=E.subs({a:0,b:0})
    same_ideal(list(boundary),[c*c+n,c*(n+v)-n*delta],(c,n,u,v))
    # e=d=0,c=1 is empty.
    E=schur(T,{e:0,d:0,c:1},[0,3],[0,3])
    if first:zero(E[1,8]+1)
    else:
        zero(E[1,13]+a);zero(E[1,1]-(1-2*a))
    # The ab-line contributes just [0:1:0:0:0] and [1:1:0:0:0].
    E=schur(T,{e:0,d:0,c:0,b:1},[1,2],[1,2])
    f=a*a*(a-1) if first else a*(a-1)**2
    zero(E[1,0]-(-f if first else 2*f))
    for q in E:zero(s.rem(s.Poly(q,a),s.Poly(f,a)).as_expr())
    assert T.subs({a:1,b:0,c:0,d:0,e:0}).rank()==3
    return dict(chart=chart,forced_plane={str(k):str(z) for k,z in forced.items()},
        delta=str(delta),p=str(p),cubic=str(cubic),cubic_leading_coefficient=1,
        boundary_ideal=['c^2+n','c*(n+v)-n*delta'],
        fixed_boundary_points=['[0:1:0:0:0]','[1:1:0:0:0]'],
        D3_bound='empty for p!=0; at most X=Y=0 for p=0',
        all_closed_boundaries_retained=True)


def verify_quartics(chart,branch):
    u,v,m,n=source.u,source.v,source.m,source.n;z=s.Symbol('z');first=chart=='r_infinity'
    delta=2*u+(1 if first else -1)
    sub=({m:0,n:-z*z,v:z*z-delta*z} if branch=='line' else
         {m:0,u:s.Rational(-1 if first else 1,2),v:-n})
    expected=7 if branch=='line' else 9
    data=source.model(chart,'finite','normalized')
    data['inputs']=[s.factor(f.subs(sub,simultaneous=True)) for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
        -set(data['source_variables']),key=s.default_sort_key))
    operator,_,denominator,_=source.relation_operator(data,4,False);assert denominator==1
    cert={};rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=cert,
        verbose=False,name=chart+' symmetric '+branch+' quartics',native=True)
    assert len(rows)==expected and cert['rank']==70-expected and cert['original_operator_kernel_verified']
    return dict(chart=chart,branch=branch,parameters=list(map(str,data['parameters'])),
        substitution={str(k):str(x) for k,x in sub.items()},operator_shape=list(operator.shape),
        exact_generic_rank=cert['rank'],uniform_quartic_lower_bound=expected,
        closed_boundaries_retained=True,special_fibre_kernel_frame_independence_asserted=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();out=[]
    for chart in source.CHARTS:
        support=verify_support(chart);print('PASS finite symmetric full support:',chart,flush=True)
        bounds=[verify_quartics(chart,b) for b in ('line','two_lines')]
        print('PASS finite symmetric uniform quartics:',chart,[z['uniform_quartic_lower_bound'] for z in bounds],flush=True)
        out.append(dict(support=support,quartics=bounds))
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,results=out),indent=2,ensure_ascii=False)+'\n')
