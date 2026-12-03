#!/usr/bin/env python3
"""Complete triangular finite-root cusp mother-infinity exclusion certificates.

2026-12-03 / v1. All original R1/R2 frames have constant unit minors.
The m=0 and m!=0 support covers retain all projective boundaries.
Every quartic bound comes from original kernels on integral polynomial
bases. No specialized generic frame is asserted independent.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_mother_infinite as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
from verify_cubic_cone_genus_two_cusp_mother_infinite_double import zero,schur
from verify_cubic_cone_genus_two_cusp_mother_infinite_finite_symmetric import same_ideal

PIVOTS={('r_infinity', 1): [(0, 7), (2, 0), (5, 1), (6, 8), (14, 16), (19, 19), (1, 5), (4, 6), (8, 10), (11, 11), (12, 9), (16, 4), (18, 14), (10, 17), (7, 3), (15, 18)], ('r_infinity', 2): [(0, 24), (3, 0), (7, 1), (8, 25), (12, 5), (17, 27), (26, 50), (39, 53), (44, 59), (2, 15), (41, 14), (21, 35), (43, 44), (16, 45), (27, 28), (1, 17), (30, 8), (5, 21), (6, 16), (11, 30), (36, 38), (18, 12), (42, 58), (31, 57), (38, 56), (9, 10), (10, 3), (14, 54), (25, 4), (34, 29), (23, 55), (28, 13), (19, 11), (15, 7), (24, 23), (29, 34)], ('tau_infinity', 1): [(0, 7), (2, 0), (5, 1), (6, 8), (15, 16), (1, 5), (8, 10), (13, 9), (20, 19), (12, 15), (18, 14), (16, 18), (4, 6), (17, 4), (11, 17), (7, 3)], ('tau_infinity', 2): [(0, 24), (3, 0), (7, 1), (8, 25), (12, 5), (18, 27), (27, 50), (2, 15), (11, 30), (16, 45), (44, 59), (42, 44), (39, 58), (36, 29), (32, 57), (28, 28), (20, 19), (34, 49), (30, 34), (25, 48), (1, 17), (9, 18), (6, 16), (5, 21), (22, 46), (10, 3), (19, 26), (31, 8), (38, 53), (26, 4), (15, 47), (40, 14), (14, 22), (37, 56), (29, 13), (24, 55)]}
MINORS={('r_infinity',1):-1,('r_infinity',2):-1,('tau_infinity',1):-1,('tau_infinity',2):1}


def construct_frames(chart):
    data=source.model(chart,'finite','triangular');out={}
    for degree in (1,2):
        O,powers,den,mons=source.relation_operator(data,degree)
        frame,cert=prescribed_kernel(O,data['parameters'],PIVOTS[chart,degree])
        assert frame.shape==((4,20) if degree==1 else (24,60))
        zero(cert['determinant']-MINORS[chart,degree])
        assert all(s.sympify(q).is_number and q!=0 for q in cert['free_coordinates'])
        N=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,len(powers)*i+k]*
            s.prod(data['variables'][z] for z in term) for k,term in enumerate(powers)))
        out[degree]=dict(N=N,frame=frame,operator=O,certificate=cert,powers=powers)
    return data,out


def verify_boundary(data,T):
    a,b,c,d,e=data['variables'];u,v,m,n=source.u,source.v,source.m,source.n
    first=data['mother_chart']=='r_infinity';delta=2*u+(1 if first else -1)
    P=c*c+2*m*u*c+m*v+n if first else -c*c+2*m*u*c+m*v-n
    E=schur(T,{e:0,d:1},[0,2],[1,2] if first else [2,3])
    zero(E[0,10 if first else 27]-(b if first else -b))
    zero(E[0,7] - a) if first else zero(E[1,12]+a)
    same_ideal(list(E.subs({a:0,b:0})),[P,c*(delta*c+v)],(n,c,m,u,v))
    E=schur(T,{e:0,d:0,c:1},[0,2],[0,1] if first else [0,2])
    zero(E[1,10 if first else 27]-(-1 if first else 1))
    E=schur(T,{e:0,d:0,c:0,b:1},[1,2],[3,9] if first else [1,11])
    f=a*a*(a-1)*(a+u+1) if first else a*(a-1)**2*(a+u+1)
    zero(E[1,0]-(-f if first else f))
    for q in E:zero(s.rem(s.Poly(q,a),s.Poly(f,a)).as_expr())
    assert T.subs({a:1,b:0,c:0,d:0,e:0}).rank()==3
    return dict(boundary_d1_ideal=['a','b','P(c)','c*(delta*c+v)'],
        c1_chart='empty',ab_points=['Q0','Q1','[-u-1:1:0:0:0]'],
        all_boundary_rank_at_least_two=True)


def verify_symmetric(data,T):
    a,b,c,d,e=data['variables'];u,v,m,n=source.u,source.v,source.m,source.n
    first=data['mother_chart']=='r_infinity';T=T.subs(m,0);delta=2*u+(1 if first else -1)
    p=v*v+n*delta*delta;c0=(1 if first else -1)*(u+1)*v
    d0=-(u+1)*(2*u+1) if first else 2*u*(u+1)
    B=T.subs(e,1);pc=2 if first else 3
    zero(B[1,pc]-(1 if first else -1))
    K=(B[[0,2,3],:]-B[[0,2,3],[pc]]/B[1,pc]*B[[1],:]).applyfunc(s.expand)
    qcol=3 if first else 1
    zero(K[:,qcol]-s.Matrix([0,-b-n,a] if first else [0,b,-a-n]))
    zero(K[0,0]-(c-c0));zero(K[0,1 if first else 2]-(-d+d0 if first else d-d0))
    zero(K[0,26 if first else 25]-(a+(u+1)*(b+n) if first else a+(u+1)*b+n))
    # Away from the forced plane, the whole first row must vanish, hence
    # the universal line. Verify the line itself in the full low-degree matrix.
    z,X,Y=s.symbols('z X Y')
    line={a:-(u+1)*z-(0 if first else n),b:z-(n if first else 0),c:c0,d:d0}
    along=K.subs(line,simultaneous=True).applyfunc(s.expand)
    zero(along[0,:]);zero(along[2,:]-(u+1)*along[1,:])
    plane={a:0,b:-n,c:c0+X,d:d0-Y} if first else {a:-n,b:0,c:c0+X,d:d0+Y}
    M=K.subs(plane,simultaneous=True)[:,[0,1] if first else [0,2]].applyfunc(s.expand)
    if first:M[2,:]=M[2,:]+delta*M[1,:]+v*M[0,:]
    else:M[2,:]=M[2,:]+2*u*M[1,:]-v*M[0,:]
    k=3*u+(2 if first else 1);sign=1 if first else -1
    canonical=s.Matrix([[X,Y],[-n*Y-p,X],[-k*p-2*n*delta*Y,sign*2*v*Y]])
    zero(M-canonical);zero(M[:2,:].det()-(X*X+n*Y*Y+p*Y))
    linear=sign*2*v*X+2*n*delta*Y+k*p
    zero(M[[0,2],:].det()-Y*linear)
    # For Y=0 the conic forces X=0, on the universal line.
    # A p!=0 fibre cannot make the extra line identically zero.
    assert s.expand(p.subs({v:0,n:0}))==0
    # The only possible rank-zero residual point is X=Y=p=0.
    zero(M[0,0]-X);zero(M[0,1]-Y);zero(M[1,0].subs({X:0,Y:0})+p)
    # The p=0 nonscalar residual support is at most one line; scalar may have two.
    zero(s.resultant(z*z+n,v*z-n*delta,z)-n*p)
    # Boundary P(c)=c(delta c+v)=0 at m=0 is the same homogeneous conic/line.
    same_ideal([z*z+n,z*(delta*z+v)],[z*z+n,v*z-n*delta],(z,n,u,v))
    return dict(delta=str(delta),p=str(p),universal_line={str(k):str(q) for k,q in line.items()},
        canonical_matrix=str(canonical),additional_plane_line=str(linear),
        D3='at most X=Y=0, only if p=0',
        mark_bounds={'p_nonzero':7,'p_zero_nonscalar':8,'scalar':11},
        scalar_condition='delta=v=0',boundary_endpoint_already_on_universal_line=True)


def verify_asymmetric(data,T):
    a,b,c,d,e=data['variables'];u,v,m,n=source.u,source.v,source.m,source.n
    first=data['mother_chart']=='r_infinity';delta=2*u+(1 if first else -1)
    x,D=s.symbols('x D');B=T.subs(e,1);cols=[2,3] if first else [1,3];rows=[0,1]
    zero(B[rows,cols].det()+m)
    E=(B[[2,3],:]-B[[2,3],cols]*B[rows,cols].inv()*B[rows,:]).applyfunc(s.cancel)
    d0=-(u+1)*(2*u+1) if first else 2*u*(u+1)
    c0=(1 if first else -1)*(u+1)*v
    aa=m*((2*u+1)*x+v) if first else m*(2*u*x+v)-n
    bb=m*x-n if first else m*x
    ab=a-(2*u+1)*(b+n)-m*v if first else -a+2*u*b+m*v-n
    zero(E[0,27 if first else 26]-ab)
    zero(ab.subs({a:aa,b:bb},simultaneous=True))
    after=E.subs({a:aa,b:bb,d:d0+D},simultaneous=True).applyfunc(s.cancel)
    zero(s.cancel(after[0,1 if first else 2]-(c-c0-x*D)))
    after=after.subs(c,c0+x*D).applyfunc(s.cancel)
    P=x*x+2*m*u*x+m*v+n if first else -x*x+2*m*u*x+m*v-n
    J=-delta*delta*(2*m*u*x+m*v+n)-v*v if first else delta*delta*(2*m*u*x+m*v-n)-v*v
    F=2*x*(delta*x+v)-u*P if first else 2*x*(delta*x+v)+(u-3)*P
    G=D*P+J
    zero(s.cancel(after[0,0]-G));zero(s.cancel(after[0,26 if first else 25]-(m if first else -m)*F))
    zero(J-((-delta*delta*P if first else delta*delta*P)+delta*delta*x*x-v*v))
    # Exhaustive coefficient solution of F identically zero; m remains arbitrary.
    u0=s.Rational(-2 if first else -1,3)
    v0=s.Rational(4 if first else -10,9)*m
    n0=-s.Rational(4 if first else 10,9)*m*m
    zero(s.Poly(F,x).coeff_monomial(x*x)-(3*u+(2 if first else 1)))
    zero(s.Poly(F.subs(u,u0),x).coeff_monomial(x)-2*(v-v0))
    assert s.diff(F.subs({u:u0,v:v0}).subs(x,0),n)!=0
    fzero={u:u0,v:v0,n:n0};zero(F.subs(fzero,simultaneous=True))
    # Common root line stratum and scalar two-line stratum.
    z=s.Symbol('z');line={n:z*(m-z),v:-delta*z}
    zero(P.subs(x,z).subs(line,simultaneous=True));zero((delta*x+v).subs(x,z).subs(line,simultaneous=True))
    # On F=0,P=0, the boundary points are line endpoints or genuine poles.
    # J specializes to a product of the two possible linear factors.
    zero(J-((-delta*delta if first else delta*delta)*P+(delta*x-v)*(delta*x+v)))
    # F=0 family: exact common factor and a uniform smooth conic plus one line.
    p0=s.factor(P.subs(fzero,simultaneous=True));j0=s.factor(J.subs(fzero,simultaneous=True))
    root=s.Rational(4 if first else -2,3)*m;factor=x-root
    zero(s.rem(s.Poly(p0,x),s.Poly(factor,x)).as_expr())
    jc=s.cancel(j0/factor);assert not jc.has(x) and s.cancel(jc/m).is_number and jc!=0
    zero(p0-(1 if first else -1)*x*factor)
    coords=[aa*P,bb*P,c0*P-x*J,d0*P-J,P]
    curve=[s.cancel(q.subs(fzero,simultaneous=True)/factor) for q in coords]
    assert all(s.Poly(q,x).degree()<=2 for q in curve)
    coefficient=s.Matrix([[s.Poly(curve[i],x).coeff_monomial(x**j) for j in range(3)] for i in [1,3,4]])
    determinant=s.factor(coefficient.det());assert s.cancel(determinant/m**2).is_number and determinant!=0
    infinity=[s.Poly(q,x).coeff_monomial(x*x) for q in curve]
    zero(infinity[0]+(u0+1)*infinity[1]);assert infinity[1]!=0
    assert infinity[2:]==[0,0,0]
    return dict(delta=str(delta),P=str(P),J=str(J),F=str(s.expand(F)),G=str(G),
        coordinate_substitution={'a':str(aa),'b':str(bb),'c':str(c0+x*D),'d':str(d0+D)},
        F_zero_family={str(k):str(q) for k,q in fzero.items()},
        conic_coefficient_minor=str(determinant),F_zero_support='smooth conic + one line + Q0,Q1',
        F_zero_mark_bound=11,D3_empty=True,
        F_nonzero_mark_bounds={'no_line':5,'one_line':7,'two_lines':9})


def verify_quartics(chart,branch):
    u,v,m,n=source.u,source.v,source.m,source.n;z=s.Symbol('z');first=chart=='r_infinity'
    delta=2*u+(1 if first else -1)
    if branch=='m0':sub={m:0};expected=8
    elif branch=='scalar_m0':sub={m:0,u:s.Rational(-1 if first else 1,2),v:0};expected=11
    elif branch=='line':sub={n:z*(m-z),v:-delta*z};expected=7
    elif branch=='two_lines':sub={u:s.Rational(-1 if first else 1,2),v:0};expected=9
    elif branch=='Fzero':
        sub={u:s.Rational(-2 if first else -1,3),v:s.Rational(4 if first else -10,9)*m,n:-s.Rational(4 if first else 10,9)*m*m};expected=11
    else:raise ValueError(branch)
    data=source.model(chart,'finite','triangular')
    data['inputs']=[s.factor(f.subs(sub,simultaneous=True)) for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))-set(data['source_variables']),key=s.default_sort_key))
    O,_,den,_=source.relation_operator(data,4,False);assert den==1;cert={}
    rows,_=polynomial_kernel_flint(O,data['parameters'],certificate=cert,verbose=False,name=chart+' triangular '+branch,native=True)
    assert len(rows)==expected and cert['rank']==70-expected and cert['original_operator_kernel_verified']
    return dict(branch=branch,parameters=list(map(str,data['parameters'])),substitution={str(k):str(q) for k,q in sub.items()},
        original_operator_shape=list(O.shape),exact_generic_rank=cert['rank'],uniform_quartic_lower_bound=expected,
        all_closed_parameter_values_retained=True,specialized_frame_independence_asserted=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--chart',choices=source.CHARTS+('all',),default='all');parser.add_argument('--json',type=Path)
    args=parser.parse_args();out=[]
    for chart in source.CHARTS if args.chart=='all' else (args.chart,):
        data,frames=construct_frames(chart);T=frames[1]['N'].row_join(frames[2]['N'])
        print('PASS triangular finite complete unit frames:',chart,flush=True)
        boundary=verify_boundary(data,T);sym=verify_symmetric(data,T);asym=verify_asymmetric(data,T)
        print('PASS triangular finite all projective support:',chart,flush=True)
        bounds=[verify_quartics(chart,b) for b in ('m0','scalar_m0','line','two_lines','Fzero')]
        print('PASS triangular finite uniform quartics:',chart,[q['uniform_quartic_lower_bound'] for q in bounds],flush=True)
        out.append(dict(chart=chart,frame_minors={str(d):str(q['certificate']['determinant']) for d,q in frames.items()},
            boundary=boundary,symmetric=sym,asymmetric=asym,quartics=bounds))
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,results=out),indent=2,ensure_ascii=False)+'\n')
