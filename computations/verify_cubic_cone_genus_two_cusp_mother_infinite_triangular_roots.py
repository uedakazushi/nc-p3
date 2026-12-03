#!/usr/bin/env python3
"""All triangular cuspidal infinity-mother charts with an infinity residual root.

2026-12-03 / v1. Rebuilds original H5, exact complete R1/R2 frames away
from one necessary rank-drop divisor, the full projective D2/D3 support,
and original quartic bounds on all exceptional strata. The rank-drop
divisor is checked separately from the original degree-one operator.
No saved relation rows, generic specialization, or numerical sampling.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_mother_infinite as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


PIVOTS={('r_infinity', 'simple_infinity', 1): [(0, 6), (2, 0), (6, 8), (14, 15), (11, 10), (8, 2), (19, 19), (1, 5), (16, 4), (7, 7), (12, 9), (18, 14), (15, 18), (13, 12), (10, 16), (4, 1)], ('r_infinity', 'simple_infinity', 2): [(0, 20), (3, 0), (8, 22), (17, 27), (26, 45), (21, 30), (16, 2), (39, 49), (44, 59), (2, 15), (30, 4), (41, 14), (1, 16), (27, 28), (36, 34), (43, 44), (9, 18), (10, 3), (33, 48), (18, 12), (20, 9), (15, 46), (25, 32), (31, 57), (29, 19), (34, 29), (38, 41), (42, 58), (14, 50), (23, 52), (24, 11), (19, 24), (28, 26), (32, 53), (5, 5), (6, 1)], ('r_infinity', 'double_infinity', 1): [(0, 6), (2, 0), (6, 7), (14, 15), (11, 10), (19, 19), (12, 8), (16, 4), (18, 14), (13, 3), (17, 13), (10, 16), (7, 2), (15, 9), (1, 5), (4, 1)], ('r_infinity', 'double_infinity', 2): [(0, 20), (3, 0), (8, 21), (17, 24), (26, 45), (21, 30), (39, 49), (44, 59), (41, 14), (43, 44), (38, 13), (42, 43), (40, 29), (37, 28), (34, 27), (31, 26), (27, 25), (35, 12), (32, 11), (28, 10), (23, 23), (18, 9), (30, 4), (36, 34), (2, 15), (25, 3), (9, 17), (33, 33), (20, 46), (10, 2), (1, 16), (19, 18), (14, 50), (24, 8), (5, 5), (6, 1)], ('tau_infinity', 'simple_infinity', 1): [(0, 6), (2, 0), (6, 8), (14, 2), (18, 17), (1, 5), (8, 10), (11, 15), (12, 9), (19, 19), (17, 14), (15, 18), (7, 7), (16, 4), (10, 16), (4, 1)], ('tau_infinity', 'simple_infinity', 2): [(0, 20), (3, 0), (8, 22), (16, 27), (20, 2), (32, 9), (38, 54), (2, 15), (11, 30), (15, 45), (41, 59), (39, 44), (36, 58), (33, 29), (29, 57), (25, 28), (31, 49), (18, 19), (27, 34), (23, 48), (28, 47), (1, 16), (9, 18), (35, 11), (40, 56), (10, 17), (24, 4), (14, 46), (17, 23), (37, 14), (34, 53), (13, 50), (30, 13), (22, 52), (5, 5), (6, 1)], ('tau_infinity', 'double_infinity', 1): [(0, 6), (2, 0), (6, 7), (17, 4), (19, 19), (1, 5), (8, 10), (11, 15), (12, 8), (18, 14), (16, 13), (14, 9), (15, 3), (7, 2), (10, 16), (4, 1)], ('tau_infinity', 'double_infinity', 2): [(0, 20), (3, 0), (8, 21), (16, 24), (27, 4), (39, 14), (41, 59), (2, 15), (11, 30), (15, 45), (33, 49), (40, 44), (38, 43), (30, 34), (18, 18), (36, 29), (34, 28), (26, 33), (31, 27), (28, 26), (24, 25), (22, 19), (37, 13), (9, 17), (23, 3), (1, 16), (10, 2), (14, 46), (17, 22), (35, 12), (32, 11), (13, 50), (25, 10), (21, 23), (5, 5), (6, 1)]}
CLOSED_PIVOTS={('r_infinity', 'simple_infinity'): [(0, 6), (2, 0), (6, 8), (14, 15), (11, 10), (8, 2), (19, 19), (1, 5), (16, 4), (7, 3), (12, 9), (15, 13), (10, 11), (13, 7), (17, 14)], ('r_infinity', 'double_infinity'): [(0, 6), (2, 0), (6, 7), (8, 10), (11, 15), (16, 4), (19, 19), (7, 2), (12, 8), (13, 3), (17, 13), (18, 14), (10, 16), (15, 9), (1, 1)], ('tau_infinity', 'simple_infinity'): [(0, 6), (2, 0), (6, 8), (14, 2), (18, 17), (1, 5), (8, 10), (11, 15), (12, 9), (17, 14), (19, 19), (15, 18), (7, 3), (10, 11), (13, 4)], ('tau_infinity', 'double_infinity'): [(0, 6), (2, 0), (6, 7), (17, 4), (19, 19), (1, 5), (8, 10), (11, 15), (12, 8), (16, 13), (18, 14), (14, 9), (7, 2), (15, 3), (10, 11)]}


def zero(expression):
    if isinstance(expression,s.MatrixBase):
        assert expression.applyfunc(s.cancel).is_zero_matrix
    else:
        assert s.cancel(expression)==0, s.factor(expression)


def construct_frames(chart,roots):
    data=source.model(chart,roots,'triangular');result={}
    kappa=source.u+1 if chart=='r_infinity' else source.u-1
    for degree in (1,2):
        M,powers,denominator,_=source.relation_operator(data,degree)
        frame,cert=prescribed_kernel(M,data['parameters'],PIVOTS[chart,roots,degree])
        assert cert['rank']==(16 if degree==1 else 36)
        assert frame.rows==(4 if degree==1 else 24)
        assert s.cancel(cert['determinant']/kappa**degree) in (-1,1)
        assert all(s.sympify(x).is_number and x!=0 for x in cert['free_coordinates'])
        assert denominator==1
        Y=data['variables']
        N=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,len(powers)*i+k]*
            s.prod(Y[z] for z in term) for k,term in enumerate(powers)))
        result[degree]=dict(operator=M,frame=frame,N=N,certificate=cert)
    # The otherwise omitted closed divisor has five independent original
    # linear relations, not a specialized incomplete four-vector frame.
    u0=-1 if chart=='r_infinity' else 1
    M=result[1]['operator'].subs(source.u,u0)
    parameters=tuple(p for p in data['parameters'] if p!=source.u)
    frame,cert=prescribed_kernel(M,parameters,CLOSED_PIVOTS[chart,roots])
    assert cert['rank']==15 and frame.shape==(5,20)
    assert s.sympify(cert['determinant']).is_number and cert['determinant']!=0
    assert all(s.sympify(x).is_number and x!=0 for x in cert['free_coordinates'])
    result['closed']=dict(u=u0,rank=15,kernel_dimension=5,
        constant_minor=str(cert['determinant']))
    return data,result


def schur(T,sub,rows,cols,kappa):
    B=T.subs(sub);remaining=[i for i in range(4) if i not in rows]
    determinant=s.factor(B[rows,cols].det())
    assert any(s.cancel(determinant/kappa**power) in (-1,1)
               for power in range(3)),determinant
    return (B[remaining,:]-B[remaining,cols]*B[rows,cols].inv()*B[rows,:]).applyfunc(s.cancel)


def ideal_zero(E,generators,variables):
    G=s.groebner(generators,*variables,order='lex')
    for entry in E:
        numerator,_=s.fraction(s.cancel(entry))
        zero(G.reduce(s.expand(numerator))[1])


def verify_double(chart):
    data,F=construct_frames(chart,'double_infinity')
    a,b,c,d,e=data['variables'];u,v=source.u,source.v
    first=chart=='r_infinity';kappa=u+1 if first else u-1
    T=F[1]['N'].row_join(F[2]['N'])
    E=schur(T,{e:1},[1,2],[2,3],kappa)
    C=(2*u*u+2*u+1)*d-(2*u*u+3*u+1) if first else 2*u*(u+1)*d
    zero(E[0,0]-(-c+C if first else c-C))
    zero(E[0,6]-(-b+d*d*v if first else b-d*d*v))
    zero(E[0,22]-(-(d-1)*(d+u+1) if first else d*(d+u+1)))
    # The second root gives a whole line parallel to the a coordinate.
    d0=-u-1;c0=s.expand(C.subs(d,d0))
    zero(E.subs({d:d0,c:c0,b:d0*d0*v},simultaneous=True))
    # At the first root the only condition is a*(u+2), or a*(u+1).
    d1=s.Integer(1) if first else s.Integer(0)
    c1=C.subs(d,d1);theta=u+2 if first else u+1
    EE=E.subs({d:d1,c:c1,b:d1*d1*v},simultaneous=True)
    zero(EE[1,6]-a*theta)
    ideal_zero(EE,[a*theta],[a,u,v])
    # When theta=0 these two root lines coincide, so no extra line is lost.
    zero((d0-d1).subs(u,-2 if first else -1))
    # The complete e=0 boundary.
    E=schur(T,{e:0,d:1},[2,3],[2,3],kappa)
    zero(E[0,22]-(-1 if first else 1))
    B=T.subs({e:0,d:0,c:1})
    zero(B[[0,2,3],[0,1,2]].det()-(-1 if first else 1))
    B=T.subs({e:0,d:0,c:0,b:1})
    zero(B[[0,1],:]);zero(B[[2,3],[0,4]].det()-(-kappa if first else kappa))
    zero(T.subs({a:1,b:0,c:0,d:0,e:0}))
    return dict(chart=chart,roots='double_infinity',closed_rank_drop=F['closed'],
        D2='two lines through Pa and at most one point',D3_contained_in='Pa',all_original_quadratic_relations_zero_at_Pa=True,
        marks_at_most=7,all_projective_charts_verified=True)


def verify_simple(chart):
    data,F=construct_frames(chart,'simple_infinity')
    a,b,c,d,e=data['variables'];u,v,h=source.u,source.v,source.h
    first=chart=='r_infinity';kappa=u+1 if first else u-1;x=s.Symbol('x')
    T=F[1]['N'].row_join(F[2]['N'])
    E=schur(T,{e:1},[0,1],[3,2] if first else [2,3],kappa)
    c0=x+h if first else x;b0=-x*d if first else -x*d-h*(u+1)
    v0=2*u*x-h if first else 2*u*x+h
    root=2*u*x-h-v if first else 2*u*x+h-v
    zero(E[0,26 if first else 27].subs(c,c0)-(-root if first else root))
    zero(E[0 if first else 1,1 if first else 27].subs(c,c0)-(b-b0))
    EE=E.subs({c:c0,b:b0,v:v0},simultaneous=True).applyfunc(s.expand)
    A=a+x*x if first else a-x*x;D=d-u if first else d+1;Y=u if first else u-3
    g1=Y*A-2*x*(h+x);g2=D*A-(h-x)*(h+x)
    if first:
        zero(EE[0,19]+EE[0,7]+(u+1)*g1)
        zero(EE[0,7]+g2)
    else:
        zero(EE[0,26]-g1);zero(EE[0,8]+g2)
    ideal_zero(EE,[g1,g2],[a,d,x,h,u])
    # e=0,d=1: c=a=0, root(-b)=0, b(b-h)=0.
    E=schur(T,{e:0,d:1},[0,2] if first else [0,3],
        [0,2] if first else [0,3],kappa)
    zero(E[0,1]-(-c if first else c))
    zero(E[0,5 if first else 17].subs(c,0)+a)
    boundary_v=-2*u*b-h if first else h-2*u*b
    if first:zero(E[1,1].subs(c,0)+2*b*u+h+v)
    else:zero(kappa*E[1,1].subs(c,0)-(2*b*u-h+v))
    EE=E.subs({a:0,c:0,v:boundary_v},simultaneous=True)
    zero((EE[1,5] if first else kappa*EE[1,6])-(-2 if first else 2)*b*(b-h))
    ideal_zero(EE,[b*(b-h)],[b,h,u])
    # e=d=0,c=1: Q, extended to the line Pa-Q precisely at theta=0.
    E=schur(T,{e:0,d:0,c:1},[1,2],[0,3] if first else [0,2],kappa)
    bQ=u+1 if first else s.Integer(0);theta=u+2 if first else u+1
    zero(E[0,4 if first else 5]-(b-bQ))
    EE=E.subs(b,bQ)
    zero(EE[1,4 if first else 5]-(-a*theta if first else a*theta))
    ideal_zero(EE,[a*theta],[a,u,h,v])
    # The universal line M=<Pa,Pb> and its only rank <=1 point Pa.
    B=T.subs({e:0,d:0,c:0,b:1})
    zero(B[[0,1],:]);zero(B[[2,3],[0,1]].det()-(-kappa if first else kappa))
    zero(T.subs({a:1,b:0,c:0,d:0,e:0}))
    return dict(chart=chart,roots='simple_infinity',closed_rank_drop=F['closed'],
        root_polynomial=str(root),canonical_ideal=[str(g1),str(g2)],
        D3_contained_in='Pa',all_original_quadratic_relations_zero_at_Pa=True,
        all_projective_charts_verified=True)


def verify_exceptional_curves():
    # The only linear-root degeneracy is u=0, v=-h or v=h.
    a,d,x,h=s.symbols('a d x h');A=a+x*x
    r_generators=[-2*x*(h+x),d*A-(h-x)*(h+x)]
    # x=0 is a plane conic; x=-h gives two lines d*(a+h^2)=0.
    zero(r_generators[0].subs(x,0));zero(r_generators[1].subs(x,0)-(d*a-h*h))
    zero(r_generators[0].subs(x,-h));zero(r_generators[1].subs(x,-h)-d*(a+h*h))
    z,w=s.symbols('z w')
    curve=s.Matrix([2*z**3-4*h*z*z*w,-3*z*z*w+3*h*z*w*w,
                    6*z*z*w,3*z*w*w-9*h*w**3,6*z*w*w])
    # For z,w !=0, it is the tau-infinity canonical rational component.
    aa=(x*x-2*h*x)/3;dd=(x-3*h)/(2*x)
    zero(curve.subs({z:x,w:1})-6*x*s.Matrix([aa,-x*dd-h,x,dd,1]))
    zero(-3*(aa-x*x)-2*x*(h+x))
    zero((dd+1)*(aa-x*x)-(h-x)*(h+x))
    zero(curve.subs({z:1,w:0})-s.Matrix([2,0,0,0,0]))
    zero(curve.subs({z:0,w:1})-s.Matrix([0,0,0,-9*h,0]))
    conic=curve.subs(h,0).applyfunc(lambda q:s.cancel(q/z))
    assert all(s.Poly(q,z,w).total_degree()==2 for q in conic if q!=0)
    zero(conic.subs({z:0,w:1})-s.Matrix([0,0,0,3,6]))
    return dict(r_zero_leading='plane conic + two root lines + M + Q; <=16 marks',
        tau_zero_leading='degree<=3 curve + root line + M + Pc; <=17 marks',
        tau_zero_leading_curve_contains_Pa=True,
        h_zero_base_factor_removed=True)


def verify_quartics(chart,roots,branch,sub,expected):
    data=source.model(chart,roots,'triangular')
    data['inputs']=[s.factor(f.subs(sub,simultaneous=True)) for f in data['inputs']]
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
        -set(data['source_variables']),key=s.default_sort_key))
    operator,_,denominator,_=source.relation_operator(data,4,False)
    assert denominator==1;cert={}
    K,_=polynomial_kernel_flint(operator,data['parameters'],certificate=cert,
        verbose=False,name=chart+' '+roots+' '+branch,native=True)
    assert len(K)==expected and cert['rank']==70-expected
    assert cert['original_operator_kernel_verified']
    return dict(chart=chart,roots=roots,branch=branch,
        substitution={str(k):str(z) for k,z in sub.items()},
        original_operator_shape=list(operator.shape),generic_exact_rank=cert['rank'],
        uniform_quartic_lower_bound=expected,
        uniformity='larger original minors vanish over each integral parameter base',
        special_fibre_frame_independence_asserted=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();supports=[];quartics=[];u,v,h=source.u,source.v,source.h
    for chart in source.CHARTS:
        supports.append(verify_double(chart));supports.append(verify_simple(chart))
        print('PASS rank-drop, complete original frames and all projective support:',chart,flush=True)
        cases=[('double_infinity','all',{},11),('simple_infinity','all',{},7),
            ('simple_infinity','boundary_line',{u:-2 if chart=='r_infinity' else -1},9),
            ('simple_infinity','root_line',{v:-(2*u+(1 if chart=='r_infinity' else -1))*h},9),
            ('simple_infinity','zero_leading',{u:0,v:-h if chart=='r_infinity' else h},16)]
        if chart=='tau_infinity':cases += [
            ('simple_infinity','conic',{u:3,v:h},11),
            ('simple_infinity','two_root_lines',{u:3,v:-5*h},11)]
        for roots,branch,sub,expected in cases:
            quartics.append(verify_quartics(chart,roots,branch,sub,expected))
        print('PASS uniform original quartic bounds:',chart,flush=True)
    curves=verify_exceptional_curves();print('PASS exceptional curves and all endpoint limits',flush=True)
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
        supports=supports,quartics=quartics,curves=curves),ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':
    main()

