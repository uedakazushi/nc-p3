#!/usr/bin/env python3
"""Uniform original node relations at the genuine attached (2,3)-jet.

2026-12-03 / v1.  Both det G=1 charts, all root and normal jet parameters.
Fixed original pivot pairs, never cached rows, certify complete 4/24 frames.
Only r (and triangular u) are inverted. No generic-basis specialization.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_general as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOTS={
    ('normalized', 1):[(16, 0), (8, 2), (0, 9), (1, 6), (7, 10), (15, 15), (4, 5), (5, 13), (2, 8), (13, 18), (3, 11), (19, 4), (11, 12), (6, 3), (9, 14), (10, 19)],
    ('normalized', 2):[(35, 0), (29, 2), (17, 9), (0, 29), (2, 20), (1, 23), (40, 15), (34, 45), (16, 30), (3, 28), (6, 16), (11, 4), (28, 32), (22, 39), (30, 57), (12, 42), (7, 27), (4, 22), (33, 3), (5, 19), (8, 37), (14, 33), (9, 34), (10, 31), (32, 48), (38, 18), (39, 49), (15, 10), (21, 35), (20, 40), (13, 12), (18, 43), (19, 58), (25, 44), (24, 38), (26, 59)],
    ('triangular', 1):[(16, 0), (0, 9), (8, 2), (1, 6), (7, 10), (15, 15), (19, 5), (5, 13), (2, 14), (17, 8), (13, 18), (3, 11), (4, 7), (11, 12), (18, 4), (6, 3)],
    ('triangular', 2):[(35, 0), (0, 29), (29, 2), (17, 9), (1, 23), (2, 20), (40, 15), (34, 45), (16, 30), (3, 44), (44, 16), (41, 28), (4, 14), (6, 21), (43, 19), (39, 4), (33, 3), (11, 17), (28, 32), (22, 39), (30, 57), (36, 58), (7, 27), (24, 42), (42, 38), (32, 48), (38, 49), (9, 18), (5, 26), (10, 31), (15, 10), (26, 33), (14, 40), (37, 52), (8, 13), (13, 12)],
}


def construct_frames(joint='normalized',degrees=(1,2)):
    data=source.model('node',joint)
    frames={}
    for degree in degrees:
        operator,powers,denominator,monomials=source.relation_operator(data,degree)
        frame,certificate=prescribed_kernel(operator,data['parameters'],PIVOTS[joint,degree])
        r,u=source.r,source.u
        expected={('normalized',1):r**39,('normalized',2):-3*r**172,
                  ('triangular',1):-r**33*u**15,('triangular',2):r**148*u**67}[joint,degree]
        assert sp.factor(certificate['determinant']-expected)==0
        assert certificate['rank']==(16 if degree==1 else 36)
        assert frame.rows==(4 if degree==1 else 24)
        assert source.unit_on_chart(certificate['determinant'],data['unit_factors'])
        assert all(source.unit_on_chart(x,data['unit_factors']) for x in certificate['free_coordinates'])
        count=len(powers);Y=data['variables']
        evaluation=sp.Matrix(4,frame.rows,lambda i,q:sum(frame[q,count*i+k]*sp.prod(Y[z] for z in inds)
                                                      for k,inds in enumerate(powers)))
        normalized=(evaluation*sp.diag(*[1/x for x in certificate['free_coordinates']])).applyfunc(sp.factor)
        frames[degree]=dict(operator=operator,powers=powers,denominator=denominator,
            monomials=monomials,frame=frame,certificate=certificate,
            matrix=evaluation,normalized_matrix=normalized)
    return data,frames


def verify_three_generator_support(data,frames):
    """Exact full R1/R2 rank-one locus, including d=0 and every parameter."""
    a,b,c,d,e=data['variables'];r,u,v,w,j,s=source.r,source.u,source.v,source.w,source.j,source.jet
    L=frames[1]['normalized_matrix'];N=frames[2]['matrix']
    normalized=data['joint']=='normalized'
    q=2 if normalized else 3
    universal=3 if normalized else 2
    assert (L[:,universal]-sp.Matrix([-d*s/r,0,-(a+c*r**2+d*j)/r,c])).applyfunc(sp.cancel).is_zero_matrix
    assert sp.cancel(L[1,q]-(d if normalized else -d/u))==0
    # At d!=0, the pivot row is zero in the universal column. Rank<=1
    # therefore forces s=c=0,a=-j after d=1.
    reduction={d:1,s:0,c:0,a:-j}
    reduced=L.subs(reduction,simultaneous=True)
    schur=sp.Matrix(4,4,lambda i,z:sp.factor(reduced[i,z]-reduced[i,q]*reduced[1,z]/reduced[1,q]))
    if normalized:
        candidate_b=-(j*r**3+j*u+r**3*u*w-r**3+u*w**2-w)/r**2
        candidate_e=(-j+r**3*(u-w)-w**2+1)/r**2
        P=(j+u*w-1)**2+j*(u-w)**2
    else:
        candidate_b=-v*(r**3*u+1)/(r**2*u)
        candidate_e=(u**2-1)*(r**3*u+1)/(r**2*u**2)
        P=v**2+j*(u-1/u)**2
    assert sp.cancel(schur[0,1]-(-1/r**2 if normalized else -u**2)*(e-candidate_e))==0
    assert sp.cancel(schur[2,1]-(-1/r if normalized else -r*u**2)*(b-candidate_b))==0
    point={**reduction,b:candidate_b,e:candidate_e}
    full=L.row_join(N).subs(point,simultaneous=True)
    complete_schur=sp.Matrix(4,full.cols,lambda i,z:sp.factor(full[i,z]-full[i,q]*full[1,z]/full[1,q]))
    assert sp.cancel(complete_schur[2,0]-P/r)==0
    # Every original quadratic column has zero Schur value on P=0.
    # Division by P is only an identity test; its reduced denominator is
    # required to be a unit on the ORIGINAL base, never a parameter cut.
    for value in complete_schur:
        quotient=sp.cancel(value/P)
        assert source.unit_on_chart(sp.denom(quotient),data['unit_factors'])
    # Boundary d=0: if the universal column is zero then a=c=0.
    # With a=c=d=0, a minor forces e=0; another forces b=0.
    boundary=L.subs({a:0,c:0,d:0})
    first=boundary.extract([0,2],[1,2 if normalized else 3]).det()
    assert sp.cancel(first-(-e**2/r if normalized else e**2*r*u))==0
    second=boundary.subs(e,0).extract([0,3],[0,2 if normalized else 1]).det()
    assert sp.cancel(second-b**2)==0
    # If the universal column is nonzero, all other row-1 values vanish.
    # Normalized: these are -a and a/r^2+c, forcing the column itself zero.
    if normalized:
        assert L[1,0].subs(d,0)==-a
        assert sp.cancel(L[1,1].subs(d,0)-a/r**2-c)==0
    else:
        # Triangular: row 0 first forces e=b=0; row 1 forces
        # a=r^2(1/u-1)c, and nonzero universal column then gives c!=0.
        assert sp.cancel(L[0,1].subs(d,0)+e*u**2)==0
        assert sp.cancel(L[0,0].subs({d:0,e:0})-b)==0
        assert sp.cancel(L[1,0].subs(d,0)+a*u+c*r**2*(u-1))==0
        boundary_point={a:r**2*(1/u-1),b:0,c:1,d:0,e:0}
        qcol=L[:,universal].subs(boundary_point,simultaneous=True)
        assert qcol[1]==0 and qcol[3]==1
        qquad=N[:,7].subs(boundary_point,simultaneous=True)
        assert sp.cancel(qquad[1]-r**6*u)==0
    return dict(condition='s=0 and P=0',P=str(sp.factor(P)),
        point=[str(-j),str(candidate_b),'0','1',str(candidate_e)],
        full_linear_quadratic_rank_one_iff=True,d_zero_empty=True,
        all_parameters_including_j_zero=True)


def verify():
    result={}
    for joint in ('normalized','triangular'):
        data,frames=construct_frames(joint)
        result[joint]={str(degree):dict(rank=entry['certificate']['rank'],
            dimension=entry['frame'].rows,original_shape=list(entry['operator'].shape),
            determinant=str(sp.factor(entry['certificate']['determinant'])),
            original_identity=True,all_parameter_unit_minor=True,
            free_coordinates=[str(x) for x in entry['certificate']['free_coordinates']])
            for degree,entry in frames.items()}
        result[joint]['D3low']=verify_three_generator_support(data,frames)
        print(joint,'uniform original R1/R2 PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
