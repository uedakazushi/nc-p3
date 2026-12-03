#!/usr/bin/env python3
"""Uniform original R1/R2 frames and the degree-two rank-one locus.

2026-12-03 / v1. For finite r*tau*(r-tau)!=0, q=z^2-m*z+n and
G=[[u,1],[u*w-r/tau,w]], the original coefficient operators have ranks
16 and 36 everywhere. Fixed original pivot lists have unit maximal
minors; all polynomial kernel free coordinates are units. In particular
root collisions and m=0 are included. No cached frame or numeric sample
is read. The rank-one assertion concerns the complete relations of
degrees ONE AND TWO. Generation of every higher relation is not asserted.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_finite_nonscalar as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOTS={
 1:[(10,0),(2,1),(0,7),(3,8),(5,10),(13,15),(1,5),(14,14),
    (17,19),(7,9),(4,12),(16,3),(9,11),(8,4),(11,13),(12,18)],
 2:[(20,0),(14,1),(3,5),(0,24),(9,27),(4,25),(30,15),(25,45),
    (7,30),(39,59),(15,28),(42,29),(1,17),(2,3),(19,31),(13,50),
    (26,44),(10,26),(29,4),(5,18),(16,41),(17,34),(11,33),(6,32),
    (33,49),(37,19),(34,48),(21,43),(38,39),(40,58),(43,42),
    (45,40),(41,57),(36,14),(12,8),(23,38)]}


def construct_frames():
    data=source.model()
    r,tau=source.r,source.tau
    results={}
    for degree in (1,2):
        operator,powers,denominator,monomials=source.relation_operator(data,degree)
        assert operator.shape==((22,20) if degree==1 else (48,60))
        frame,certificate=prescribed_kernel(operator,data['parameters'],PIVOTS[degree])
        assert certificate['rank']==(16 if degree==1 else 36)
        assert frame.shape==((4,20) if degree==1 else (24,60))
        expected=(-r**19*tau**38*(r-tau)**16 if degree==1
                  else r**75*tau**156*(r-tau)**72)
        assert s.expand(certificate['determinant']-expected)==0
        assert source.unit_on_chart(expected)
        assert all(source.unit_on_chart(x) for x in certificate['free_coordinates'])
        Y=data['variables']
        N=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,len(powers)*i+k]*
             s.prod(Y[v] for v in term) for k,term in enumerate(powers)))
        results[degree]=dict(operator=operator,frame=frame,certificate=certificate,
             N=N,powers=powers,denominator=denominator,monomials=monomials)
    return data,results


def verify_rank_one(data,results):
    r,tau,u,w,m,n=source.r,source.tau,source.u,source.w,source.m,source.n
    a,b,c,d,e=data['variables'];L=results[1]['N']
    def eq(left,right=0):
        assert s.cancel(left-right)==0,(left,right)
    col2=s.Matrix([-e*m*tau,0,-(r-tau)*(a*tau**2+b*tau**3+e*n),
                  b*tau**2*(r-tau)])
    col3=s.Matrix([-e*(r**2*tau+1),e*r**2,
                  r**2*tau*d-e*r**2*tau**2*w-e*r*u,
                  r*tau*(c-d*u-e*r*(w-1))])
    assert (L[:,2]-col2).applyfunc(s.cancel).is_zero_matrix
    assert (L[:,3]-col3).applyfunc(s.cancel).is_zero_matrix
    # At e=0, cols 2,3 cannot both vanish at a projective point. They
    # have zero first two entries. Rank<=1 therefore kills these entries
    # in cols 0,1 as well, successively forcing d,c,a,b to vanish.
    top=L.subs(e,0)[:2,:2]
    expected=s.Matrix([[r*tau*(tau*c+(r-tau*u)*d),-d*tau*(r-tau)],
                       [-r**2*tau*a,tau*(r-tau)*(a+tau*b)]])
    assert (top-expected).applyfunc(s.cancel).is_zero_matrix
    # At e=1, row1,col3 is the unit r^2. Col2 then forces m=b=0 and
    # a=-n/tau^2. The remaining first-row equations solve c,d by units.
    preliminary={e:1,m:0,b:0,a:-n/tau**2}
    M=L.subs(preliminary,simultaneous=True)
    E=M[:,:3]*r**2-M[:,3]*M[1,:3]
    cp=-(n*r**3+n*u+r**3*tau**2-r**2*tau**3*u*w-r*tau*w+
          tau**2*u*w**2)/(r**2*tau**2)
    dp=(-n+r**3*tau**2*u+r**2*tau**3*w-tau**2*w**2)/(r**2*tau**2)
    eq(s.diff(E[0,1],d),-r**2*tau*(r-tau))
    eq(s.diff(E[0,0],c),r**3*tau**2)
    P=(n+tau**2*(u*w-r/tau))**2+tau**2*n*(u-w)**2
    z,lam=s.symbols('z lambda')
    v=u*w-r/tau
    eq(s.resultant(z**2+n,z**2+tau*(u-w)*z-tau**2*v,z),P)
    cover={n:-z**2,u:(lam-z)/tau,w:z/tau+r/lam}
    eq(P.subs(cover,simultaneous=True))
    eq(((tau*u+z)*(tau*w-z)-r*tau).subs(cover,simultaneous=True))
    specialized=E.subs({c:cp,d:dp},simultaneous=True).applyfunc(s.cancel)
    expected=s.zeros(4,3)
    expected[2,0]=r**2*P/tau**2
    expected[3,0]=r**4*P/tau**2
    expected[3,1]=-r**2*(r-tau)*P/tau**2
    assert (specialized-expected).applyfunc(s.cancel).is_zero_matrix
    # Evaluate EVERY original quadratic kernel vector in the quotient
    # QQ(r,tau,u,w)[n]/(P), using the original coordinate order.
    field=s.QQ.frac_field(r,tau,u,w)
    poly=lambda x:s.Poly(s.cancel(x),n,domain=field)
    pp=poly(P);assert pp.LC()==1
    point=[poly(-n/tau**2),poly(0),poly(cp),poly(dp),poly(1)]
    direction=[poly(x.subs({e:1,c:cp,d:dp},simultaneous=True)) for x in col3]
    R=results[2];K=R['frame'];powers=R['powers']
    products=[(point[i]*point[j]).rem(pp) for i,j in powers]
    checked=0
    for j in range(K.rows):
        evaluation=[]
        for i in range(4):
            z=poly(0)
            for k,product in enumerate(products):
                coefficient=K[j,15*i+k].subs(m,0)
                if coefficient:
                    z=(z+poly(coefficient)*product).rem(pp)
            evaluation.append(z)
        for i in range(4):
            assert (evaluation[i].mul_ground(field.from_sympy(r**2))-
                    direction[i]*evaluation[1]).rem(pp).is_zero,(j,i)
        checked+=1
    assert checked==24
    return dict(scope='complete original relations in degrees one and two',
       projective_e_zero_locus='empty',
       parameter_equations=['m=0',str(s.factor(P))+'=0'],
       unique_candidate_point=['-n/tau**2','0',str(cp),str(dp),'1'],
       full_original_quadratics_checked=checked,
       rank_at_candidate_exactly=1,
       resultant_and_root_cover_verified=True,
       all_degree_relation_generation_asserted=False,
       actual_three_generator_support='contained in the stated singleton, if nonempty')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    data,results=construct_frames()
    print('PASS node finite roots: original ranks 16,36 uniformly; unit minors.',flush=True)
    result=verify_rank_one(data,results)
    print('PASS complete degree<=2 rank-one locus: m=P=0, one point; e=0 empty.',flush=True)
    output=dict(date='2026-12-03',version=1,
       scope='node T=1,(1,1), finite nonzero distinct r,tau, ramified pencil, g12=1',
       all_finite_residual_quadratics_included=True,
       original_constraint_minor=str(data['constraint_minor']),
       input_frame_minor=str(data['frame_minor']),
       frames={str(k):dict(operator_shape=list(R['operator'].shape),
          exact_rank=R['certificate']['rank'],kernel_dimension=R['frame'].rows,
          original_unit_minor=str(s.factor(R['certificate']['determinant'])),
          all_free_coordinates_units=True) for k,R in results.items()},
       rank_one=result)
    if args.json:
        args.json.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
