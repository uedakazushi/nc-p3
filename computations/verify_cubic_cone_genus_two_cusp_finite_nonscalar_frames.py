#!/usr/bin/env python3
"""Uniform cusp finite-root R1/R2 frames and exact low-degree rank-one locus.

2026-12-03 / v1.  The original five-section model has r=g12=1,
tau*(tau-1) invertible and residual q=z^2-m*z+n, including repeated
or zero roots.  Fixed original pivot pairs reconstruct both kernels;
all maximal minors and free coordinates are units on the entire base.
Every quadratic is checked over QQ[tau,u,v,n]/(P), using polynomial
homogeneous coordinates, without a generic-only denominator.  The
rank-one locus concerns all original relations in degrees one and two.
All-degree generation, or existence of an actual window, is not asserted.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOTS={
 1:[(21,19),(9,0),(0,7),(3,8),(2,1),(1,5),(13,9),(15,15),
    (8,10),(20,14),(4,6),(19,4),(16,18),(7,12),(11,13),(12,3)],
 2:[(47,59),(17,0),(12,1),(3,5),(0,24),(18,27),(4,25),(27,45),
    (46,44),(2,15),(45,14),(22,30),(1,17),(28,28),(41,49),
    (44,58),(35,4),(36,29),(5,18),(9,39),(19,26),(6,16),
    (32,57),(16,31),(11,35),(20,19),(43,43),(29,41),(14,54),
    (38,34),(31,47),(24,42),(25,13),(10,12),(15,8),(30,23)]}


def construct_frames():
    data=source.model()
    T=source.tau
    results={}
    for degree in (1,2):
        operator,powers,denominator,monomials=source.relation_operator(data,degree)
        assert operator.shape==((22,20) if degree==1 else (48,60))
        frame,certificate=prescribed_kernel(operator,data['parameters'],PIVOTS[degree])
        assert certificate['rank']==(16 if degree==1 else 36)
        assert frame.shape==((4,20) if degree==1 else (24,60))
        expected=(T**64*(T-1)**16 if degree==1 else T**298*(T-1)**72)
        assert s.expand(certificate['determinant']-expected)==0
        assert source.unit_on_chart(expected)
        assert all(source.unit_on_chart(x) for x in certificate['free_coordinates'])
        Y=data['variables']
        N=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,len(powers)*i+k]*
             s.prod(Y[z] for z in term) for k,term in enumerate(powers)))
        results[degree]=dict(operator=operator,frame=frame,certificate=certificate,
             N=N,powers=powers,denominator=denominator,monomials=monomials)
    return data,results


def verify_rank_one(data,results):
    T,u,v,m,n=source.tau,source.u,source.v,source.m,source.n
    a,b,c,d,e=data['variables'];L=results[1]['N']
    def eq(left,right=0):
        assert s.cancel(left-right)==0,(left,right)
    col=s.Matrix([-(2*T+1)*e,-T*e,
                  -T**2*d+T*((u-1)**2+v)*e,
                  T**2*(c-(u-1)*d)])
    extra=s.Matrix([e*m*T**2,0,(T-1)*(a*T**4-b*T**5-e*n),
                    b*T**4*(T-1)])
    assert (L[:,3]-col).applyfunc(s.cancel).is_zero_matrix
    assert (L[:,2]-T*L[:,1]-extra).applyfunc(s.cancel).is_zero_matrix
    # At e=0, col and extra cannot both vanish projectively.  Their
    # first two entries are zero, so rank<=1 kills the top entries of
    # columns 0,1.  The displayed matrix forces d,c,a,b successively.
    expected=s.Matrix([[T**3*c+(-T**3*u+T**3-T**2)*d,
                         -T**5*(T-1)*d],
                       [a*T**2,T**5*(T-1)*(a-T*b)]])
    assert (L.subs(e,0)[:2,:2]-expected).applyfunc(s.cancel).is_zero_matrix
    # At e=1 the pivot (row1,col3)=-T is a unit.  Extra then forces
    # m=b=0 and a=n/T^4.  Two entries solve c,d by units.
    M=L.subs({e:1,m:0,b:0,a:n/T**4},simultaneous=True)
    E=(M-M[:,3]*M[1,:]/M[1,3]).applyfunc(s.cancel)
    dp=-(n+2*T**4*u**2+2*T**4*u+T**4*v+3*T**3*u+T**3+T**2)/T**5
    cp=(-n*u+3*n+T**4*u*v+T**4*v+T**3*v)/T**5
    eq(s.diff(E[0,1],d),-T**5*(T-1))
    eq(s.diff(E[0,0],c),T**3)
    P=(n+T**4*v)**2+n*T**2*(2*T*u-T+1)**2
    z=s.Symbol('z');w=1-1/T-u
    eq(P,s.resultant(z**2+n,z**2+T**2*(u-w)*z-T**4*v,z))
    specialized=E.subs({c:cp,d:dp},simultaneous=True).applyfunc(s.cancel)
    expected=s.zeros(4,4)
    expected[2,0]=P/T**6
    expected[3,0]=2*P/T**6
    expected[3,1]=-(T-1)*P/T**4
    expected[3,2]=-(T-1)*P/T**3
    assert (specialized-expected).applyfunc(s.cancel).is_zero_matrix
    # Use homogeneous coordinates T^5*(n/T^4,0,cp,dp,1), so that
    # every identity below lies in the POLYNOMIAL quotient by monic P.
    coefficient_ring=s.QQ.poly_ring(T,u,v)
    poly=lambda x:s.Poly(s.expand(x),n,domain=coefficient_ring)
    pp=poly(P);assert pp.LC()==1
    coordinates=[n*T,0,s.cancel(cp*T**5),s.cancel(dp*T**5),T**5]
    point=[poly(x) for x in coordinates]
    point_substitution=dict(zip(data['variables'],coordinates))
    direction=[poly(z.subs(point_substitution,simultaneous=True)) for z in col]
    eq(direction[1].as_expr(),-T**6)
    R=results[2];K=R['frame'];powers=R['powers']
    products=[(point[i]*point[j]).rem(pp) for i,j in powers]
    checked=0
    for j in range(K.rows):
        evaluation=[]
        for i in range(4):
            z=poly(0)
            for k,product in enumerate(products):
                coefficient=K[j,15*i+k].subs(m,0)
                if coefficient:z=(z+poly(coefficient)*product).rem(pp)
            evaluation.append(z)
        for i in range(4):
            assert (direction[1]*evaluation[i]-direction[i]*evaluation[1]).rem(pp).is_zero,(j,i)
        checked+=1
    assert checked==24
    return dict(scope='complete original relations in degrees one and two',
       projective_e_zero_locus='empty',parameter_equations=['m=0',str(s.factor(P))+'=0'],
       unique_candidate_point=['n/tau**4','0',str(cp),str(dp),'1'],
       full_original_quadratics_checked=checked,
       verification_ring='QQ[tau,u,v,n]/(P), with P monic in n',
       rank_at_candidate_exactly=1,
       all_degree_relation_generation_asserted=False,
       actual_three_generator_support='contained in the stated singleton, if nonempty')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    data,results=construct_frames()
    print('PASS cusp finite roots: original ranks 16,36 uniformly; unit minors.',flush=True)
    result=verify_rank_one(data,results)
    print('PASS complete degree<=2 rank-one locus: m=P=0, one point; e=0 empty.',flush=True)
    output=dict(date='2026-12-03',version=1,
       scope='cusp j=d=1, r=1, finite nonzero tau!=1, ramified pencil, g12=1',
       all_finite_residual_quadratics_included=True,
       original_constraint_minor=str(data['constraint_minor']),input_frame_minor=str(data['frame_minor']),
       frames={str(k):dict(operator_shape=list(R['operator'].shape),
          exact_rank=R['certificate']['rank'],kernel_dimension=R['frame'].rows,
          original_unit_minor=str(s.factor(R['certificate']['determinant'])),
          all_free_coordinates_units=True) for k,R in results.items()},rank_one=result)
    if args.json:args.json.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
