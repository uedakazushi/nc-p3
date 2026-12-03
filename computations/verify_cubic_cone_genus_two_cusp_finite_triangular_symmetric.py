#!/usr/bin/env python3
"""Finite cusp, lower triangular joint, symmetric roots: complete exclusion data.

2026-12-03 / v1. Rebuilds the original H5 source with g12=m=0.
Only tau and tau-1 are units. Uniform complete R1/R2 frames, all
projective boundary charts, the D3 singleton, a universal noncyclic
line and the residual plane conic are verified exactly. The generic
original quartic rank 62 gives a uniform lower bound 8 by vanishing
of all larger minors; specialized frame independence is not claimed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


PIVOTS = {
 1: [(21,19),(6,8),(9,0),(2,1),(0,7),(4,5),(1,6),(15,15),
     (8,10),(12,11),(13,9),(19,4),(7,3),(20,14),(16,18),(11,17)],
 2: [(47,59),(17,0),(18,27),(12,1),(3,5),(8,25),(0,24),(27,45),
     (45,14),(41,49),(6,15),(2,20),(22,30),(28,28),(35,4),(46,44),
     (16,50),(9,18),(11,16),(1,17),(5,21),(19,12),(10,3),(14,22),
     (20,19),(38,34),(15,47),(43,56),(21,8),(44,58),(32,57),(29,13),
     (24,55),(34,48),(36,29),(25,23)]
}


def eq(left, right=0):
    assert s.cancel(left-right) == 0, (left, right)


def construct_frames():
    data = source.model('triangular')
    tau,u,v,n = source.tau,source.u,source.v,source.n
    data['inputs'] = [s.factor(f.subs(source.m,0)) for f in data['inputs']]
    data['constraints'] = data['constraints'].subs(source.m,0)
    data['coefficient_frame'] = data['coefficient_frame'].subs(source.m,0)
    data['parameters'] = (tau,u,v,n)
    assert (data['constraints']*data['coefficient_frame']).applyfunc(s.cancel).is_zero_matrix
    results = {}
    for degree in (1,2):
        operator,powers,denominator,monomials = source.relation_operator(data,degree)
        assert operator.shape == ((22,20) if degree==1 else (48,60))
        frame,certificate = prescribed_kernel(operator,data['parameters'],PIVOTS[degree])
        assert certificate['rank'] == (16 if degree==1 else 36)
        expected = tau**65 if degree==1 else -tau**294
        eq(certificate['determinant'],expected)
        assert all(source.unit_on_chart(z) for z in certificate['free_coordinates'])
        Y = data['variables']
        relations = s.Matrix(4,frame.rows,lambda i,j:sum(
            frame[j,len(powers)*i+k]*s.prod(Y[z] for z in term)
            for k,term in enumerate(powers)))
        results[degree] = dict(operator=operator,frame=frame,certificate=certificate,
            powers=powers,N=relations,denominator=denominator,monomials=monomials)
    return data,results


def verify_support(data,results):
    tau,u,v,n = source.tau,source.u,source.v,source.n
    a,b,c,d,e = data['variables']
    A,x,y = s.symbols('A x y')
    N=n/tau**4;theta=1-1/tau;w=theta-u;delta=u-w
    p=v**2+N*delta**2;h=u+1+1/tau;K=3*u+1+2/tau
    cp=v*h/tau
    dp=-(2*tau**2*u**2+2*tau**2*u+3*tau*u+tau+1)/tau**3
    T=results[1]['N'].row_join(results[2]['N']);L=T[:,:4]
    expected_p=s.Matrix([0,e,tau*d-(u-1)**2*e,tau*(u-1)*d])
    expected_q=s.Matrix([0,0,tau**4*(a-tau*b)-n*e,tau**4*b])
    assert (L[:,2]-expected_p).applyfunc(s.cancel).is_zero_matrix
    assert (L[:,3]-expected_q).applyfunc(s.cancel).is_zero_matrix

    # e=1: the second coordinate of L2 is the unit 1.
    C=T.subs(e,1);E=(C-C[:,2]*C[1,:]).applyfunc(s.cancel)
    eq(E[0,0],tau**6*(c-cp));eq(E[0,1],tau**3*(d-dp))
    solved=E.subs({c:cp,d:dp,a:A+tau*b+N},simultaneous=True)
    eq(solved[0,15],tau**5*(h*A-b))
    line={a:N+(tau*h+1)*A,b:h*A,c:cp,d:dp}
    along=E.subs(line,simultaneous=True)
    assert all(s.cancel(z)==0 for z in along[0,:])
    assert all(s.cancel(along[3,j]-h*along[2,j])==0 for j in range(28))

    # q=0: all residual necessary equations come from this 3x2 matrix.
    plane=E.subs({a:N,b:0,c:cp+x/tau,d:dp+y/tau},simultaneous=True)
    B=plane[[0,2,3],[0,1]]*s.diag(tau**-5,tau**-2)
    B[2,:]=B[2,:]+(delta+1)*B[1,:]-v*B[0,:]
    canonical=s.Matrix([[x,y],[p-N*y,x],[K*p-2*N*delta*y,-2*v*y]])
    assert (B-canonical).applyfunc(s.cancel).is_zero_matrix
    eq(B[:2,:].det(),x**2+N*y**2-p*y)
    eq(B[[0,2],:].det(),-y*(K*p+2*v*x-2*N*delta*y))

    # Complete rank-one locus, including all original quadratics.
    star={a:N,b:0,c:cp,d:dp,e:1}
    point=T.subs(star,simultaneous=True)
    reduced=(point-point[:,2]*point[1,:]).applyfunc(s.cancel)
    eq(reduced[2,0],tau**5*p)
    for entry in reduced:
        if entry:
            quotient=s.cancel(entry/p)
            assert source.unit_on_chart(s.denom(quotient))
            eq(entry,p*quotient)

    # e=0,d=1: unit Schur elimination forces a=b=0 and the same plane equations.
    C=T.subs({e:0,d:1});rows=[0,2];cols=[1,2]
    pivot=C[rows,cols];eq(pivot.det(),tau**4)
    D=(C[[1,3],:]-C[[1,3],cols]*pivot.inv()*C[rows,:]).applyfunc(s.cancel)
    eq(D[1,17],-tau**5*a);eq(D[0,27],tau**6*(a-tau*b))
    D0=D.subs({a:0,b:0})
    eq(D0[1,27],tau**6*(c**2+N))
    eq(D0[1,0]-(3*u-1+1/tau)*D0[1,27],2*tau**6*(v*c-N*delta))
    # e=d=0,c=1 is empty, even on special u or tau values.
    C=T.subs({e:0,d:0,c:1});rows=[0,2];cols=[0,1]
    pivot=C[rows,cols];eq(pivot.det(),tau**9)
    D=(C[[1,3],:]-C[[1,3],cols]*pivot.inv()*C[rows,:]).applyfunc(s.cancel)
    eq(D[1,27],tau**6)
    # e=d=c=0: one exact minor gives the two fixed points and the line endpoint.
    C=T.subs({e:0,d:0,c:0})
    infinity_factor=(tau*u+tau+1)*a-tau*(tau*u+tau+2)*b
    eq(C[[1,2,3],[0,3,11]].det(),
       tau**17*a*(a-(tau-1)*b)**2*infinity_factor)
    eq(infinity_factor.subs({a:tau*h+1,b:h},simultaneous=True))
    # Rank one is impossible on this remaining boundary: a-b*tau=1
    # after the necessary projective normalization.
    candidate=C.subs({a:tau*(u-1)+1,b:u-1},simultaneous=True)
    q=candidate[:,3];eq(q[2],tau**4)
    eq(q[2]*candidate[1,11]-q[1]*candidate[2,11],-tau**13)

    # The closed nonscalar p=0 branch has one residual slope.
    z=s.symbols('z')
    eq(s.resultant(z**2+N,v*z-N*delta,z),N*p)
    # Useful independent scalar cubic, without asserting it generates I3.
    ell=a-N*e;t_num=tau*b-ell
    cubic=tau*d*t_num**2-e*b*((u-1)*t_num-b)
    eq(cubic.subs(dict(zip(data['variables'],data['inputs'])),simultaneous=True))
    return dict(parameters=['tau','u','v','n'],inverted_factors=['tau','tau-1'],
        scalar_condition='delta=v=0',p='v^2+(n/tau^4)*delta^2',
        D3='one point P* if p=0; empty otherwise; no boundary point',
        universal_line='a=N*e+(tau*h+1)*A,b=h*A,c=cp*e,d=dp*e',
        plane_conic='x^2+N*y^2-p*y*e=0',
        plane_residual_line='K*p*e+2*v*x-2*N*delta*y=0',
        p_nonzero_support='universal line plus at most four points',
        p_zero_nonscalar_support='two lines through P* plus two fixed points',
        all_projective_boundary_charts_verified=True,
        full_original_quadratics_in_D3_verified=True,
        full_Schur_ideal_equality_asserted=False,
        original_scalar_cubic=str(s.factor(cubic)))


def verify_quartics(data,verbose=True):
    operator,_,denominator,_=source.relation_operator(data,4,with_kernel=False)
    assert operator.shape==(97,70)
    certificate={}
    rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
        verbose=verbose,name='cusp triangular m=0 quartics',native=True)
    assert len(rows)==8 and certificate['rank']==62
    assert certificate['original_operator_kernel_verified']
    assert source.unit_on_chart(denominator)
    return dict(original_operator_shape=[97,70],exact_generic_rank=62,
        uniform_quartic_lower_bound=8,
        all_original_kernel_identities_checked=True,
        proof_of_uniformity='all 63-minors vanish identically on an integral parameter base',
        specialized_frame_independence_claimed=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);parser.add_argument('--quiet',action='store_true')
    args=parser.parse_args()
    data,results=construct_frames()
    print('PASS lower triangular cusp m=0: complete unit R1/R2 frames.',flush=True)
    support=verify_support(data,results)
    print('PASS complete projective support: universal line, residual conic, D3 singleton.',flush=True)
    quartics=verify_quartics(data,not args.quiet)
    print('PASS original quartics: uniform dimension at least 8.',flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            frames={str(j):dict(rank=R['certificate']['rank'],
                unit_minor=str(s.factor(R['certificate']['determinant'])))
                for j,R in results.items()},support=support,quartics=quartics),
            ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
