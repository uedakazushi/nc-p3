#!/usr/bin/env python3
"""Exact support and quartic bounds for finite nodal g12=m=0.

2026-12-03 / v1. Rebuilds uniform complete original R1/R2 frames.
The universal line, residual plane conic, all projective boundaries,
unique possible D3 point, and exceptional conic stratum are checked
without dividing by v,n,p or any discriminant. Generic I4 rank62
gives a uniform lower bound8. The exceptional lower11 is checked by
verify_cubic_cone_genus_two_node_triangular_symmetric_exception.py.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_finite_nonscalar as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint

PIVOTS={
1:[(10,0),(2,1),(3,8),(0,7),(5,10),(13,15),(16,5),(1,6),
   (9,11),(7,13),(17,19),(19,9),(4,3),(11,14),(8,4),(12,12)],
2:[(20,0),(14,1),(3,5),(9,27),(4,25),(0,24),(30,15),(25,45),
   (7,30),(15,42),(13,50),(38,17),(2,20),(19,31),(34,3),(45,57),
   (1,21),(29,4),(5,18),(10,12),(39,59),(42,58),(37,48),(33,49),
   (6,32),(12,8),(41,22),(11,19),(17,34),(26,44),(21,29),(43,40),
   (40,56),(16,13),(22,14),(23,38)]}


def eq(left,right=0):
    assert s.cancel(left-right)==0,(left,right)


def construct_frames():
    data=source.model('triangular')
    r,tau,u,v,n=source.r,source.tau,source.u,source.v,source.n
    data['inputs']=[s.factor(f.subs(source.m,0)) for f in data['inputs']]
    data['constraints']=data['constraints'].subs(source.m,0)
    data['coefficient_frame']=data['coefficient_frame'].subs(source.m,0)
    data['parameters']=(r,tau,u,v,n)
    assert (data['constraints']*data['coefficient_frame']).applyfunc(s.cancel).is_zero_matrix
    allowed=(r,tau,r-tau,u);results={}
    for degree in (1,2):
        operator,powers,denominator,monomials=source.relation_operator(data,degree)
        assert operator.shape==((22,20) if degree==1 else (48,60))
        frame,certificate=prescribed_kernel(operator,data['parameters'],PIVOTS[degree])
        assert certificate['rank']==(16 if degree==1 else 36)
        expected=r**20*tau**34*u**15 if degree==1 else r**84*tau**150*u**66
        eq(certificate['determinant'],expected)
        assert all(source.unit_on_chart(z,allowed) for z in certificate['free_coordinates'])
        Y=data['variables']
        relations=s.Matrix(4,frame.rows,lambda i,j:sum(
            frame[j,len(powers)*i+k]*s.prod(Y[z] for z in term)
            for k,term in enumerate(powers)))
        results[degree]=dict(operator=operator,frame=frame,certificate=certificate,
            powers=powers,N=relations,denominator=denominator,monomials=monomials)
    return data,results


def schur(matrix,rows,cols):
    remaining=[i for i in range(4) if i not in rows]
    pivot=matrix[rows,cols]
    residual=matrix[remaining,:]-matrix[remaining,cols]*pivot.inv()*matrix[rows,:]
    return s.factor(pivot.det()),residual.applyfunc(s.cancel)


def verify_support(data,results):
    r,tau,u,v,n=source.r,source.tau,source.u,source.v,source.n
    a,b,c,d,e=data['variables'];A,N,x,y=s.symbols('A N x y')
    delta=u-r/(tau*u);p=v**2+N*delta**2
    cp=v*(tau-1/(r*tau*u));dp=r*(u+1/u)-1/(tau**2*u**2)
    K=r*tau*u**2+1/(tau*u);D=tau*u*p+2*N*r*delta
    T=results[1]['N'].row_join(results[2]['N']).subs(n,tau**2*N)
    expected_q=s.Matrix([0,0,-tau**2*(a+tau*b+N*e),tau**2*b])
    expected_p=s.Matrix([0,-r*u*e,-d*r*tau*u+e*r**2*tau+e*u**2,
                         d*tau*u**2+e*r**2-e*r*tau*u])
    assert (T[:,1]-expected_q).applyfunc(s.cancel).is_zero_matrix
    assert (T[:,3]-expected_p).applyfunc(s.cancel).is_zero_matrix
    C=T.subs(e,1);E=(C+C[:,3]*C[1,:]/(r*u)).applyfunc(s.cancel)
    eq(E[0,2],-tau**2*u**3*(d-dp))
    eq(E[0,0].subs(d,dp),r*tau**3*u*(c-cp))
    solved=E.subs({c:cp,d:dp,a:A-tau*b-N},simultaneous=True)
    eq(solved[0,23],-tau*(r*tau*u*A+b))
    line={a:-N+(1+r*tau**2*u)*A,b:-r*tau*u*A,c:cp,d:dp}
    along=E.subs(line,simultaneous=True)
    assert all(s.cancel(z)==0 for z in along[0,:])
    assert all(s.cancel(along[3,j]-r*tau*u*along[2,j])==0 for j in range(28))

    plane=E.subs({a:-N,b:0,c:cp+x/r,d:dp+y},simultaneous=True)
    B=plane[[0,2,3],[0,2]]*s.diag(1/(r*tau**3*u),-1/(tau**2*u**3))
    B[0,:]=r*B[0,:];B[1,:]=r*B[1,:]
    B[:,0]=B[:,0]+tau*u*v*B[:,1]/r;B[:,1]=B[:,1]/r
    B[2,:]=r*u*(B[2,:]+v*B[0,:]/(r*u)+B[1,:]/(r*tau*u**2))
    canonical=s.Matrix([[x,y],[p-N*r**2*y,x],[K*p+D*y,2*v*y]])
    assert (B-canonical).applyfunc(s.cancel).is_zero_matrix
    eq(B[:2,:].det(),x**2+N*r**2*y**2-p*y)
    eq(B[[0,2],:].det(),y*(2*v*x-K*p-D*y))
    star=E.subs({a:-N,b:0,c:cp,d:dp},simultaneous=True)
    eq(star[2,0],tau**3*u*p)
    for z in star:
        if z:
            quotient=s.cancel(z/p)
            assert source.unit_on_chart(s.denom(quotient),(r,tau,r-tau,u))
            eq(z,p*quotient)

    pivot,F=schur(T.subs({e:0,d:1}),[0,2],[2,3])
    eq(pivot,r*tau**3*u**4)
    eq(F[1,11],-a*tau**3*u);eq(F[1,24],b*tau**3*u)
    F0=F.subs({a:0,b:0})
    eq(F0[1,18],r*tau**5*u**3*(c**2+N))
    eq(F0[1,26]/(r*tau**3*u)-r**2*(c**2+N),tau*u*(D-2*v*r*c))
    pivot,F=schur(T.subs({e:0,d:0,c:1}),[0,2],[0,2])
    eq(pivot,-r**2*tau**5*u**4);eq(F[1,18],r**2*tau**4)
    boundary=T.subs({e:0,d:0,c:0})
    endpoint=r*tau*u*a+(r*tau**2*u+1)*b
    eq(boundary[[1,2,3],[0,1,10]].det(),
        -a*r*tau**9*u*(a-(r-tau)*b)**2*endpoint)
    eq(endpoint.subs({a:1+r*tau**2*u,b:-r*tau*u},simultaneous=True))
    candidate=boundary.subs({a:r-tau*u,b:u},simultaneous=True)
    eq(candidate[2,1],-r*tau**2)
    eq(candidate[2,1]*candidate[1,10]-candidate[1,1]*candidate[2,10],-r**3*tau**7*u)

    # The only p!=0 stratum where the additional line is identically zero.
    exceptional={v:0,u:-r**3,tau:-r**-5}
    for z in (v,K,D):eq(z.subs(exceptional,simultaneous=True))
    eq((r-tau).subs(exceptional,simultaneous=True),(r**6+1)/r**5)
    eq(p.subs(exceptional,simultaneous=True),4*N*r**6)
    # v=0 and p!=0 imply N*delta!=0; D=0 then means tau*u^2=-r.
    eq(D.subs(v,0),N*delta*(tau*u**2+r))
    eq((K*tau*u).subs(tau,-r/u**2),r**3/u+1)
    return dict(D3='P* iff p=0; no boundary point',
        p='v^2+(n/tau^2)*(u-r/(tau*u))^2',
        support='universal line plus residual conic/line section and two fixed points',
        generic_p_nonzero='one line and at most four points',
        p_zero_nonscalar='two lines through P* and two fixed points',
        exceptional='v=0,u=-r^3,tau=-r^-5: one line, conic and two fixed points',
        all_boundary_charts_checked=True,full_Schur_ideal_equality_claimed=False)


def verify_quartics(data,verbose=True):
    operator,_,_,_=source.relation_operator(data,4,with_kernel=False)
    assert operator.shape==(97,70)
    certificate={}
    rows,_=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
        verbose=verbose,name='node triangular m=0 quartics',native=True)
    assert certificate['rank']==62 and len(rows)==8
    assert certificate['original_operator_kernel_verified']
    return dict(generic_rank=62,uniform_kernel_lower_bound=8,
        original_polynomial_kernel_identities_verified=True,
        specialized_frame_independence_claimed=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);parser.add_argument('--quiet',action='store_true')
    args=parser.parse_args()
    data,results=construct_frames();print('PASS node triangular m=0: uniform complete original R1/R2.',flush=True)
    support=verify_support(data,results);print('PASS all projective support charts, D3 point and exceptional conic stratum.',flush=True)
    quartics=verify_quartics(data,not args.quiet);print('PASS node triangular m=0: uniform I4 lower bound8.',flush=True)
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
        support=support,quartics=quartics),ensure_ascii=False,indent=2)+'\n')
