#!/usr/bin/env python3
"""Exact support cover for finite nodal nonscalar joints with m!=0.

Rebuilds the COMPLETE original degree-one/two frames. Selected Schur entries
give a support containment, not an unproved equality of all Schur ideals.
The cubic R may vanish identically; all four resulting parameter charts
are retained, with a uniform original quadric and a rational-curve cover.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_finite_nonscalar as source
import verify_cubic_cone_genus_two_node_finite_nonscalar_frames as frames
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint

r,tau,u,w,m,n=source.r,source.tau,source.u,source.w,source.m,source.n
a,b,c,d,e=source.Y
X,x,y,H=s.symbols('X x y H')
delta=r-tau


def eq(left,right=0):
    assert s.cancel(left-right)==0,(left,right)


def polynomials():
    F=tau*X**2+tau*(u+w)*X+r
    B=tau*X**2+tau*(u-w)*X-r
    J=m*tau*(r*X*(X+u)+tau*w*X+r)-delta*X*(tau**2*(X+u)**2+n)
    R=s.expand((X-r**3)*J+delta*B*F)
    K=r*tau*(r*X+r*u-tau*w)*B+2*(X*r**3*tau-X*tau*w+r**3*tau*u-r)
    return F,B,J,R,K


def schur(T,rows,columns):
    other=[i for i in range(4) if i not in rows]
    P=T.extract(rows,columns);det=s.factor(P.det())
    E=T.extract(other,range(T.cols))*det-T.extract(other,columns)*P.adjugate()*T.extract(rows,range(T.cols))
    return det,E


def has_unit_entry(E):
    return any(source.unit_on_chart(s.factor(v)) for v in E if v)


def verify_boundary(T,F,B,J,R):
    det,E=schur(T.subs({e:0,d:1}),[0,2],[1,3])
    eq(det,-r**2*tau**2*delta)
    eq(E[0,10],-r**4*tau**4*delta*b)
    eq(E[1,11],-r*tau**4*delta*a*(c-u))
    branch={a:0,b:0,c:u+X}
    E15=s.factor(E[1,15].subs(branch,simultaneous=True))
    E14=s.factor(E[1,14].subs(branch,simultaneous=True))
    eq(E15,r**3*tau**4*delta*J)
    eq(E14-tau*(X+u)*E15,r**3*tau**5*delta**2*B*F)
    eq(R,(X-r**3)*J+delta*B*F)
    eq(J.subs(X,0),m*tau*r)
    # The other d=1 branch gives X=infinity, including every leading drop.
    branch={b:0,c:u}
    eq(E[1,15].subs(branch),r**4*tau**5*delta*(a*tau*delta+m))
    eq(E[1,0].subs(branch),r**2*tau**3*(a*delta*(r**2*tau+1)+m*r**2-r**2*delta))
    eq(E[1,0].subs({**branch,a:-m/(tau*delta)}),-r**2*tau**2*(m+r**2*tau*delta))
    # d=0,c=1 gives X=0; no parameter divided out here.
    det,C=schur(T.subs({e:0,d:0,c:1}),[0,3],[0,3])
    eq(det,r**2*tau**3)
    eq(C[0,1],r**2*tau**4*delta*(a+tau*b))
    eq(C[1,10],r**4*tau**5*(a*r-1))
    Qg={a:1/r,b:-1/(r*tau)}
    Cg=C.subs(Qg,simultaneous=True).applyfunc(s.factor)
    target=m*r**2*tau+delta
    ratios=[s.cancel(v/target) for v in Cg if v]
    assert ratios and any(source.unit_on_chart(v) for v in ratios)
    assert all(s.cancel(v.subs(m,-delta/(r**2*tau)))==0 for v in Cg)
    # d=c=0,b=1, a!=-tau has just the two fixed points.
    det,D=schur(T.subs({e:0,d:0,c:0,b:1}),[1,3],[1,2])
    eq(det,tau**3*(a+tau)*delta**2)
    eq(D[1,6],-a*tau**7*(a+tau)*delta**3*(a-delta)**2)
    for av in (0,delta):
        assert D.subs(a,av).applyfunc(s.cancel).is_zero_matrix
    det,Q0=schur(T.subs({e:0,d:0,c:0,b:1,a:-tau}),[1,3],[0,2])
    eq(det,r**2*tau**4*delta)
    assert has_unit_entry(Q0)
    det,Pa=schur(T.subs({e:0,d:0,c:0,b:0,a:1}),[1,2],[0,2])
    eq(det,r**2*tau**3*delta)
    assert has_unit_entry(Pa)
    return dict(fixed_points=['[0:1:0:0:0]','[r-tau:1:0:0:0]'],
       finite_nonzero_root_boundary='[0:0:u+X:1:0], J(X)=F(X)B(X)=0',
       zero_root_boundary='[1/r:-1/(r*tau):1:0:0]',
       infinity_root_boundary='[r**2:0:u:1:0]',all_projective_charts_checked=True)


def verify_affine(T,F,B,J,R,K):
    T=T.subs(e,1)
    E=s.Matrix(2,T.cols,lambda k,j:m*tau*r**2*T[k+2,j]
        +T[k+2,2]*(r**2*T[0,j]+(r**2*tau+1)*T[1,j])
        -m*tau*T[k+2,3]*T[1,j])
    ab={b:-m*y/(tau*delta),a:m*(x+tau*y)/(tau*delta)-n/tau**2}
    eq(E[1,19].subs(ab,simultaneous=True),m**2*r**2*tau*(tau*(x-r*u)*(y-w)-r**2))
    xy={x:r*(u+X),y:w+r/(tau*X)}
    cs=(u+X)*d+r*X*(u+X)-tau*w*X-r-w/(r*tau)-1/(tau**2*X)
    A=s.factor(E[0,19].subs(ab,simultaneous=True).subs(xy,simultaneous=True))
    eq(s.diff(A,c),-m**2*r**3*tau**2)
    eq(A.subs(c,cs))
    Rentry=E[1,18].subs(ab,simultaneous=True).subs(xy,simultaneous=True)
    eq(Rentry,m**2*r**2*R/(X**2*delta))
    eq(s.diff(R,n),delta*X*(r**3-X))
    ns=s.cancel(-R.subs(n,0)/s.diff(R,n))
    G=r*tau*B*d+K
    Gentry=E[1,11].subs(ab,simultaneous=True).subs(xy,simultaneous=True).subs(c,cs).subs(n,ns)
    eq(Gentry,m*r**3*F*G/(X*(r**3-X)))
    eq(K.subs(u,w+r/(tau*X)-X),2*(r**3-X)*(X*tau*w+r)/X)
    eq(F.subs(u,w+r/(tau*X)-X),2*(X*tau*w+r))
    qroot=tau**2*(u+X)**2-m*tau*(u+X)+n
    eq(J.subs(w,-u-X-r/(tau*X)),-delta*X*qroot)
    eq(R.subs(X,r**3),delta*B.subs(X,r**3)*F.subs(X,r**3))
    # X=r^3: two signs cover F=0 or B=0, including their intersection.
    for sign in (1,-1):
        sub={u:H-r**3,w:sign*H-1/(r**2*tau),
             b:-sign*m*H/(tau*delta),a:m*H*(r+sign*tau)/(tau*delta)-n/tau**2,
             c:H*(d+r**4-sign*tau*r**3-sign/(r*tau))}
        Z=s.factor(E[1,11].subs(sub,simultaneous=True))
        coeff=s.factor(s.diff(Z,d))
        if sign==1:
            n0=H*tau*(-H*r*tau+H*tau**2+m*r+m*tau)/delta
            eq(coeff,-m*r**4*tau*(n-n0))
            eq(Z.subs({n:n0,d:0},simultaneous=True),4*H**2*m*r**3*tau**2)
            eq(J.subs({X:r**3,u:H-r**3,w:H-1/(r**2*tau)},simultaneous=True),-delta*r**3*(n-n0))
        else:
            Q=n-H*m*tau+H**2*tau**2
            eq(coeff,-m*r**4*tau*Q)
            eq(Z.subs(n,H*m*tau-H**2*tau**2))
    return cs,dict(root_cubic=str(R),root_cubic_degree=int(s.degree(R,X)),
       line_condition='F(X)=0 and q(tau*(u+X))=0',
       each_other_projective_root_contributes_at_most_one_point=True,
       nonzero_R_cover=['at most five points','one line and at most four points',
                       'two lines and at most three points'])


def verify_zero_cubic(F,B,J,R,K,cs):
    eq(s.Poly(R,X).coeff_monomial(X**3),r*tau*(m+r**2*tau*delta))
    eq(R.subs(X,0),-r**2*(m*r**2*tau+delta))
    results=[]
    ds=-K/(r*tau*B)
    coords=[m*(r*(u+X)+tau*w+r/X)/(tau*delta)-n/tau**2,
            -m*(w+r/(tau*X))/(tau*delta),cs.subs(d,ds),ds,s.Integer(1)]
    for sigma in (1,-1):
        basic={tau:sigma/r**2,m:-sigma*(r-sigma/r**2)}
        rb=s.Poly(s.factor(R.subs(basic,simultaneous=True)),X)
        n0=(r**6+r**3*u-w**2-sigma*w)/r**4
        eq(rb.coeff_monomial(X**2).subs(n,n0))
        remaining=s.factor(rb.coeff_monomial(X).subs(n,n0))
        expected=(r**3-sigma)*((u+r**3)**2-(w+sigma)**2)/r**3
        eq(remaining,expected)
        for epsilon in (1,-1):
            sub={**basic,u:epsilon*(w+sigma)-r**3,
                 n:(w+sigma)*(epsilon*r**3-w)/r**4}
            eq(R.subs(sub,simultaneous=True))
            gs=[s.factor(z.subs(sub,simultaneous=True)) for z in coords]
            denominator=(X*r**2*(X+sigma) if epsilon==1 else
                X*r**2*(X**2-(r**3+2*w+sigma)*X-sigma*r**3))
            polys=[s.Poly(s.cancel(g*denominator),X,domain=s.QQ.poly_ring(r,w)) for g in gs]
            bound=3 if epsilon==1 else 4
            assert all(p.degree()<=bound for p in polys)
            p0=s.Matrix([p.coeff_monomial(1) for p in polys])
            pinf=s.Matrix([p.coeff_monomial(X**bound) for p in polys])
            q0=s.Matrix([1/r,-r/sigma,1,0,0])
            qinf=s.Matrix([r**2,0,epsilon*(w+sigma)-r**3,1,0])
            assert source.unit_on_chart(p0[2],(r,))
            assert source.unit_on_chart(pinf[3],(r,))
            assert (p0-p0[2]*q0).applyfunc(s.cancel).is_zero_matrix
            assert (pinf-pinf[3]*qinf).applyfunc(s.cancel).is_zero_matrix
            if epsilon==-1:
                eq(F.subs(sub,simultaneous=True),sigma*(X-sigma)*(X-r**3)/r**2)
                q=tau**2*(u+X)**2-m*tau*(u+X)+n
                eq(q.subs({**sub,X:r**3},simultaneous=True),2*(w+sigma)*(sigma-r**3)/r**4)
            # A uniformly nonzero ORIGINAL quadric, not just generic I2.
            data=source.model()
            data['inputs']=[s.factor(g.subs(sub,simultaneous=True)) for g in data['inputs']]
            data['parameters']=(r,w);data['unit_factors']=(r,r**3-sigma)
            operator,powers,den,_=source.relation_operator(data,2,with_kernel=False)
            certificate={}
            frame=polynomial_kernel_flint(operator,(r,w),certificate=certificate)
            assert frame.shape==(1,15)
            bc=powers.index((1,2))
            assert frame[0,bc]==sigma
            W=w+sigma
            quadric=(a*r**2*(c-(epsilon*W-r**3)*d)
                +a*e*r**3*(2*sigma*r**3+sigma*W+1)
                +b*(sigma*c-sigma*epsilon*W*d+W*(2*r-sigma*epsilon*r**4)*e)
                +e*(-r**2*w*W*c+r**2*W**2*(epsilon*w-r**3)*d
                     +sigma*r**3*W**2*(epsilon*r**3-w)*e))
            actual=sum(frame[0,j]*s.prod(source.Y[i] for i in indices)
                       for j,indices in enumerate(powers))
            eq(actual,quadric)
            results.append(dict(sigma=sigma,epsilon=epsilon,
                rational_curve_parameter_degree_bound=bound,
                endpoints_included=True,uniform_quadric_coefficient_bc=sigma,
                quadric_original_identity_checked=True,
                mark_bound=19,
                epsilon_minus_overlap='w=-sigma is already in epsilon=+1 chart'))
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    data,result=frames.construct_frames()
    T=s.Matrix.hstack(result[1]['N'],result[2]['N'])
    F,B,J,R,K=polynomials()
    boundary=verify_boundary(T,F,B,J,R)
    print('PASS node m!=0: all projective boundary charts.',flush=True)
    cs,affine=verify_affine(T,F,B,J,R,K)
    print('PASS node m!=0: cubic root cover; line/point fibres including X=r^3.',flush=True)
    zero=verify_zero_cubic(F,B,J,R,K,cs)
    print('PASS R identically zero: four charts, uniform original quadrics, rational-curve covers <=19 marks.',flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            scope='finite node g12=1, detG=r/tau, r*tau*(r-tau)*m!=0',
            boundary=boundary,affine=affine,zero_cubic=zero,
            claim='support containment; no full Schur ideal equality asserted'),
            ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
