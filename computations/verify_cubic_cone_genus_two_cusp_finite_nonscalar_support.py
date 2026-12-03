#!/usr/bin/env python3
"""Cusp finite nonsymmetric roots: the complete cubic-root support cover.

2026-12-03 / v1. Rebuilds all original R1/R2 frames. For m!=0 and
eta=m-tau*(tau-1)!=0, selected original Schur equations force a smooth
parabola and a genuine cubic. Each root contributes at most one point,
except common roots of the residual and joint quadratics, which contribute
at most one line. Every projective boundary is attached to the same root.
The conclusion is a SUPPORT CONTAINMENT; equality of the full affine
Schur ideal is not assumed. No generic parameter factor is divided out.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from verify_cubic_cone_genus_two_cusp_finite_nonscalar_frames import construct_frames
from verify_cubic_cone_genus_two_cusp_finite_nonscalar_boundary import verify_boundary


def verify_affine(data,results):
    tau,u,v,m,n=source.tau,source.u,source.v,source.m,source.n
    a,b,c,d,e=data['variables'];x,y=s.symbols('x y')
    theta=1-1/tau;w=theta-u;delta=u-w
    M=m/tau**2;N=n/tau**4
    Q=x**2-M*x+N;J=x**2-delta*x-v;Y=J-x
    H=theta*Q+M*J
    R=(x-u+3)*H-2*theta*x*J
    def eq(left,right=0):assert s.cancel(left-right)==0,(left,right)
    T=results[1]['N'].row_join(results[2]['N']).subs(e,1)
    p=T[:,3];q=T[:,2]-tau*T[:,1]
    expected=s.Matrix([m*tau**2,0,(tau-1)*(a*tau**4-b*tau**5-n),b*tau**4*(tau-1)])
    assert (q-expected).applyfunc(s.cancel).is_zero_matrix
    eq(p[1],-tau)
    E=s.Matrix(2,28,lambda i,j:
          m*tau**2*(tau*T[i+2,j]+T[1,j]*p[i+2])
          -(tau*T[0,j]+T[1,j]*p[0])*q[i+2])
    ab={a:N+m*(x+tau*y)/(tau**2*(tau-1)),b:m*y/(tau**2*(tau-1))}
    selected=E[:,[1,21,24]].subs(ab,simultaneous=True)
    c_entry=selected[0,1]
    eq(s.diff(c_entry,c),-m*tau**5)
    cs=s.cancel(c_entry.subs(c,0)/(m*tau**5))
    eq(c_entry.subs(c,cs))
    f1=s.cancel(selected[0,0].subs(c,cs))
    f24=s.cancel(selected[0,2].subs(c,cs))
    eq(f24-(u-1-1/tau)*f1,-m**2*tau**4*(J-x-y))
    eq(f1.subs(y,Y),m**2*tau**7*R/(tau-1))
    canonical_c=x*d+(x+w-2)*Y/tau
    eq(cs.subs(y,Y),canonical_c+R/(theta*tau))
    G=(tau*d+J-x-1)*H-theta*J*(J-2*x)
    original_g=E[1,21].subs(ab,simultaneous=True).subs(y,Y).subs(c,canonical_c)
    eq((tau-1)*original_g/(m*tau**5),G)
    eq(s.diff(G,d),tau*H)
    eq(s.Poly(s.expand(R),x).coeff_monomial(x**3),M-theta)
    eq(R.subs(x,0),(3-u)*(theta*N-M*v))
    # When H=R=0, xJ=0. The only non-common-root possibility is
    # x=0,v!=0,N=Mv/theta, and then the affine chart is empty.
    eq(R-(x-u+3)*H,-2*theta*x*J)
    n0=m*tau**3*v/(tau-1)
    eq(H.subs({x:0,n:n0},simultaneous=True))
    eq(G.subs({x:0,n:n0},simultaneous=True),-theta*v**2)
    # Every finite boundary residual point is attached to the same root.
    boundary_E=tau**3*(m+tau*(tau-1))*x**2-2*m*tau**3*u*x-m*tau**3*v+n*(tau-1)
    eq(boundary_E,tau**5*H)
    # Explicit common-root line and parameter resultant, with zero roots
    # and repeated roots retained. The line formula is a support cover.
    normal_a=N+M*(x+tau*Y)/(tau-1)
    normal_b=M*Y/(tau-1)
    common={n:tau**4*x*(M-x),v:x**2-delta*x}
    eq(Q.subs(common,simultaneous=True));eq(J.subs(common,simultaneous=True))
    eq(normal_a.subs(common,simultaneous=True),-x**2)
    eq(normal_b.subs(common,simultaneous=True),-M*x/(tau-1))
    eq(canonical_c.subs(common,simultaneous=True),x*d+x*(2-w-x)/tau)
    Sigma=(N+v)**2+(delta-M)*(N*delta+M*v)
    eq(s.resultant(Q,J,x),Sigma)
    return dict(scope='finite cusp g12=1, tau*(tau-1)*m*(m-tau*(tau-1))!=0',
       original_complete_relation_columns=28,
       normalized_parameters=dict(theta='1-1/tau',M='m/tau^2',N='n/tau^4',delta='u-w'),
       unit_pivots=['-tau','m*tau^2','-m*tau^5'],
       parabola='y=J(x)-x',
       cubic='R=(x-u+3)*(theta*Q+M*J)-2*theta*x*J',
       cubic_leading_coefficient='M-theta=(m-tau*(tau-1))/tau^2',
       remaining_condition='(tau*d+J-x-1)*(theta*Q+M*J)-theta*J*(J-2*x)=0',
       common_root_line='a=-x^2,b=-M*x/(tau-1),c=x*d+x*(2-w-x)/tau',
       common_root_resultant=str(s.factor(Sigma)),
       exceptional_zero_root='H(0)=0,v!=0: affine empty, unique boundary point [0:0:0:1:0]',
       each_other_root_contributes_at_most_one_point=True,
       root_infinity_absent=True,
       full_support_covers=['at most five points','one line and at most four points','two lines and at most three points'],
       full_schur_ideal_equality_asserted=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    data,results=construct_frames()
    boundary=verify_boundary(data,results)
    print('PASS cusp finite nonsymmetric: all projective boundary charts.',flush=True)
    affine=verify_affine(data,results)
    print('PASS eta!=0: unit Schur parabola, genuine cubic, one point or line per root.',flush=True)
    if args.json:args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
        boundary=boundary,affine=affine),ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
