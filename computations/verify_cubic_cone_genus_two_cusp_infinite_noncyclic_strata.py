#!/usr/bin/env python3
"""All-parameter cusp noncyclic support from the complete original R2 frame.

2026-12-03 / v1. One arbitrary finite root h and one infinity, r=g12=1,
tau*(tau-1)!=0. No h,u,v boundary is discarded. The original degree-two
frame is reconstructed from 36 prescribed pivots by the shared verifier.
After a unit coordinate change, the entire e=1 Schur ideal is exactly
(delta(x), b-x*d, F, G). All ideal membership is over QQ in ALL variables,
not over a parameter function field, and all projective boundary charts
are checked. No pickle, numerical specialization, or reducedness is used.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_nontriangular_infinite_source as m
from verify_cubic_cone_genus_two_nontriangular_infinite_quadratic_frames import construct_frame


def eq(left,right=0):
    assert s.cancel(left-right)==0,s.factor(left-right)


def schur(T,rows,cols):
    other=[i for i in range(4) if i not in rows]
    pivot=T.extract(rows,cols)
    reduced=T.extract(other,range(T.cols))-T.extract(other,cols)*pivot.inv()*T.extract(rows,range(T.cols))
    return pivot,reduced


def verify():
    frame=construct_frame('cusp');data=frame['data'];N=frame['N'];L=m.linear_relations('cusp')
    m.original_identities(data,L,1)
    T=L.row_join(N);a,b,c,d,e=m.VARIABLES;tau,u,v,h=m.tau,m.u,m.v,m.h
    x,k=s.symbols('x k')
    pivot,E=schur(T.subs(e,1),[0,1],[2,3]);eq(pivot.det(),-tau**5)
    change={h:tau**3*k/(tau-1),c:x/tau+k}
    delta=x*x-2*u*x-v+k
    eq(E[0,26].subs(change,simultaneous=True),tau**4*delta)
    eq(E[1,26].subs(change,simultaneous=True),-tau**5*(b-x*d))
    restricted={**change,b:x*d,v:x*x-2*u*x+k}
    R=E.applyfunc(lambda z:s.factor(z.subs(restricted,simultaneous=True)))
    F=tau*(x-u+3)*a+2*k*tau*x+tau*(x-u+1)*x*x+2*x*x
    G=tau**3*d*(a+x*x)-tau**2*a-(tau*k+x)**2
    eq(R[0,23],tau**3*F);eq(R[1,23],tau**2*G)
    # Every displayed symbol is a polynomial variable over QQ, so no base
    # parameter becomes an invertible coefficient during this reduction.
    gb=s.groebner([F,G],a,d,k,u,x,tau,order='grevlex',domain=s.QQ)
    checked=0
    for z in R:
        numerator,denominator=s.fraction(s.factor(z))
        assert m.unit_on_chart(denominator,'cusp')
        assert gb.reduce(s.expand(numerator))[1]==0
        checked+=1
    A,Y,X=s.symbols('A Y X')
    fibre_change={a:A-x*x,d:(Y+1)/tau,k:((tau-1)*x-X)/tau}
    S=x-u+3
    eq(F.subs(fibre_change,simultaneous=True),tau*S*A-2*x*X)
    eq(G.subs(fibre_change,simultaneous=True),tau**2*A*Y+X*(2*tau*x-X))
    X0=(tau-1)*x-tau*k
    point_a=2*x*X0/(tau*S)-x*x
    point_d=1/tau+S*(X0-2*tau*x)/(2*tau**2*x)
    eq(F.subs({a:point_a,d:point_d},simultaneous=True))
    eq(G.subs({a:point_a,d:point_d},simultaneous=True))
    # e=0,c=1: exactly Q, with no parameter restriction.
    pivot_c,Ec=schur(T.subs({e:0,c:1}),[1,3],[1,3]);eq(pivot_c.det(),tau**8)
    eq(Ec[0,9],tau**8*(tau*d+1))
    eq(Ec[0,6],tau**5*(b*tau**2+tau*u+tau+1))
    bd={b:-(tau*u+tau+1)/tau**2,d:-1/tau}
    eq(Ec[1,9].subs(bd,simultaneous=True),a*tau**7*(tau-1)**2)
    for z in Ec:eq(z.subs(bd,simultaneous=True).subs(a,0))
    # e=c=0,d=1: exactly a=0, delta(b)=0, b*((tau-1)b-tau*k)=0.
    pivot_d,Ed=schur(T.subs({e:0,c:0,d:1}),[0,2],[2,10]);eq(pivot_d.det(),tau**12)
    eq(Ed[0,0],a*tau**6)
    db=b*b-2*u*b-v+k
    eq(Ed[1,1].subs(a,0).subs(h,tau**3*k/(tau-1)),tau**6*db)
    Rd=Ed.subs(a,0).subs({h:tau**3*k/(tau-1),v:b*b-2*u*b+k},simultaneous=True)
    xb=(tau-1)*b-tau*k
    eq(Rd[1,0],-2*b*tau**6*xb)
    bd_gb=s.groebner([b*xb],b,k,u,tau,domain=s.QQ)
    for z in Rd:
        numerator,denominator=s.fraction(s.factor(z))
        assert m.unit_on_chart(denominator,'cusp')
        assert bd_gb.reduce(s.expand(numerator))[1]==0
    # No point on e=c=d=0,b=1; the last point Pa has rank one.
    eq(L.subs({e:0,c:0,d:0,b:1}).extract([0,2,3],[0,1,2]).det(),tau**17)
    pa={a:1,b:0,c:0,d:0,e:0};direction=s.Matrix([0,1,-3,2])
    for matrix in [L,N]:
        M=matrix.subs(pa)
        assert (M-direction*M[1,:]).applyfunc(s.cancel).is_zero_matrix
    eq(L[1,0].subs(pa),tau**6)
    # Positive-dimensional cases: the line hypersurface and conic locus.
    H=s.symbols('H');theta=1-1/tau
    kh=theta*H;vh=H*H-2*u*H+kh
    eq(delta.subs({k:kh,v:vh},simultaneous=True),(x-H)*(x-(2*u-H)))
    eq(F.subs({k:kh,x:H},simultaneous=True),tau*(H-u+3)*(a+H*H))
    eq(G.subs({k:kh,x:H},simultaneous=True),tau**2*(a+H*H)*(tau*d-1))
    eq(delta.subs({u:3,v:k},simultaneous=True),x*(x-6))
    eq(F.subs({u:3,x:0},simultaneous=True),0)
    eq(G.subs(x,0),tau**2*(a*(tau*d-1)-k*k))
    # The x=2u-H root is absent when u=H-3 unless H=6, where
    # the conic locus is met and is retained as an unexcluded case.
    eq(X0.subs({k:kh,x:2*u-H},simultaneous=True),2*(tau-1)*(u-H))
    eq(S.subs(x,2*u-H),u-H+3)
    return dict(date='2026-12-03',version=1,status='PASS',
       scope='cusp r=g12=1, finite h plus infinity, tau*(tau-1)!=0; all h,u,v',
       original_quadratic_kernel_dimension_everywhere=24,
       original_maximal_minor='-2*tau^307*(tau-1)^8',
       schur_entries_in_polynomial_F_G_ideal=checked,
       parameter_function_field_used_for_support=False,
       h_u_v_nonzero_assumptions=False,scheme_reducedness_assumed=False,
       coordinates=dict(H='h/tau^2',k='h*(tau-1)/tau^3',x='tau*(c-k)'),
       delta='x^2-2*u*x-v+k',e1_ideal='(delta, b-x*d, F, G)',F=str(F),G=str(G),
       e0_c1='Q=[0:-(tau*u+tau+1)/tau^2:1:-1/tau:0]',
       e0_c0_d1='a=0, delta(b)=0, b*((tau-1)*b-tau*k)=0',
       positive_dimensional_parameter_locus=['Delta=v-H^2+2*u*H-k=0','u=3 and v=k'],
       complement_support_bound=4,
       additional_line_strata_with_marked_bound_5=['Delta=0,u=H','Delta=0,u=H-3,H!=6'],
       all_centre_exclusion_uses='universal smooth quartic relation and finite-window sparse quadratic lemma',
       unexcluded='remaining line hypersurface and conic locus; no full classification claim')


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: full-parameter cusp D2 Schur ideal and all projective boundary charts;',
          'explicit finite-support complement and two moving closed-family exclusions.',flush=True)


if __name__=='__main__':main()
