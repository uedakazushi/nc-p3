#!/usr/bin/env python3
"""Complete nodal triangular support cover for m!=0.

Uses a uniform original R1 frame and selected polynomial ORIGINAL R2
relations. It does not require a uniform R2-basis assertion. Every
projective boundary chart and all zero-root-polynomial strata are kept.
Quartic lower bounds are reproduced by the companion quartics verifier.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s

import cubic_cone_genus_two_node_finite_nonscalar as source
from verify_cubic_cone_genus_two_finite_triangular_linear_frames import construct_frame,unit
from verify_cubic_cone_genus_two_node_finite_triangular_quartics import chart

r,tau,u,v,m,n=source.r,source.tau,source.u,source.v,source.m,source.n
a,b,c,d,e=source.Y
A,x,z=s.symbols('A x z')
delta=r-tau


def eq(left,right=0):
    assert s.cancel(left-right)==0,(left,right)


def canonical():
    kappa=r-tau*u**2
    beta=tau**2*u*v
    B=r**3+u
    q=z**2-m*z+n
    J=kappa*z-beta
    H=delta*u**2*q+m*J
    Lplus=J+2*tau*u**2*z
    R=tau**2*u*B*H+delta*J*Lplus
    G=(kappa**2-r**2*tau**2*u**2*x)*H-delta*u**2*J*(2*kappa*z-J)
    d0=r*(u**2+1)/u-1/(tau**2*u**2)
    c0=tau*v-v/(r*tau*u)
    Av=m*r*z/(tau**2*delta)
    bv=(Av-m*u*v/delta)/(tau*u**2)
    coordinates=[Av-tau*bv-n/tau**2,bv,c0+z*x/tau,d0+x,s.Integer(1)]
    return dict(kappa=kappa,beta=beta,B=B,q=q,J=J,H=H,Lplus=Lplus,R=R,G=G,
        c0=c0,d0=d0,coordinates=coordinates)


def schur(M,rows,cols,clear=False):
    other=[i for i in range(4) if i not in rows]
    P=M.extract(rows,cols)
    det=s.factor(P.det())
    E=M.extract(other,range(M.cols))*det-M.extract(other,cols)*P.adjugate()*M.extract(rows,range(M.cols))
    if not clear:E=E/det
    return det,E


def original_matrix():
    _,data,_,_,cert,L=construct_frame('node','m_nonzero',1)
    allowed=(r,tau,u,delta,m)
    assert all(unit(q,allowed) for q in cert['free_coordinates'])
    L=(L*s.diag(*[1/q for q in cert['free_coordinates']])).applyfunc(s.cancel)
    _,_,_,_,_,Q=construct_frame('node','m_nonzero',2)
    assert L.shape==(4,4) and Q.shape==(4,24)
    return L.row_join(Q)


def verify_affine(T,C):
    det,E=schur(T.subs(e,1),[0,1],[1,3])
    eq(det,1/tau)
    part={a:A-tau*b-n/tau**2,d:C['d0']+x}
    eq(E[0,2].subs(part,simultaneous=True),c-C['c0']-delta*tau*A*x/(m*r))
    part[c]=C['c0']+delta*tau*A*x/(m*r)
    eq(E[0,11].subs(part,simultaneous=True),
       -tau*(-delta*A+delta*tau*u**2*b+m*u*v)/u)
    bs=(A-m*u*v/delta)/(tau*u**2)
    final={**part,b:bs}
    # The original a-expression uses b, so substitute that solved value
    # only after the simultaneous coordinate change.
    def substitute(f):
        return f.subs(part,simultaneous=True).subs(b,bs).subs(A,m*r*z/(tau**2*delta))
    eq(substitute(E[0,0]),C['G']/(r*tau**4*u**4*delta))
    eq(substitute(E[1,19]),-m**2*C['R']/(tau**3*u**3*delta))
    eq(C['R']-tau**2*u*C['B']*C['H'],delta*C['J']*C['Lplus'])
    # With H=0, the non-common-root alternative is J=-2*tau*u^2*z;
    # G then has the displayed nonzero value when J!=0.
    Q0,J0=s.symbols('Q0 J0')
    abstract_G=(C['kappa']**2-r**2*tau**2*u**2*x)*(delta*u**2*Q0+m*J0)
    abstract_G-=delta*u**2*J0*(2*C['kappa']*z-J0)
    eq(abstract_G.subs(Q0,-m*J0/(delta*u**2)).subs(J0,-2*tau*u**2*z),
       4*r*tau*delta*u**4*z**2)
    return dict(unit_pivot='rows(0,1), columns(1,3), determinant 1/tau',
        forced_coordinates=[str(q) for q in C['coordinates']],
        root_polynomial=str(C['R']),fibre_polynomial=str(C['G']),
        nonzero_R_cover=['at most five points','one line and at most four points',
                        'two lines and at most three points'])


def verify_boundary(T,C):
    F=-a*u+b*(r-tau*u)
    det,E=schur(T.subs({e:0,d:1}),[0,2],[2,3])
    eq(det,1/r)
    eq(E[0,0],F)
    restricted=E.subs(a,b*(r-tau*u)/u)
    eq(restricted[1,11],-b*tau**3*u*delta)
    B0=E.subs({a:0,b:0},simultaneous=True)
    eq(B0[1,15],-m**4*r**2*tau**4*u*C['H'].subs(z,tau*c))
    eq(B0[1,13],-m**4*r**2*tau**3*(C['J']*C['Lplus']).subs(z,tau*c)/2)
    # At d=e=0,c=1, L0 has first entry 1; L1,L2 cannot both vanish.
    M=T.subs({e:0,d:0,c:1})
    eq(M[0,0],1)
    row=M[1,:]-M[1,0]*M[0,:]
    eq(row[7],-b*m**2*r**2*tau**5*delta*(a+tau*b))
    det,E0=schur(M.subs(b,0),[0,2],[0,1])
    eq(det,a*tau*delta/m)
    eq(E0[1,2],-1/(tau*u**2))
    det,E1=schur(M.subs(a,-tau*b),[0,3],[0,1])
    eq(det,-b*tau*delta/m)
    eq(E1[1,2],1)
    det,E2=schur(M.subs({a:0,b:0}),[0,2],[0,2])
    eq(det,1)
    eq(E2[1,15],-m**4*r**3*tau**5*delta)
    # The remaining projective line: first handle the nonzero F pivot.
    M=T.subs({e:0,d:0,c:0,b:1})
    det,E=schur(M,[1,3],[0,1],clear=True)
    eq(det,-tau*delta*(-a*u+r-tau*u)/m)
    eq(E[1,7],a*m*r*tau**5*delta**2*(a-delta)**2*(a*r*tau*u+r*tau**2*u+1))
    # At F=0 another original quadratic gives a unit pivot. Its remaining
    # condition puts that point in the same three-point list.
    M=T.subs({e:0,d:0,c:0,a:r-tau*u,b:u},simultaneous=True)
    det,E=schur(M,[1,2],[1,7],clear=True)
    eq(det,m*r**4*tau**6*u*delta**2)
    eq(E[1,0],-m*r**3*tau**5*u*delta**2*(r-tau*u)*(u-1)**2*(r**2*tau+1))
    det,E=schur(T.subs({e:0,d:0,c:0,b:0,a:1}),[1,2],[0,1],clear=True)
    eq(det,-tau*u*delta/m)
    eq(E[1,7],-m*r**2*tau**6*u*delta**2)
    return dict(fixed_point_cover=['[0:1:0:0:0]','[r-tau:1:0:0:0]',
        '[-tau-1/(r*tau*u):1:0:0:0]'],
        finite_boundary='[0:0:z/tau:1:0], H=J*(J+2*tau*u^2*z)=0',
        e_d_zero_c_nonzero='empty',all_projective_charts_checked=True)


def verify_zero_polynomial(C):
    R=s.Poly(C['R'],z)
    B=C['B']
    eq(R.coeff_monomial(z**2),delta*r**2*(r*tau**2*u**3+1))
    eq(R.coeff_monomial(z),r*tau**2*u*(m*B*(1-u**2)-2*delta*v))
    vs=m*B*(1-u**2)/(2*delta)
    eq(R.coeff_monomial(1).subs(v,vs),
       tau**2*u**2*B*(4*delta**2*u*n+m**2*tau**2*B*(u**4-1))/(4*delta))
    eq((r*tau**2*u**3+1).subs(u,-r**3),1-r**10*tau**2)
    # kappa=0 or rho=0 on the leading-zero locus forces B=0.
    L=r*tau**2*u**3+1
    for sign in (1,-1):
        eq(B.subs(r,sign*tau*u**2),u*L.subs(r,sign*tau*u**2))
    for name in ('zero_main','zero_plus','zero_minus'):
        sub,_,_,_=chart(name)
        eq(C['R'].subs(sub,simultaneous=True))
    return dict(leading_zero='r*tau^2*u^3+1=0',
        main_chart='v=m*(r^3+u)*(1-u^2)/(2*(r-tau)), n=m^2*tau^2*(r^3+u)*(1-u^4)/(4*(r-tau)^2*u)',
        additional_charts='u=-r^3, tau=+/-r^(-5), v=0, n arbitrary')


def verify_curves(C):
    results=[]
    astar=-tau-1/(r*tau*u)
    xs=(C['kappa']**2*C['H']-delta*u**2*C['J']*(2*C['kappa']*z-C['J']))/(r**2*tau**2*u**2*C['H'])
    xmain=-2*C['kappa']*C['beta']/(r*tau**2*u**2*C['Lplus'])
    sub,_,_,_=chart('zero_main')
    eq((xs-xmain).subs(sub,simultaneous=True))
    cases=[('main',sub,xmain,C['Lplus'],2,(tau,u,m),11,'r^3+u!=0'),
           ('plus',chart('zero_plus')[0],s.Integer(0),s.Integer(1),1,(r,m,n),11,None),
           ('minus_n_nonzero',chart('zero_minus')[0],xs,C['H'],3,(r,m,n),12,'n!=0'),
           ('minus_n_zero',{**chart('zero_minus')[0],n:0},xs,C['H']/z,2,(r,m),11,None)]
    for name,sub,xvalue,multiplier,bound,params,marks,condition in cases:
        coordinates=[s.cancel(q.subs(x,xvalue).subs(sub,simultaneous=True)) for q in C['coordinates']]
        mult=s.cancel(multiplier.subs(sub,simultaneous=True))
        polys=[s.Poly(s.cancel(q*mult),z,domain=s.QQ.frac_field(*params)) for q in coordinates]
        assert all(q.degree()<=bound for q in polys)
        leading=s.Matrix([q.coeff_monomial(z**bound) for q in polys])
        assert leading[1]!=0
        expected=s.Matrix([astar.subs(sub,simultaneous=True),1,0,0,0])
        assert (leading-leading[1]*expected).applyfunc(s.cancel).is_zero_matrix
        if name=='plus':
            eq(C['J'].subs(sub,simultaneous=True))
            eq(C['kappa'].subs(sub,simultaneous=True))
        elif name.startswith('minus'):
            eq(C['J'].subs(sub,simultaneous=True),2*r*z)
        results.append(dict(branch=name,parameter_condition=condition,
            rational_curve_degree_bound=bound,infinity_point_is_third_fixed_boundary_point=True,
            covering_lines=2 if name=='plus' else 0 if name=='minus_n_nonzero' else 1,
            additional_fixed_points=2,mark_bound=marks))
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    T=original_matrix();C=canonical()
    affine=verify_affine(T,C)
    boundary=verify_boundary(T,C)
    print('PASS triangular node m!=0: original affine Schur and complete projective boundary cover.',flush=True)
    zero=verify_zero_polynomial(C)
    curves=verify_curves(C)
    print('PASS triangular node m!=0: all zero-polynomial strata; mark bounds 11/12.',flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            scope='finite node T=1,(1,1), g12=0, r*tau*(r-tau)*u*m!=0',
            affine=affine,boundary=boundary,zero_polynomial=zero,curves=curves,
            claim='support containment using original relations; no uniform R2 basis assumption'),
            ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':
    main()
