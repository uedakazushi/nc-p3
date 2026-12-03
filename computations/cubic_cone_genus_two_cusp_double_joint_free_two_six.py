#!/usr/bin/env python3
"""Full six-input free n0=2 boundary after a kernel-preserving shear.

2026-12-03 / v1.  g=0 is achieved over b(b-1)(b+1)!=0 without
inverting b^2+1.  nu=ell/b is retained, including b^2+1=0.
Both residual factors and rho=0 are present.  No exclusion is asserted.
"""
from __future__ import annotations

import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_free_two_residual as parent

common=parent.common
t,U,V=parent.t,parent.U,parent.V
b,rho,c=parent.b,parent.rho,parent.c
nu=sp.symbols('nu')
Y=sp.symbols('A B C D E F')
zero=common.zero


def coefficients(f):
    polynomial=sp.Poly(sp.expand(f),U,V,t)
    return sp.Matrix([polynomial.coeff_monomial(m) for m in
        [U**2,t*U**2]+[t**i*U*V for i in range(4)]
        +[t**i*V**2 for i in range(6)]])


def verify_normalization():
    data=parent.parent.model()
    g,ell,r,h=parent.g,parent.ell,parent.r,parent.h
    alpha,beta=sp.symbols('alpha beta')
    change=U+(alpha*t+beta*t*t)*V
    gp=g-(1+b)*alpha
    ep=ell+(1+b*b)*(alpha*rho-beta)-2*b*alpha*g+b*(1+b)*alpha*alpha
    old=[sp.cancel(f.subs({h:0,r:-rho},simultaneous=True).subs(U,change))
         for f in data['inputs']]
    frame=sp.Matrix.hstack(*map(coefficients,old))
    target={h:0,r:-rho,g:gp,ell:ep}
    zero(data['constraints'].subs(target,simultaneous=True)*frame)
    det=sp.factor((data['free_matrix']*frame).det())
    zero(det-1)
    choice={alpha:g/(1+b),beta:rho*g/(1+b)}
    zero(gp.subs(choice))
    zero(ep.subs(choice)-(ell-b*g*g/(1+b)))
    k=sp.Matrix([t*U,V,t*t*V,t**3*V])
    K=sp.eye(4);K[0,2]=alpha;K[0,3]=beta
    zero(k.subs(U,change)-K*k);zero(K.det()-1)
    return dict(shear_free_coefficient_determinant=str(det),
        g_new=str(gp),ell_new=str(ep),g_normalization_only_inverts_b_plus_one=True,
        retained_normalized_ell=str(ell-b*g*g/(1+b)),
        exceptional_values='b^2+1=0 retained',kernel_change_determinant=1,
        residual_translation='c_new=c_old+alpha*rho+beta')


def model(chart='linear',verify=True):
    if chart not in ('linear','square'):raise ValueError(chart)
    q=(U-V)*(U-b*V)
    if chart=='linear':
        inputs=[(1-rho*t)*q+nu*t*t*U*V+c*nu*rho*t**5*V**2,
            t*U*V+c*rho*rho*t**5*V**2,
            (1+b)*t*t*U*V-b*t*t*V**2+(b*rho**3+c*(1+b)*rho)*t**5*V**2,
            t**3*U*V+c*t**5*V**2,
            t**3*(1-rho*rho*t*t)*V**2,t**4*(1-rho*t)*V**2]
        parameters=(b,nu,rho,c)
    else:
        inputs=[(1-rho*t)*(q+nu*t*t*U*V),
            t*(1-rho*rho*t*t)*U*V,
            (1+b)*t*t*(1-rho*t)*U*V-b*t*t*V**2,
            t**3*V**2,t**4*V**2,t**5*V**2]
        parameters=(b,nu,rho)
    inputs=list(map(sp.expand,inputs))
    raw=parent.model(chart,'rank_drop',verify=verify)
    sub={parent.g:0,parent.ell:b*nu}
    conditions=raw['constraints'].subs(sub,simultaneous=True)
    frame=sp.Matrix.hstack(*map(coefficients,inputs))
    if verify:
        zero(conditions*frame)
        free=(raw['free_matrix']*frame).applyfunc(sp.cancel)
        zero(free.det()+b)
        zero(frame-raw['coefficient_frame'].subs(sub,simultaneous=True)*free)
    return dict(chart=chart,inputs=inputs,parameters=parameters,variables=Y,
        source_variables=(t,U,V),old_kernel=[t*U,V,t*t*V,t**3*V],
        unit_factors=(b,b-1,b+1),raw_variables=raw['raw_variables'],
        frame=frame,constraints=conditions,free_change_determinant=-b)


relation_operator=parent.relation_operator
