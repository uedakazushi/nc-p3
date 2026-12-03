#!/usr/bin/env python3
"""The exact H6 boundary of the n0=2 satellite model.

2026-12-03 / v1.  The verified fibre changes preserve the original kernel
space and normalize a=1,p=ell=0 on h=0,r=-rho.  Both residual factors
V(U+cV) and V^2 are retained, including rho=0 and c=0.  This constructs
allowed sections; it does not assert an actual window or its exclusion.
"""
from __future__ import annotations
from itertools import combinations_with_replacement
import sympy as sp
import verify_cubic_cone_genus_two_cusp_double_joint_satellite_two as parent

t,U,V=parent.t,parent.U,parent.V
rho=parent.rho
c=sp.symbols('c')
Y=sp.symbols('A B C D E F')


def zero(value):
    parent.zero(value)


def verify_normalization():
    data=parent.seven_model()
    a,p,r,h,ell=parent.a,parent.p,parent.r,parent.h,parent.ell
    # U_old=a U_new.  The normalized free functions are A'=a^2 A,
    # B'=B, E'=E.  This sends p to p/a and ell to ell/a.
    replacement={a:1,p:p/a,ell:ell/a,r:-rho,h:0}
    changed=[sp.cancel(f.subs({r:-rho,h:0}).subs(U,a*U)) for f in data['inputs']]
    targets=[sp.cancel(f.subs(replacement,simultaneous=True)) for f in data['inputs']]
    # Different higher free coefficients can mix under scaling; the
    # original five constraints and rank-seven coefficient frame suffice.
    C=data['constraints'].subs(replacement,simultaneous=True)
    zero(C*sp.Matrix.hstack(*map(parent.coefficients,changed)))
    free=data['free_rows']
    change=data['coefficient_change'].subs(a,1)
    det=sp.factor((change*sp.Matrix.hstack(*map(parent.coefficients,changed)))[free,:].det())
    zero(det-a**3)
    # Now a=1.  The allowed shear is U_old=U_new+alpha*t V+beta*t^2 V.
    alpha=-p/2
    beta=-ell/2-p*rho/2-p**2/4
    old=[sp.cancel(f.subs({a:1,r:-rho,h:0},simultaneous=True)
                   .subs(U,U+(alpha*t+beta*t*t)*V)) for f in data['inputs']]
    target={a:1,p:0,ell:0,r:-rho,h:0}
    zero(data['constraints'].subs(target,simultaneous=True)
         *sp.Matrix.hstack(*map(parent.coefficients,old)))
    det2=sp.factor((change*sp.Matrix.hstack(*map(parent.coefficients,old)))[free,:].det())
    zero(det2-1)
    # The old kernel span is changed by an invertible constant matrix.
    k=sp.Matrix([t*U,V,t*t*V,t**3*V])
    P=sp.eye(4);P[0,2]=alpha;P[0,3]=beta
    zero(k.subs(U,U+(alpha*t+beta*t*t)*V)-P*k)
    zero(P.det()-1)
    return dict(scaling_coefficient_minor=str(det),shear_coefficient_minor=str(det2),
                normalized_parameters='a=1,p=ell=h=0,r=-rho',
                kernel_shear_determinant=1,
                residual_factor_translation='c_new=c_old+alpha*rho+beta')


def model(chart='linear',verify=True):
    """Six sections, with no inverted parameter on either affine chart."""
    if chart not in ('linear','square'):raise ValueError(chart)
    A=(1-rho*t)*(U-V)**2
    if chart=='linear':
        inputs=[A,t*U*V+c*rho*rho*t**5*V**2,
            2*t*t*U*V-t*t*V**2+(rho**3+2*c*rho)*t**5*V**2,
            t**3*U*V+c*t**5*V**2,
            t**3*(1-rho*rho*t*t)*V**2,t**4*(1-rho*t)*V**2]
        free=[0,3,8,5,9,10] # A0,B1,C2,B3,C3,C4; C2=-E
        factor=sp.Matrix([0,1,c])
        parameters=(rho,c)
    else:
        inputs=[A,t*(1-rho*rho*t*t)*U*V,
            2*t*t*(1-rho*t)*U*V-t*t*V**2,
            t**3*V**2,t**4*V**2,t**5*V**2]
        free=[0,3,8,9,10,11]
        factor=sp.Matrix([0,0,1])
        parameters=(rho,)
    inputs=list(map(sp.expand,inputs))
    data=parent.seven_model()
    sub={parent.a:1,parent.p:0,parent.ell:0,parent.r:-rho,parent.h:0}
    frame=sp.Matrix.hstack(*map(parent.coefficients,inputs))
    conditions=data['constraints'].subs(sub,simultaneous=True)
    # Restriction at [rho:1], with degrees 1,3,5.
    raw=sp.Matrix(data['raw_variables'])
    value=sp.Matrix([sum(raw[i]*rho**(1-i) for i in range(2)),
        sum(raw[2+i]*rho**(3-i) for i in range(4)),
        sum(raw[6+i]*rho**(5-i) for i in range(6))])
    extra=(value[2]-c*value[1]) if chart=='linear' else value[1]
    constraints=conditions.col_join(sp.Matrix([extra]).jacobian(raw))
    if verify:
        zero(constraints*frame)
        zero(frame[free,:].det()+1)
        assert constraints.rows==6 and frame.cols==6
        pivots=[i for i in range(12) if i not in free]
        assert sp.factor(constraints[:,pivots].det()) in (sp.Integer(1),sp.Integer(-1))
        restriction=value.jacobian(raw)*frame
        pivot=1 if chart=='linear' else 2
        zero(restriction-factor*restriction[pivot,:])
        assert any(x.is_number and x != 0 for x in restriction[pivot,:])
    return dict(chart=chart,inputs=inputs,variables=Y,source_variables=(t,U,V),
                parameters=parameters,unit_factors=(),old_kernel=[t*U,V,t*t*V,t**3*V],
                raw_variables=data['raw_variables'],frame=frame,constraints=constraints,
                residual_factor=factor,free_rows=free)


def relation_operator(data,degree=1,with_kernel=True):
    """Original multiplication with all six inputs, not a five-input API."""
    source=data['source_variables']
    ring=sp.QQ.poly_ring(*data['parameters'])
    inputs=[sp.Poly(f,*source,domain=ring) for f in data['inputs']]
    kernels=([sp.Poly(k,*source,domain=ring) for k in data['old_kernel']]
             if with_kernel else [sp.Poly(1,*source,domain=ring)])
    powers=list(combinations_with_replacement(range(len(inputs)),degree))
    products=[]
    for k in kernels:
        for indices in powers:
            product=k
            for i in indices:product*=inputs[i]
            products.append(product.as_dict())
    monomials=sorted(set().union(*(set(f) for f in products)))
    matrix=sp.Matrix([[f.get(mon,0) for f in products] for mon in monomials])
    return matrix,powers,sp.Integer(1),monomials
