#!/usr/bin/env python3
"""Original cuspidal H5 charts with a smooth mother parameter at infinity.

2026-12-03 / v1. Constructed from homogeneous F2 coefficients, not by
specializing a finite-parameter rational frame. The charts are
r_infinity: r=infinity,tau=1,trace(A)=-1,old kernel (U,V,t^2V,t^3V);
tau_infinity: r=1,tau=infinity,trace(A)=1,old kernel ((t-1)U,V,t^2V,t^3V).
The singular mother 0 is excluded geometrically. The attached chart
r=tau=infinity needs product jets and is deliberately not constructed.
All finite, simple-infinity and double-infinity residual root divisors
are retained. Every H5 constraint minor is +1 or -1 over the full joint
parameter ring, including g12=0. No actual window is asserted to exist.
"""
from __future__ import annotations

from itertools import combinations_with_replacement
import sympy as s

u,v,g12,m,n,h=s.symbols('u v g12 m n h')
t,U,V=s.symbols('t U V')
Y=s.symbols('a b c d e')
RAW=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
CHARTS=('r_infinity','tau_infinity')
ROOTS=('finite','simple_infinity','double_infinity')
PIVOTS={
 ('r_infinity','finite'):[3,4,5,7,8],
 ('r_infinity','simple_infinity'):[1,3,5,7,8],
 ('r_infinity','double_infinity'):[1,3,4,5,7],
 ('tau_infinity','finite'):[3,4,5,7,9],
 ('tau_infinity','simple_infinity'):[1,3,4,7,9],
 ('tau_infinity','double_infinity'):[1,3,4,5,7],
}


def model(chart,roots='finite',joint='general'):
    assert chart in CHARTS and roots in ROOTS
    A=RAW[0]+RAW[1]*t
    beta=sum(RAW[2+i]*t**i for i in range(4))
    d=sum(RAW[6+i]*t**i for i in range(4))
    trace=-1 if chart=='r_infinity' else 1
    w=trace-u
    conditions=[RAW[3]-u*RAW[2]-g12*RAW[6],RAW[7]-v*RAW[2]-w*RAW[6]]
    conditions.append(RAW[5] if chart=='r_infinity' else beta.subs(t,1))
    # Restriction in the appropriate local fibre frame. At infinity,
    # U_infinity=U/t^2 and the three coefficients are A1,b3,d3.
    restriction=(s.Matrix([A.subs(t,1),beta.subs(t,1),d.subs(t,1)])
                 if chart=='r_infinity' else s.Matrix([RAW[1],RAW[5],RAW[9]]))
    if roots=='finite':
        conditions += [restriction[1]+m*restriction[0],restriction[2]-n*restriction[0]]
        root_form=s.Matrix([1,-m,n]);active=0
    elif roots=='simple_infinity':
        conditions += [restriction[0],restriction[2]+h*restriction[1]]
        root_form=s.Matrix([0,1,-h]);active=1
    else:
        conditions += [restriction[0],restriction[1]]
        root_form=s.Matrix([0,0,1]);active=2
    substitution={} if joint=='general' else {g12:1} if joint=='normalized' else {g12:0}
    assert joint in ('general','normalized','triangular')
    constraints=s.Matrix(conditions).jacobian(RAW).subs(substitution)
    pivots=PIVOTS[(chart,roots)]
    minor=s.factor(constraints[:,pivots].det())
    assert minor in (-1,1)
    free=[j for j in range(10) if j not in pivots]
    solved=-constraints[:,pivots].inv()*constraints[:,free]
    frame=s.zeros(10,5)
    for i,j in enumerate(free):frame[j,i]=1
    for i,j in enumerate(pivots):frame[j,:]=solved[i,:]
    assert (constraints*frame).applyfunc(s.expand).is_zero_matrix
    assert frame[free,:].det()==1
    total=A*U**2+beta*U*V+t**2*d*V**2
    inputs=[s.expand(total.subs(dict(zip(RAW,frame[:,j])),simultaneous=True)) for j in range(5)]
    evaluated=restriction.jacobian(RAW)*frame
    assert (evaluated-root_form*evaluated[active,:]).applyfunc(s.expand).is_zero_matrix
    # The five-space really restricts onto the required one-dimensional
    # residual root form. This is a global, polynomial identity.
    assert any(s.expand(z) in (-1,1) for z in evaluated[active,:])
    old=[U if chart=='r_infinity' else (t-1)*U,V,t**2*V,t**3*V]
    parameters=tuple(sorted(set().union(*(f.free_symbols for f in inputs))-{t,U,V},key=s.default_sort_key))
    return dict(kind='cusp',mother_chart=chart,roots=roots,joint=joint,
        joint_trace=trace,source_variables=(t,U,V),variables=Y,
        inputs=inputs,old_kernel=old,parameters=parameters,
        constraints=constraints,constraint_columns=pivots,constraint_minor=minor,
        coefficient_frame=frame,free_coefficient_rows=free,frame_minor=s.Integer(1),
        residual_root_form=root_form,residual_restriction=evaluated)


def relation_operator(data,degree=1,with_kernel=True):
    params=data['parameters'];source=data['source_variables']
    ring=s.QQ.poly_ring(*params) if params else s.QQ
    inputs=[s.Poly(f,*source,domain=ring) for f in data['inputs']]
    old=data['old_kernel'] if with_kernel else [s.Integer(1)]
    powers=list(combinations_with_replacement(range(5),degree));products=[]
    for k in old:
        for indices in powers:
            product=s.Poly(k,*source,domain=ring)
            for j in indices:product*=inputs[j]
            products.append(product.as_dict())
    monomials=sorted(set().union(*(q.keys() for q in products)))
    matrix=s.Matrix([[q.get(mon,0) for q in products] for mon in monomials])
    return matrix,powers,s.Integer(1),monomials


if __name__=='__main__':
    for chart in CHARTS:
        for roots in ROOTS:
            data=model(chart,roots)
            print('PASS',chart,roots,'H5; constraint minor',data['constraint_minor'])
