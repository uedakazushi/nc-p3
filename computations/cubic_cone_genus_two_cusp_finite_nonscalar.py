#!/usr/bin/env python3
"""Original cuspidal H5 model with an arbitrary finite residual quadratic.

2026-12-03 / v1.  The ramified pencil is <U^2,V^2>, r=1 and
tau*(tau-1) is invertible. q(z)=z^2-m*z+n retains repeated roots and
zero roots. The residue condition is trace(J)=1-1/tau. The general
constructor retains g12; normalized sets g12=1 and triangular sets it
to zero. The latter includes the already excluded scalar sublocus,
but construction of its source is not a new exclusion claim.
The attached tau=1 geometry is not a specialization of this chart.
"""
from __future__ import annotations

from itertools import combinations_with_replacement
import sympy as s

tau,u,v,g12,m,n=s.symbols('tau u v g12 m n')
t,U,V=s.symbols('t U V')
Y=s.symbols('a b c d e')


def primitive_coefficients(f):
    p=s.Poly(f,t,U,V)
    return s.Matrix([p.coeff_monomial(t**i*U**2) for i in range(2)]
       +[p.coeff_monomial(t**i*U*V) for i in range(4)]
       +[p.coeff_monomial(t**(i+2)*V**2) for i in range(4)])


def unit_on_chart(expression):
    numerator,denominator=s.fraction(s.factor(expression))
    for part in (numerator,denominator):
        if part==0:return False
        for factor,_ in s.factor_list(part)[1]:
            if not any(s.cancel(factor/base).is_number for base in (tau,tau-1)):
                return False
    return True


def model(joint='normalized',verify=True):
    old=[(t-1)*U,V,t**2*V,t**3*V]
    w=1-1/tau-u
    inputs=[(tau-t)*U**2,
       U**2-m*t**2*(t-1)*U*V/(tau**2*(tau-1))+n*t**4*V**2/tau**4,
       (t-1)*(t-tau)*((tau*(u+1)+1)*t+tau)*U*V/tau**2
          -v*t**3*(t-tau)*V**2/tau,
       g12*t*(t-1)*(t-tau)*U*V/tau
          +t**2*(t-tau)*((u-1)*t-1)*V**2/tau,
       t**4*(t-tau)*V**2]
    raw=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    A=raw[0]+raw[1]*t
    beta=sum(raw[2+i]*t**i for i in range(4))
    delta=sum(raw[6+i]*t**i for i in range(4))
    constraints=s.Matrix([raw[3]-u*raw[2]-g12*raw[6],
       raw[7]-v*raw[2]-w*raw[6],beta.subs(t,1),
       beta.subs(t,tau)+m*A.subs(t,tau),
       tau**2*delta.subs(t,tau)-n*A.subs(t,tau)]).jacobian(raw)
    if joint=='normalized':substitution={g12:1}
    elif joint=='general':substitution={}
    elif joint=='triangular':substitution={g12:0}
    else:raise ValueError(joint)
    inputs=[s.factor(f.subs(substitution,simultaneous=True)) for f in inputs]
    constraints=constraints.subs(substitution,simultaneous=True)
    columns=[3,4,5,7,8]
    frame=s.Matrix.hstack(*[primitive_coefficients(f) for f in inputs])
    minor=s.factor(constraints[:,columns].det())
    free=[0,1,2,6,9]
    frame_minor=s.factor(frame[free,:].det())
    if verify:
        assert s.factor(minor-tau**6*(tau-1))==0,minor
        assert frame_minor==1,frame_minor
        assert (constraints*frame).applyfunc(s.factor).is_zero_matrix
        assert s.factor(inputs[1].subs(t,tau)-(U**2-m*U*V+n*V**2))==0
        assert all(s.factor(inputs[i].subs(t,tau))==0 for i in (0,2,3,4))
        assert s.factor(inputs[0].subs(t,1)-(tau-1)*U**2)==0
        assert s.factor(inputs[4].subs(t,1)-(1-tau)*V**2)==0
    parameters=tuple(sorted(set().union(*(f.free_symbols for f in inputs))-
                       {t,U,V},key=s.default_sort_key))
    return dict(kind='cusp',joint=joint,source_variables=(t,U,V),variables=Y,
       inputs=inputs,old_kernel=old,parameters=parameters,
       constraints=constraints,constraint_columns=columns,constraint_minor=minor,
       coefficient_frame=frame,free_coefficient_rows=free,frame_minor=frame_minor)


def relation_operator(data,degree=1,with_kernel=True):
    """Original relation or scalar substitution operator, with no cache."""
    source=data['source_variables'];params=data['parameters']
    ring=s.QQ.poly_ring(*params) if params else s.QQ
    polynomials=[s.Poly(f,*source) for f in data['inputs']]
    denominator=s.lcm([s.denom(c) for f in polynomials for c in f.coeffs()])
    assert unit_on_chart(denominator),denominator
    inputs=[s.Poly.from_dict({mon:s.cancel(c*denominator) for mon,c in f.terms()},
                            source,domain=ring) for f in polynomials]
    kernels=([s.Poly(k,*source,domain=ring) for k in data['old_kernel']]
             if with_kernel else [s.Poly(1,*source,domain=ring)])
    powers=list(combinations_with_replacement(range(5),degree))
    products=[]
    for k in kernels:
        for indices in powers:
            p=k
            for j in indices:p=p*inputs[j]
            products.append(p.as_dict())
    monomials=sorted(set().union(*(p.keys() for p in products)))
    matrix=s.Matrix([[p.get(mon,0) for p in products] for mon in monomials])
    return matrix,powers,denominator**degree,monomials


if __name__=='__main__':
    for joint in ('general','normalized','triangular'):
        data=model(joint)
        print(joint,'H5 PASS; constraint minor',data['constraint_minor'],
              '; input frame minor',data['frame_minor'],flush=True)
