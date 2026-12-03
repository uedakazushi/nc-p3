#!/usr/bin/env python3
"""Original nodal H5 model with an arbitrary finite residual quadratic.

2026-12-03 / v1.  The ramified pencil is <U^2,V^2>, r*tau*(r-tau)
is invertible, and q(z)=z^2-m*z+n is retained without a discriminant
assumption. The joint [[u,g12],[v,w]] is initially arbitrary. On g12=1
the necessary nodal residue condition is v=u*w-r/tau. The lower
triangular closed stratum is available separately. No claimed window
exclusion or generic-frame specialization is built into this constructor.
"""
from __future__ import annotations

from itertools import combinations_with_replacement
import sympy as s

r,tau,u,v,w,g12,m,n=s.symbols('r tau u v w g12 m n')
t,U,V=s.symbols('t U V')
Y=s.symbols('a b c d e')


def primitive_coefficients(f):
    p=s.Poly(f,t,U,V)
    return s.Matrix([p.coeff_monomial(t**i*U**2) for i in range(2)]
       +[p.coeff_monomial(t**i*U*V) for i in range(4)]
       +[p.coeff_monomial(t**(i+1)*V**2) for i in range(4)])


def unit_on_chart(expression,allowed=None):
    allowed=(r,tau,r-tau) if allowed is None else tuple(allowed)
    numerator,denominator=s.fraction(s.factor(expression))
    for part in (numerator,denominator):
        if part==0:return False
        for factor,_ in s.factor_list(part)[1]:
            if not any(s.cancel(factor/base).is_number for base in allowed):
                return False
    return True


def model(joint='normalized',verify=True):
    """Five exact sections, valid also for m^2=4*n and n=0.

    joint='general' keeps all four entries; 'normalized' sets g12=1
    and v=u*w-r/tau. 'triangular' sets g12=0,w=r/(tau*u), u!=0.
    """
    old=[(t-r)*U,(1+t**3)*V,t*V,t**2*V]
    inputs=[(t-tau)*U**2,
       U**2-m*t*(t-r)*U*V/(tau*(tau-r))+n*t**2*V**2/tau**2,
       (t-r)*(t-tau)*(u*t+1/(r*tau))*U*V+v*t**2*(t**2-tau**2)*V**2,
       g12*t*(t-r)*(t-tau)*U*V+(t*(1-t/tau)+w*t**2*(t**2-tau**2))*V**2,
       t**2*(t-tau)*V**2]
    raw=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    A=raw[0]+raw[1]*t
    beta=sum(raw[2+i]*t**i for i in range(4))
    delta=sum(raw[6+i]*t**i for i in range(4))
    constraints=s.Matrix([raw[5]-u*raw[2]-g12*raw[6],
       raw[9]-v*raw[2]-w*raw[6],beta.subs(t,r),
       beta.subs(t,tau)+m*A.subs(t,tau),
       tau*delta.subs(t,tau)-n*A.subs(t,tau)]).jacobian(raw)
    if joint=='normalized':substitution={g12:1,v:u*w-r/tau}
    elif joint=='general':substitution={}
    elif joint=='triangular':substitution={g12:0,w:r/(tau*u)}
    else:raise ValueError(joint)
    inputs=[s.factor(f.subs(substitution,simultaneous=True)) for f in inputs]
    constraints=constraints.subs(substitution,simultaneous=True)
    columns=[3,4,5,7,9]
    frame=s.Matrix.hstack(*[primitive_coefficients(f) for f in inputs])
    minor=s.factor(constraints[:,columns].det())
    free=[0,1,2,6,8]
    frame_minor=s.factor(frame[free,:].det())
    if verify:
        assert s.factor(minor-r*tau**3*(r-tau))==0,minor
        assert frame_minor==-1,frame_minor
        assert (constraints*frame).applyfunc(s.factor).is_zero_matrix
        assert s.factor(inputs[1].subs(t,tau)-(U**2-m*U*V+n*V**2))==0
        assert all(s.factor(inputs[i].subs(t,tau))==0 for i in (0,2,3,4))
        assert s.factor(inputs[0].subs(t,r)-(r-tau)*U**2)==0
        assert s.factor(inputs[4].subs(t,r)-r**2*(r-tau)*V**2)==0
    parameters=tuple(sorted(set().union(*(f.free_symbols for f in inputs))-
                       {t,U,V},key=s.default_sort_key))
    return dict(kind='node',joint=joint,source_variables=(t,U,V),variables=Y,
       inputs=inputs,old_kernel=old,parameters=parameters,
       constraints=constraints,constraint_columns=columns,constraint_minor=minor,
       coefficient_frame=frame,free_coefficient_rows=free,frame_minor=frame_minor)


def relation_operator(data,degree=1,with_kernel=True):
    """Build the ORIGINAL coefficient operator; return column labels too."""
    source=data['source_variables'];params=data['parameters']
    ring=s.QQ.poly_ring(*params)
    polynomials=[s.Poly(f,*source) for f in data['inputs']]
    denominator=s.lcm([s.denom(c) for f in polynomials for c in f.coeffs()])
    allowed=data.get('unit_factors',(r,tau,r-tau,u) if data['joint']=='triangular'
                                    else (r,tau,r-tau))
    assert unit_on_chart(denominator,allowed),denominator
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
