#!/usr/bin/env python3
"""Original H5 for a genuine attached (2,3)-jet with general joint.

2026-12-03 / v1.  Node: r != 0, determinant-one joint.  Cusp: r=1,
trace-zero joint, using the proved finite nonzero mother normalization.
The root quadratic is U^2+j V^2 and its normal jet parameter s is retained.
This constructor is NOT a tau=r specialization of a distinct-mother frame.

``model(kind, joint)`` accepts ``general``, ``normalized`` (g12=1), or
``triangular`` (g12=0).  A general nodal joint retains the determinant
equation as metadata; normalized and triangular node charts impose it.
``relation_operator(data,degree,with_kernel=True)`` returns
(original_operator, input_powers, cleared_denominator, source_monomials).
It computes all coefficients of the original kappa_i * f^alpha; setting
with_kernel=False instead computes the original input ideal operator.
No assertion about relation ranks or specializations is built into it.
"""
from __future__ import annotations

from itertools import combinations_with_replacement
import sympy as sp

t,U,V=sp.symbols('t U V')
r,j,jet=sp.symbols('r j s')
u,v,w,g12=sp.symbols('u v w g12')
Y=sp.symbols('a b c d e')


def unit_on_chart(expression,allowed=()):
    """Test exactly that numerator and denominator factor into chart units."""
    numerator,denominator=sp.fraction(sp.factor(expression))
    for part in (numerator,denominator):
        if part==0:return False
        for factor,_ in sp.factor_list(part)[1]:
            if not any(sp.cancel(factor/base).is_number for base in allowed):
                return False
    return True


def primitive_coefficients(f,eps):
    p=sp.Poly(f,t,U,V)
    return sp.Matrix([p.coeff_monomial(t**(eps+i)*U**2) for i in range(2)]
        +[p.coeff_monomial(t**i*U*V) for i in range(4)]
        +[p.coeff_monomial(t**i*V**2) for i in range(4)])


def model(kind='node',joint='normalized',verify=True):
    """Return five exact sections and their original ten-coefficient data."""
    if kind not in ('node','cusp'):raise ValueError(kind)
    if joint not in ('general','normalized','triangular'):raise ValueError(joint)
    eps=1 if kind=='node' else 2
    centre=r if kind=='node' else sp.Integer(1)
    K=t**eps*(t-centre)
    H=t*(t-centre)**2
    E=((t-r)**2/r**2 if kind=='node' else (t-1)**2*(1+2*t))
    G=sp.Matrix([[u,g12],[v,w if kind=='node' else -u]])
    if joint=='normalized':
        substitution={g12:1,v:u*w-1} if kind=='node' else {g12:1}
    elif joint=='triangular':
        substitution={g12:0,w:1/u} if kind=='node' else {g12:0}
    else:substitution={}
    inputs=[K*U**2,
        (E+G[0,0]*H)*U*V+G[1,0]*H*V**2,
        t**eps/centre**eps*(U**2+jet*(t-centre)*U*V+j*V**2),
        K*V**2,
        G[0,1]*H*U*V+(E+G[1,1]*H)*V**2]
    old_kernel=[K*U,(1+t**3)*V if kind=='node' else V,
                t**eps*V,t**(eps+1)*V]
    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3')
    A=raw[0]+raw[1]*t
    B=sum(raw[2+i]*t**i for i in range(4))
    C=sum(raw[6+i]*t**i for i in range(4))
    target=3 if kind=='node' else 1
    conditions=[raw[2+target]-G[0,0]*raw[2]-G[0,1]*raw[6],
        raw[6+target]-G[1,0]*raw[2]-G[1,1]*raw[6],
        B.subs(t,centre),C.subs(t,centre)-j*centre**eps*A.subs(t,centre),
        sp.diff(B,t).subs(t,centre)-jet*centre**eps*A.subs(t,centre)]
    constraints=sp.Matrix(conditions).jacobian(raw).subs(substitution,simultaneous=True)
    G=G.subs(substitution,simultaneous=True)
    inputs=[sp.factor(f.subs(substitution,simultaneous=True)) for f in inputs]
    columns=[3,4,5,7,9] if kind=='node' else [3,4,5,7,8]
    minor=sp.factor(constraints[:,columns].det())
    coefficient_frame=sp.Matrix.hstack(*[primitive_coefficients(f,eps) for f in inputs])
    input_rows=[1,0,2,6+eps+1,6]
    frame_minor=sp.factor(coefficient_frame[input_rows,:].det())
    units=((r,u) if joint=='triangular' else (r,)) if kind=='node' else ()
    residue=sp.factor(G.det()-1) if kind=='node' else sp.trace(G)
    parameters=tuple(sorted(set().union(*(f.free_symbols for f in inputs))
                            -{t,U,V},key=sp.default_sort_key))
    if verify:
        assert minor==(r**3 if kind=='node' else -1),minor
        assert frame_minor==(-1/r if kind=='node' else -1),frame_minor
        assert unit_on_chart(minor,units) and unit_on_chart(frame_minor,units)
        assert (constraints*coefficient_frame).applyfunc(sp.cancel).is_zero_matrix
        assert sp.expand(inputs[2].subs(t,centre)-U**2-j*V**2)==0
        assert all(sp.expand(inputs[i].subs(t,centre))==0 for i in (0,1,3,4))
        assert joint=='general' or residue==0
    return dict(kind=kind,joint=joint,r=centre,weight=eps,constant=j,jet=jet,
        source_variables=(t,U,V),variables=Y,parameters=parameters,
        inputs=inputs,old_kernel=old_kernel,K=K,H=H,E=E,joint_matrix=G,
        residue_equation=residue,unit_factors=units,raw_variables=raw,
        constraints=constraints,constraint_columns=columns,constraint_minor=minor,
        coefficient_frame=coefficient_frame,free_coefficient_rows=input_rows,
        input_frame_minor=frame_minor,frame_minor=frame_minor)


def relation_operator(data,degree=1,with_kernel=True):
    """Original coefficient matrix; only explicitly allowed units are cleared."""
    source=data['source_variables'];parameters=data['parameters']
    ring=sp.QQ.poly_ring(*parameters)
    raw_inputs=[sp.Poly(f,*source) for f in data['inputs']]
    denominator=sp.lcm([sp.denom(c) for f in raw_inputs for c in f.coeffs()])
    assert unit_on_chart(denominator,data['unit_factors']),denominator
    inputs=[sp.Poly.from_dict({mon:sp.cancel(c*denominator) for mon,c in f.terms()},
                             source,domain=ring) for f in raw_inputs]
    kernels=([sp.Poly(k,*source,domain=ring) for k in data['old_kernel']]
             if with_kernel else [sp.Poly(1,*source,domain=ring)])
    powers=list(combinations_with_replacement(range(5),degree))
    products=[]
    for k in kernels:
        for indices in powers:
            product=k
            for index in indices:product*=inputs[index]
            products.append(product.as_dict())
    monomials=sorted(set().union(*(product.keys() for product in products)))
    operator=sp.Matrix([[product.get(mon,0) for product in products] for mon in monomials])
    return operator,powers,denominator**degree,monomials


def verify_coordinate_changes():
    """Exact joint conjugation and the centered nonzero-g12 normalization."""
    alpha=sp.symbols('alpha',nonzero=True)
    beta,mu,nu=sp.symbols('beta mu nu')
    oldA,oldB,oldC=sp.symbols('oldA oldB oldC')
    transformed=sp.expand(oldA*(alpha*U+beta*V)**2+oldB*(alpha*U+beta*V)*V+oldC*V**2)
    assert sp.expand(transformed-(alpha**2*oldA*U**2+
        (alpha*oldB+2*alpha*beta*oldA)*U*V+(oldC+beta*oldB+beta**2*oldA)*V**2))==0
    P=sp.Matrix([[alpha,0],[beta,1]])
    G=sp.Matrix([[u,g12],[v,w]])
    Gnew=(P*G*P.inv()).applyfunc(sp.cancel)
    assert sp.cancel(Gnew.det()-G.det())==0
    assert sp.cancel(sp.trace(Gnew)-sp.trace(G))==0
    centered=((alpha*U+mu*V/2)**2-mu*(alpha*U+mu*V/2)*V+nu*V**2)/alpha**2
    assert sp.expand(centered-U**2-(nu-mu**2/4)*V**2/alpha**2)==0
    # Exact input-frame normalization U_old=U_new/g12, after centering.
    for kind in ('node','cusp'):
        data=model(kind,'general')
        replacement={g12:1,v:g12*v,j:g12**2*j,jet:g12*jet}
        normalized=[f.subs(replacement,simultaneous=True) for f in data['inputs']]
        weights=[1/g12**2,1/g12,1/g12**2,1,1]
        for f,target,weight in zip(data['inputs'],normalized,weights):
            assert sp.cancel(f.subs(U,U/g12)-weight*target)==0
    # Finite nonzero cusp mother r: t=r*T, with joint A_new=r*A_old.
    K=t**2*(t-r);H=t*(t-r)**2;E=(t-r)**2*(1+2*t/r)
    general_cusp=[K*U**2,(E+u*H)*U*V+v*H*V**2,
        t**2/r**2*(U**2+jet*(t-r)*U*V+j*V**2),K*V**2,
        g12*H*U*V+(E-u*H)*V**2]
    normalized=model('cusp','general')['inputs']
    replacement={u:r*u,v:r*v,g12:r*g12,jet:r*jet}
    for f,target,weight in zip(general_cusp,normalized,[r**3,r**2,1,r**3,r**2]):
        assert sp.cancel(f.subs(t,r*t)-weight*target.subs(replacement,simultaneous=True))==0
    # Both scalar signs and the cusp zero joint recover the already proved frame.
    import cubic_cone_genus_two_attached_scalar as scalar
    for kind,sign in [('node',1),('node',-1),('cusp',1)]:
        old=scalar.model(kind,sign)
        current=model(kind,'general')['inputs']
        value=sign if kind=='node' else 0
        for f,target in zip(current,old['inputs']):
            f=f.subs({u:value,w:value,v:0,g12:0},simultaneous=True)
            target=target.subs({scalar.T:t,scalar.U:U,scalar.V:V},simultaneous=True)
            assert sp.cancel(f-target)==0
    return True


if __name__=='__main__':
    for kind in ('node','cusp'):
        for joint in ('general','normalized','triangular'):
            data=model(kind,joint)
            print(kind,joint,'H5 PASS; constraint minor',data['constraint_minor'],
                  '; input minor',data['input_frame_minor'],flush=True)
    verify_coordinate_changes()
    print('Affine fibre change, joint conjugation and g12 normalization PASS',flush=True)
