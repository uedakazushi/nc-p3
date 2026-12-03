#!/usr/bin/env python3
"""Original five-section source for four satellite successors.

2026-12-03 / v1.  The terminal chart is
t=w^2*(beta+gamma*w+w^2*z), U=a+w, with a*beta nonzero.
The first two successors form the satellite pair; the next two are free.
Both Rosenlicht conditions are imposed.  No other parameter is inverted.
"""
from __future__ import annotations

import sympy as sp

from cubic_cone_genus_two_attached_general import relation_operator, unit_on_chart

t,U,V=sp.symbols('t U V')
a,beta,gamma,r,h,ell,nu=sp.symbols('a beta gamma r h ell nu')
Y=sp.symbols('y0:5')


def zero(value):
    entries=list(value) if isinstance(value,sp.MatrixBase) else [value]
    for entry in entries:
        assert sp.cancel(entry)==0,sp.factor(entry)


def coefficients(f):
    p=sp.Poly(f,t,U,V)
    return sp.Matrix([p.coeff_monomial(t**i*U**2) for i in range(2)]
        +[p.coeff_monomial(t**i*U*V) for i in range(4)]
        +[p.coeff_monomial(t**i*V**2) for i in range(6)])


def model(verify=True):
    """A uniform original H5; (B,T,F,C4,C5) are its free coordinates."""
    b,c=beta,gamma
    B,T,F,C4,C5=free=sp.symbols('B T F C4 C5')
    mu=(c*h+1/a)/b**2
    pi=(c*r*h-b**2*ell*h+2*c**2*h/(a*b)-r/a-1/a**3-c/(a**2*b))/b**3
    A0=-b*B;A1=r*B+h*T;D=-c*B/b
    E=(T+c**2*B/b-b*A1)/b**2
    B2=ell*B+mu*T;B3=2*F/a+nu*B+pi*T
    Ac=A0+A1*t
    Bc=-2*a*A0+(D-2*a*A1)*t+B2*t**2+B3*t**3
    Cc=a**2*A0+(B-a*D+a**2*A1)*t+(E-a*B2)*t**2 \
        +(F-a*B3)*t**3+C4*t**4+C5*t**5
    universal=sp.expand(Ac*U**2+Bc*U*V+Cc*V**2)
    inputs=[sp.expand(sp.diff(universal,z)) for z in free]
    frame=sp.Matrix.hstack(*map(coefficients,inputs))

    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5')
    A0,A1,B0,B1,B2,B3,C0,C1,C2,C3,C4,C5=raw
    Br=a**2*A1+a*B1+C1;Dr=2*a*A1+B1
    Er=a*B2+C2;Fr=a*B3+C3
    Tr=-c**2*Br/b+b*A1+b**2*Er
    conditions=sp.Matrix([B0+2*a*A0,C0-a**2*A0,A0+b*Br,
        Dr+c*Br/b,A1-r*Br-h*Tr,B2-ell*Br-mu*Tr,
        B3-2*Fr/a-nu*Br-pi*Tr])
    constraints=conditions.jacobian(raw)
    free_functions=sp.Matrix([Br,Tr,Fr,C4,C5])
    free_matrix=free_functions.jacobian(raw)
    augmented=constraints.col_join(free_matrix)
    determinant=sp.factor(augmented.det())
    if verify:
        zero(constraints*frame)
        zero(free_matrix*frame-sp.eye(5))
        assert unit_on_chart(determinant,(a,b))
        assert len(set().union(*(f.free_symbols for f in inputs))
                   -{t,U,V})<=7
    return dict(kind='cusp_double_joint_satellite_four',variables=Y,
        source_variables=(t,U,V),parameters=(a,b,c,r,h,ell,nu),
        unit_factors=(a,b),inputs=inputs,old_kernel=[t*U,V,t**2*V,t**3*V],
        raw_variables=raw,constraints=constraints,coefficient_frame=frame,
        free_functions=free_functions,free_matrix=free_matrix,
        augmented_determinant=determinant,mu=mu,pi=pi,
        terminal_pair=(Br,Tr),terminal_chart='t=w^2*(beta+gamma*w+w^2*z),U=a+w')
