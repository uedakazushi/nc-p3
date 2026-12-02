"""Polynomial H5 frames with a moving ordinary double-centre jet plane.

2026-12-03 / v1. The fixed geometric data are r=1, tau=2 and residual
roots0/1; Lambda=<u^2+a,u> with a!=0 varies. Off-diagonal0/1 gives scalar
or Jordan gluing. The physical d-coefficients are a times the last two
free coefficients; the off-diagonal contribution to b is scaled as well.
This is a chart and identity constructor, not an existence assertion.
"""
from __future__ import annotations

import sympy as s
import cubic_cone_genus_two_coefficients as c

LAM,JET=s.symbols('lambda a')


def input_chart(kind, off_diagonal=0, *, parameter=LAM, jet_parameter=JET):
    """Return (sections_as_polynomials, coefficient_frame, dicts, kappa, E)."""
    if kind not in ('node','cusp'):
        raise ValueError(kind)
    l,a=s.sympify(parameter),s.sympify(jet_parameter)
    epsilon=s.sympify(off_diagonal)
    t,U,V=c.t,c.U,c.V
    if kind=='node':
        free=s.symbols('b0 b1 b2 d0 d2')
        b0,b1,b2,d0,d2=free
        D=(s.Rational(1,2)-3*l)*d0-d2
        B=(1+8*l)*b0+2*b1+4*b2+8*epsilon*a*d0
        b=b0+b1*t+b2*t**2+(l*b0+epsilon*a*d0)*t**3
        d=d0-((s.Rational(1,2)+4*l)*d0+2*d2)*t+d2*t**2+l*d0*t**3
        e=1
        target=3
    else:
        free=s.symbols('b0 b2 b3 d0 d3')
        b0,b2,b3,d0,d3=free
        D=(3+2*l)*d0/4-d3
        B=(1+2*l)*b0+4*b2+8*b3+2*epsilon*a*d0
        b=b0+(l*b0+epsilon*a*d0)*t+b2*t**2+b3*t**3
        d=d0+l*d0*t-((1+2*l)*d0/4+2*d3)*t**2+d3*t**3
        e=2
        target=1
    coefficient=(2-t)*D+(1-t)*B
    physical_d=a*d
    f=coefficient*U**2+b*U*V+t**e*physical_d*V**2
    assert s.expand(b.coeff(t,target)-l*b0-epsilon*a*d0)==0
    assert s.expand(s.expand(physical_d).coeff(t,target)-l*a*d0)==0
    assert s.expand(d.subs(t,2))==0
    assert s.expand(b.subs(t,2)-B)==0
    assert s.expand(physical_d.subs(t,1)-a*coefficient.subs(t,1))==0
    assert s.expand(f.subs({t:2,U:0,V:1}))==0
    assert s.expand(f.subs({t:2,U:1,V:1}))==0
    g=[s.expand(s.diff(f,q)) for q in free]
    W=s.Matrix([[s.Poly(p,t,U,V).coeff_monomial(t**k*U**(2-j)*V**j)
                 for j,k in c.INPUT_KEYS] for p in g])
    sections=[{key:value for key,value in zip(c.INPUT_KEYS,W.row(i)) if value}
              for i in range(5)]
    kappa=[{(0,0):-1,(0,1):1},
           ({(1,0):1,(1,3):1} if kind=='node' else {(1,0):1}),
           {(1,e):1},{(1,e+1):1}]
    E=s.Matrix([[s.Poly(p,t,U,V).coeff_monomial(x) for p in g]
                for x in (U**2,t*U**2)])
    # These are precisely the five free coefficient positions. Their
    # determinant is a^2, proving an H5 frame for every permitted a.
    keys=([(1,0),(1,1),(1,2),(2,1),(2,3)] if kind=='node'
          else [(1,0),(1,2),(1,3),(2,2),(2,5)])
    assert s.expand(W[:,[c.INPUT_KEYS.index(q) for q in keys]].det()-a**2)==0
    return g,W,sections,kappa,E
