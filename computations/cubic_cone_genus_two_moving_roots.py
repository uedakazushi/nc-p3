"""Exact H5 charts for the second geometric invariant J.

2026-12-03 / v1.  r=1, tau=2, Lambda=<u^2+a,u>, a!=0,
residual roots J,J+1 and gluing [[lambda,epsilon],[0,lambda]].
This is an input-space construction, not an AS/existence assertion.
The generic chart excludes 2J+1=0; the separate middle chart covers that
entire omitted divisor.  All five defining conditions and a nonvanishing
free-coefficient minor are checked as rational identities.
"""
from __future__ import annotations
import sympy as s
import cubic_cone_genus_two_coefficients as c

LAM,JET,ROOT=s.symbols('lambda a J')

def input_chart(kind,off_diagonal=0,*,parameter=LAM,jet_parameter=JET,
                root_parameter=ROOT,middle_chart=False):
    if kind not in ('node','cusp'):raise ValueError(kind)
    l,a,j,eps=map(s.sympify,(parameter,jet_parameter,root_parameter,off_diagonal))
    if middle_chart:j=-s.Rational(1,2)
    elif s.cancel(2*j+1)==0:raise ValueError('Use middle_chart for J=-1/2')
    t,U,V=c.t,c.U,c.V
    e=1 if kind=='node' else 2
    target=3 if kind=='node' else 1
    if middle_chart:
        if kind=='node':
            free=s.symbols('b0 b2 d0 d1 d2');b0,b2,d0,d1,d2=free
            b1=-(1+8*l)*b0/2-2*b2-4*eps*d0
            b=b0+b1*t+b2*t**2+(l*b0+eps*d0)*t**3
            d=d0+d1*t+d2*t**2+l*d0*t**3
            keys=[(1,0),(1,2),(2,1),(2,2),(2,3)]
        else:
            free=s.symbols('b0 b3 d0 d2 d3');b0,b3,d0,d2,d3=free
            b2=-(1+2*l)*b0/4-2*b3-eps*d0/2
            b=b0+(l*b0+eps*d0)*t+b2*t**2+b3*t**3
            d=d0+l*d0*t+d2*t**2+d3*t**3
            keys=[(1,0),(1,3),(2,2),(2,4),(2,5)]
        A=(2-t)*d.subs(t,1)-2**(e+2)*a*(t-1)*d.subs(t,2)
        scale=s.Integer(1)
    else:
        if kind=='node':
            free=s.symbols('b0 b1 b2 d0 d2');b0,b1,b2,d0,d2=free
            b=b0+b1*t+b2*t**2+(l*b0+eps*d0)*t**3
            B=b.subs(t,2)
            d1=-j*(j+1)*B/(4*(2*j+1))-(s.Rational(1,2)+4*l)*d0-2*d2
            d=d0+d1*t+d2*t**2+l*d0*t**3
            keys=[(1,0),(1,1),(1,2),(2,1),(2,3)]
        else:
            free=s.symbols('b0 b2 b3 d0 d3');b0,b2,b3,d0,d3=free
            b=b0+(l*b0+eps*d0)*t+b2*t**2+b3*t**3
            B=b.subs(t,2)
            d2=-j*(j+1)*B/(16*(2*j+1))-(1+2*l)*d0/4-2*d3
            d=d0+l*d0*t+d2*t**2+d3*t**3
            keys=[(1,0),(1,2),(1,3),(2,2),(2,5)]
        A=(2-t)*d.subs(t,1)-a*(t-1)*B/(2*j+1)
        scale=2*j+1
    f=A*U**2+a*b*U*V+a*t**e*d*V**2
    zero=lambda q:s.cancel(q)==0
    assert zero(s.expand(b).coeff(t,target)-l*b0-eps*d0)
    assert zero(s.expand(d).coeff(t,target)-l*d0)
    assert zero(a*d.subs(t,1)-a*A.subs(t,1))
    assert zero(f.subs({t:2,U:j,V:1}))
    assert zero(f.subs({t:2,U:j+1,V:1}))
    g=[s.cancel(scale*s.diff(f,q)).expand() for q in free]
    W=s.Matrix([[s.Poly(p,t,U,V).coeff_monomial(t**k*U**(2-h)*V**h)
                 for h,k in c.INPUT_KEYS] for p in g])
    assert zero(W[:,[c.INPUT_KEYS.index(q) for q in keys]].det()-(a*scale)**5)
    sections=[{key:v for key,v in zip(c.INPUT_KEYS,W.row(i)) if v} for i in range(5)]
    kappa=[{(0,0):-1,(0,1):1},
           ({(1,0):1,(1,3):1} if kind=='node' else {(1,0):1}),
           {(1,e):1},{(1,e+1):1}]
    E=s.Matrix([[s.Poly(p,t,U,V).coeff_monomial(x) for p in g]
                for x in (U**2,t*U**2)])
    return g,W,sections,kappa,E

def verify():
    import cubic_cone_genus_two_moving_jet as old
    epsilon=s.Symbol('epsilon')
    for kind in ('node','cusp'):
        for middle in (False,True):
            input_chart(kind,epsilon,middle_chart=middle)
        for eps in (0,1):
            _,W,_,_,_=input_chart(kind,eps,root_parameter=0)
            _,W0,_,_,_=old.input_chart(kind,eps)
            assert all(s.expand(q)==0 for q in W-s.diag(JET,JET,JET,1,1)*W0)
        print('PASS',kind,'all five identities, both H5 charts, J=0 compatibility')

if __name__=='__main__':verify()
