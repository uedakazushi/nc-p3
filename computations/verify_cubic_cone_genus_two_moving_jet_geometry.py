#!/usr/bin/env python3
"""Exact coordinate identities for the moving double-centre plane.

2026-12-03 / v1.  The scope is the explicit fixed-base fibre group
U -> s*U+q*t**e*V, not all indexed isomorphisms.  No window existence,
full moving-parameter exclusion or a=1 extrapolation is asserted.
"""
import json
import sympy as sp


def verify(exponent):
    t, U, V, s, q, r, tau = sp.symbols('t U V s q r tau', nonzero=True)
    a, b, alpha, beta = sp.symbols('a b alpha beta')
    aa = sp.symbols('a0:2')
    bb = sp.symbols('b0:4')
    dd = sp.symbols('d0:4')
    A = sum(aa[i]*t**i for i in range(2))
    B = sum(bb[i]*t**i for i in range(4))
    D = sum(dd[i]*t**i for i in range(4))
    Bt = s*B-2*q*t**exponent*A
    Dt = s*s*D-s*q*B+q*q*t**exponent*A
    f = A*U**2+B*U*V+t**exponent*D*V**2
    ft = A*U**2+Bt*U*V+t**exponent*Dt*V**2
    assert sp.expand(s*s*f.subs(U,(U-q*t**exponent*V)/s)-ft) == 0
    assert sp.expand((t-r)*(U-q*t**exponent*V)-((t-r)*U-q*(t**(exponent+1)-r*t**exponent)*V)) == 0
    P = sp.Matrix([[s,0],[-s*q,s*s]])
    degrees = (0,3) if exponent == 1 else (0,1)
    for k in degrees:
        changed = sp.Matrix([sp.expand(Bt).coeff(t,k),sp.expand(Dt).coeff(t,k)])
        original = sp.Matrix([bb[k],dd[k]])
        assert (changed-P*original).applyfunc(sp.expand) == sp.zeros(2,1)
    bp = s*b-q*r**exponent
    ap = s*s*a+2*s*b*q*r**exponent-q*q*r**(2*exponent)
    alphap, betap = s*alpha+q*tau**exponent,s*beta+q*tau**exponent
    original_condition = r**exponent*D.subs(t,r)-a*A.subs(t,r)-b*B.subs(t,r)
    changed_condition = r**exponent*Dt.subs(t,r)-ap*A.subs(t,r)-bp*Bt.subs(t,r)
    assert sp.expand(changed_condition-s*s*original_condition) == 0
    assert sp.expand(ap+bp*bp-s*s*(a+b*b)) == 0
    assert sp.expand(r**exponent*alphap+bp*tau**exponent-s*(r**exponent*alpha+b*tau**exponent)) == 0
    I = (a+b*b)/(beta-alpha)**2
    J = (r**exponent*alpha+b*tau**exponent)/(r**exponent*(beta-alpha))
    assert sp.cancel((ap+bp*bp)/(betap-alphap)**2-I) == 0
    assert sp.cancel((r**exponent*alphap+bp*tau**exponent)/(r**exponent*(betap-alphap))-J) == 0
    normal = {s:1/(beta-alpha),q:b/(r**exponent*(beta-alpha))}
    assert sp.cancel(bp.subs(normal)) == 0
    assert sp.cancel(ap.subs(normal)-I) == 0
    assert sp.cancel(alphap.subs(normal)-J) == 0
    assert sp.cancel(betap.subs(normal)-J-1) == 0
    assert sp.cancel(J.xreplace({alpha:beta,beta:alpha})+J+1) == 0
    return {'kind':'node' if exponent==1 else 'cusp','identities':'PASS',
            'explicit_group':'U -> s*U+q*t**e*V, with the base fixed',
            'geometric_normal_form':'(a,b,alpha,beta)=(I,0,J,J+1)',
            'scope':'Coordinate orbits for the stated group only; not full indexed isomorphism classification.'}


if __name__=='__main__':
    print(json.dumps({'results':[verify(1),verify(2)]},indent=2))
