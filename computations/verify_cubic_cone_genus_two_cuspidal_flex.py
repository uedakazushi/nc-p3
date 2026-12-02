#!/usr/bin/env python3
"""Exact identities for both cuspidal flex four-centre models.

2026-12-02 / v1. The parameter tau is never specialized. The companion
manuscript proves coverage, geometry, all-degree cohomology and exclusion.
This checker is neither a formal proof nor an AS certification.
"""
from __future__ import annotations

import json
import sympy as sp


def main() -> None:
    s, t, U, V, tau = sp.symbols("s t U V tau")
    n, ell = s+tau*t, s-tau*t
    fork = [n*U**2-t**3*U*V, n*s**2*U*V, n*t**2*U*V,
            n**2*(s**3-tau*s**2*t)*V**2,
            n**2*s*t**2*V**2, n**2*t**3*V**2]
    corner = [n*U**2-t**5*V**2, n**2*ell*U*V,
              n*s**4*V**2, n*s**2*t**2*V**2,
              n*s*t**3*V**2, n*t**4*V**2]
    checks = 0

    def check(*expressions) -> None:
        nonlocal checks
        for expression in expressions:
            value = sp.cancel(expression)
            assert value == 0, sp.factor(value)
            checks += 1

    monomials = ([s*U**2, t*U**2]
                 + [s**(3-i)*t**i*U*V for i in range(4)]
                 + [s**(5-i)*t**i*V**2 for i in range(6)])
    coeffs = sp.symbols("c0:12")
    aa = coeffs[0]*s+coeffs[1]*t
    bb = sum(coeffs[2+i]*s**(3-i)*t**i for i in range(4))
    dd = sum(coeffs[6+i]*s**(5-i)*t**i for i in range(6))
    v = {s:-tau, t:1}
    descent = [coeffs[1]-tau*coeffs[0], coeffs[3]-tau*coeffs[2],
               coeffs[7]-tau*coeffs[6]]
    fork_cond = descent + [bb.subs(v)+coeffs[0], dd.subs(v),
                           sp.diff(dd,s).subs(v)]
    corner_cond = descent + [bb.subs(v), sp.diff(bb,s).subs(v),
                             dd.subs(v)+coeffs[0]]
    dimension_minors = {}
    for name, forms, conditions in [("fork",fork,fork_cond),
                                     ("corner",corner,corner_cond)]:
        matrix = sp.Matrix([[sp.Poly(f,s,t,U,V).coeff_monomial(m)
                             for m in monomials] for f in forms])
        constraints = sp.Matrix(conditions).jacobian(coeffs)
        check(*(constraints*matrix.T))
        selected = matrix.rref()[1]
        assert len(selected) == 6
        minor = sp.factor(matrix[:,list(selected)].det())
        selected_conditions = constraints.rref()[1]
        assert len(selected_conditions) == 6
        condition_minor = sp.factor(constraints[:,list(selected_conditions)].det())
        assert minor != 0 and condition_minor != 0
        # Every possible zero is tau=0, which is the forbidden inverse centre.
        assert sp.Poly(minor,tau).terms().__len__() == 1
        assert sp.Poly(condition_minor,tau).terms().__len__() == 1
        checks += 2
        dimension_minors[name] = {"six_sections":str(minor),
                                   "six_conditions":str(condition_minor)}

    sigma, u, eta, beta, zeta = sp.symbols("sigma u eta beta zeta")
    nn, kk = sigma+tau, sigma-tau
    jet = sp.Matrix([[tau**2,1],[-2*tau,0]])
    check(jet.det()-2*tau)
    c, rho, delta, qv = sp.symbols("c rho delta qv")
    eta_new = eta/(c+qv*eta)
    w_new = (rho+delta*eta)*(c+qv*eta)**2
    check(w_new.subs(eta,0)-c**2*rho,
          sp.limit((w_new-c**2*rho)/eta_new,eta,0)
          -(c**3*delta+2*c**2*qv*rho))

    # Fork relations and the invertible change to the third pencil.
    x,y,z,h,p,q = sp.symbols("x y z h p q")
    C1, L, P = y-tau**2*z, h-tau**2*p+tau**3*q, p-tau*q
    Q1 = x*L-C1**2+C1*q-2*tau*z*P
    Q2 = z*L-C1*P
    G = h*q**2-p**3+tau*p**2*q
    sub = dict(zip([x,y,z,h,p,q],fork))
    check(Q1.subs(sub,simultaneous=True),Q2.subs(sub,simultaneous=True),
          G.subs(sub,simultaneous=True),
          C1.subs(sub,simultaneous=True)-n**2*ell*U*V,
          L.subs(sub,simultaneous=True)-n**3*ell**2*V**2,
          P.subs(sub,simultaneous=True)-n**2*ell*t**2*V**2,
          G-(L*q**2-P**3-2*tau*P**2*q))
    A,B,C,D,E,F,a,lam = sp.symbols("A B C D E F a lam")
    canonical = {A:z,B:P,C:L,D:C1,E:x,F:q-C1,a:-2*tau}
    qcan = [B*D-A*C,a*A*B+C*E+D*F]
    check(qcan[0].subs(canonical,simultaneous=True)+Q2,
          qcan[1].subs(canonical,simultaneous=True)-Q1)
    change = sp.Matrix([z,P,L,C1,x,q-C1]).jacobian([x,y,z,h,p,q])
    assert sp.factor(change.det()) in (1,-1)
    checks += 1
    variables = [A,B,C,D,E,F]
    hessian = sp.hessian(qcan[1]+lam*qcan[0],variables)
    check(hessian.det()+a**2)
    quadric_minor = sp.Matrix([[sp.Poly(Qi,x,y,z,h,p,q).coeff_monomial(m)
                                for m in [x*h,z*h]] for Qi in [Q1,Q2]])
    check(quadric_minor.det()-1)

    # Divisor multiplicity on Pi; denominator is a unit at its generic point.
    c1,z0,x0,q0 = sp.symbols("c1 z0 x0 q0")
    denominator = x0*c1-2*tau*z0**2
    local_P = z0*c1*(c1-q0)/denominator
    local_L = c1**2*(c1-q0)/denominator
    local_G = local_L*q0**2-local_P**3-2*tau*local_P**2*q0
    numerator = sp.cancel(local_G*denominator**3)
    poly = sp.Poly(numerator,c1)
    check(*(poly.coeff_monomial(c1**i) for i in range(3)))
    assert poly.coeff_monomial(c1**3) != 0
    checks += 1
    check((C*(F+D)**2-B**3-2*tau*B**2*(F+D)).subs({B:0,C:0,F:0}))

    # Explicit fork charts, including the cusp and the final vertex exceptional.
    fa = [f.subs({s:sigma,t:1,U:u,V:1},simultaneous=True) for f in fork]
    check(fa[0]-(nn*u**2-u),fa[2]-nn*u,fa[5]-nn**2,
          nn*(fa[0]/fa[5])-nn**2*(fa[2]/fa[5])**2+fa[2]/fa[5])
    finite_last = [sp.cancel(f.subs(u,nn**2*zeta)/nn**2) for f in fa]
    check(finite_last[0].subs(sigma,-tau)+zeta,
          finite_last[2].subs(sigma,-tau),finite_last[5]-1)
    fv = [f.subs({s:sigma,t:1,U:1,V:eta},simultaneous=True) for f in fork]
    check(fv[0]-(nn-eta),fv[2]-nn*eta,
          fv[2]-eta*fv[0]-eta**2)
    ss = -tau+eta*(1+eta*beta)
    vertex_last = [sp.cancel(f.subs(sigma,ss)/eta**2) for f in fv]
    xx = sp.cancel(vertex_last[0]/vertex_last[2])
    cc = sp.cancel((vertex_last[1]-tau**2*vertex_last[2])/vertex_last[2])
    check(xx-beta/(1+eta*beta),cc-(ss+tau)*(ss-tau),
          sp.Matrix([xx,cc]).jacobian([beta,eta]).det().subs(eta,0)+2*tau)
    cusp = [f.subs({s:1,U:u,V:1},simultaneous=True) for f in fork]
    zeta_expr = u/(1-tau**2*t**2)
    check(cusp[1]/cusp[3]-zeta_expr,
          cusp[2]/cusp[3]-t**2*zeta_expr,
          cusp[4]/cusp[3]-t**2/(1-tau*t),
          cusp[5]/cusp[3]-t**3/(1-tau*t),
          cusp[0]/cusp[3]-(1-tau**2*t**2)*zeta_expr**2
          +t**3/(1+tau*t)*zeta_expr)
    check(*(sp.diff(g,t).subs(t,0) for g in
            [1-tau**2*t**2,t**3/(1+tau*t),t**2/(1-tau*t),t**3/(1-tau*t)]))
    cusp_a,cusp_b = t**2/(1-tau*t),t**3/(1-tau*t)
    check(cusp_a-tau*cusp_b-t**2,
          cusp_b-tau*cusp_a*(cusp_a-tau*cusp_b)-t**3)

    # Corner complete intersection and the four weak transforms.
    A0,B0,C0,D0 = sp.symbols("A0 B0 C0 D0")
    L0 = A0-2*tau**2*B0+tau**4*D0
    Qcorner = [C0**2-B0*D0,A0*D0-B0**2,
               x*L0-y**2+(C0-tau*D0)*(B0-tau**2*D0)]
    csub = dict(zip([x,y,A0,B0,C0,D0],corner))
    check(*(qq.subs(csub,simultaneous=True) for qq in Qcorner),
          L0.subs(csub,simultaneous=True)-n**3*ell**2*V**2)
    minor = sp.Matrix([[sp.Poly(qq,x,y,A0,B0,C0,D0).coeff_monomial(m)
                        for m in [C0**2,A0*D0,y**2]] for qq in Qcorner])
    check(minor.det()+1)
    base = {A0:sigma**4,B0:sigma**2,C0:sigma,D0:1}
    check(*(qq.subs(base,simultaneous=True) for qq in Qcorner[:2]),
          L0.subs(base,simultaneous=True)-(sigma**2-tau**2)**2,
          (Qcorner[0].subs({A0:1,D0:B0**2})-(C0**2-B0**3)))
    ca = [f.subs({s:sigma,t:1,U:u,V:1},simultaneous=True) for f in corner]
    check(ca[4]/ca[5]-sigma,ca[1]/(nn*kk*ca[5])-u)
    cv = [f.subs({s:sigma,t:1,U:1,V:eta},simultaneous=True) for f in corner]
    check(cv[0]-(nn-eta**2),cv[5]-nn*eta**2,
          cv[5]-eta**2*cv[0]-eta**4)
    z1,z2,z3,z4 = sp.symbols("z1 z2 z3 z4")
    first = [sp.cancel(f.subs(sigma,-tau+eta*z1)/eta) for f in cv]
    second = [sp.cancel(f.subs(z1,eta*z2)/eta) for f in first]
    third = [sp.cancel(f.subs(z2,1+eta*z3)/eta) for f in second]
    fourth = [sp.cancel(f.subs(z3,eta*z4)/eta) for f in third]
    check(first[0]-(z1-eta),second[0]-(z2-1),third[0]-z3,
          fourth[0]-z4,fourth[5].subs(eta,0)-1)
    for sv in [-tau,tau]:
        point = {x:sp.Symbol("xx"),y:0,A0:sv**4,B0:sv**2,C0:sv,D0:1}
        check(*(qq.subs(point,simultaneous=True) for qq in Qcorner))
    for forms, index in [(fork,3),(corner,2)]:
        cusp_values = [f.subs({s:1,t:0}) for f in forms]
        check(cusp_values[0]-U**2,cusp_values[1]-U*V,cusp_values[index]-V**2)
    k = sp.symbols("k",integer=True,nonnegative=True)
    check(4*k**2+10*k+6-(2*k+2)-4*(k+1)**2)
    print(json.dumps({
        "status":"PASS","exact_identity_checks":checks,
        "parameters":"tau != 0; no specialization",
        "full_six_dimensional_spaces":dimension_minors,
        "fork_pencil":"BD-AC, aAB+CE+DF with a=-2*tau",
        "fork_divisor":"G has order 3 on Pi; degree argument is in manuscript",
        "corner":"three independent quadrics; height and integrality are proved in manuscript",
        "Theta_bad_set_bounds":"fork: one point; corner: two intersecting lines",
        "scope":"exact symbolic identities, not formal proof or AS certification"
    },ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
