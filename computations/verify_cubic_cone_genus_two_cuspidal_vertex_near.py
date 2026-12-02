#!/usr/bin/env python3
"""Exact checks for the two cuspidal nonflex vertex-near configurations.

2026-12-02 / v1. Geometry, all-degree cohomology and exclusion are proved
in the companion manuscript. This is not a formal proof or AS certification.
"""
from __future__ import annotations

import json
import sympy as sp


def main() -> None:
    s, t, U, V, r, alpha, eps = sp.symbols("s t U V r alpha eps")
    n, m, ell = r*s+(alpha-2)*t, r*s+(alpha+1)*t, r*s-alpha*t
    h = [r*s**4-s**3*t, s*s*t*t, s*t**3, t**4]
    forms = [n*U*(U-eps*t*t*V), m*n*ell*U*V] + [m*q*V*V for q in h]
    checks = 0

    def check(*values) -> None:
        nonlocal checks
        for value in values:
            assert sp.cancel(sp.expand(value)) == 0, sp.factor(value)
            checks += 1

    # Coefficients of degree 1, 3, 5 in s,t, grouped by U^2,UV,V^2.
    basis_monomials = ([s*U*U, t*U*U]
                       + [s**(3-i)*t**i*U*V for i in range(4)]
                       + [s**(5-i)*t**i*V*V for i in range(6)])
    basis = sp.Matrix([[sp.Poly(f, s, t, U, V).coeff_monomial(q)
                        for q in basis_monomials] for f in forms])
    check(basis[:, [0, 2, 6, 8, 9, 10]].det()-r**9)
    q = sp.symbols("q0:12")
    qa = q[0]*s+q[1]*t
    qb = sum(q[2+i]*s**(3-i)*t**i for i in range(4))
    qd = sum(q[6+i]*s**(5-i)*t**i for i in range(6))
    v = {s: 2-alpha, t: r}
    w = {s: -alpha-1, t: r}
    conditions = sp.Matrix([
        r*q[1]-(alpha-2)*q[0], r*q[3]-(alpha-1)*q[2],
        r*q[7]-alpha*q[6], qb.subs(v, simultaneous=True),
        (qb+eps*t*t*qa).subs(w, simultaneous=True),
        qd.subs(w, simultaneous=True),
    ]).jacobian(q)
    check(*(conditions*basis.T))
    condition_minor = sp.factor(conditions[:, [1, 3, 4, 5, 7, 11]].det())
    assert condition_minor in [3*r**13, -3*r**13]
    checks += 1

    check((t-r*s)*(r*s*s+s*t)-(s*t*t-r*r*s**3),
          (t-r*s)*t*t-(t**3-r*s*t*t),
          m*ell-r*(r*s*s+s*t)+alpha*(alpha+1)*t*t)
    x, y, A, B, C, D = sp.symbols("x y A B C D")
    L = (r**3*A+r**2*(-2*alpha**2+alpha-2)*B
         +r*alpha*(alpha+4)*C+alpha**2*(alpha-2)*(alpha+1)*D)
    J = r*r*B-2*r*C+alpha*(2-alpha)*D
    quadrics = [C*C-B*D, A*D-r*B*B+B*C, x*L-y*y+eps*y*J]
    sub = dict(zip([x, y, A, B, C, D], forms))
    check(*(p.subs(sub, simultaneous=True) for p in quadrics),
          L.subs(sub, simultaneous=True)-m*m*n*ell*ell*V*V,
          J.subs(sub, simultaneous=True)-m*n*ell*t*t*V*V)
    check(*(p.subs(dict(zip([A,B,C,D],h)), simultaneous=True)
            for p in quadrics[:2]))
    qminor = sp.Matrix([[sp.Poly(p,x,y,A,B,C,D).coeff_monomial(q)
                        for q in [C*C,A*D,y*y]] for p in quadrics])
    check(qminor.det()+1)

    sigma, u, eta, zeta = sp.symbols("sigma u eta zeta")
    nn, mm, kk = r*sigma+alpha-2, r*sigma+alpha+1, r*sigma-alpha
    curve = {A:r*sigma**4-sigma**3, B:sigma*sigma, C:sigma, D:1}
    check(*(p.subs(curve, simultaneous=True) for p in quadrics[:2]),
          L.subs(curve, simultaneous=True)-mm*nn*kk*kk,
          J.subs(curve, simultaneous=True)-nn*kk)
    xx, yy = nn*u*(u-eps)/mm, nn*kk*u
    check(xx*mm*nn*kk*kk-yy*yy+eps*yy*nn*kk,
          yy-nn*kk*u)
    node_equation = quadrics[0].subs(D, r*B*B-B*C)
    check(node_equation-(C*C-r*B**3+B*B*C))

    sv, sw, sj = (2-alpha)/r, -(alpha+1)/r, alpha/r
    check(mm.subs(sigma,sv)-3, nn.subs(sigma,sw)+3,
          kk.subs(sigma,sw)+2*alpha+1,
          sp.diff(mm*nn*kk*kk,sigma).subs(sigma,sw)
          +3*r*(2*alpha+1)**2,
          (nn*kk).subs(sigma,sw)-3*(2*alpha+1),
          sv-sj-2*(1-alpha)/r)
    for rr in [sv,sj]:
        point = {x:sp.Symbol('xx'),y:0,A:r*rr**4-rr**3,
                 B:rr*rr,C:rr,D:1}
        check(*(p.subs(point, simultaneous=True) for p in quadrics))

    # Uniform local formulas also include all centres at infinity.
    vert = [f.subs({s:sigma,t:1,U:1,V:eta}, simultaneous=True) for f in forms]
    check(vert[0]-nn*(1-eps*eta),vert[-1]-mm*eta*eta)
    affine = [f.subs({s:sigma,t:1,U:u,V:1}, simultaneous=True) for f in forms]
    check(affine[0]-nn*u*(u-eps),affine[-1]-mm)
    cusp = [f.subs({s:1,t:0}, simultaneous=True) for f in forms]
    check(cusp[0]-r*U*U,cusp[1]-r**3*U*V,cusp[2]-r*r*V*V)
    for root in [0,1]:
        expression = sp.cancel(xx.subs({eps:1,u:root+mm*zeta}, simultaneous=True))
        exceptional = sp.cancel(expression).subs(sigma,sw)
        check(exceptional+3*(2*root-1)*zeta)

    # Infinite v,w,j and the coincident j=w are all permitted boundaries.
    boundary = {"v_infinity":sp.Integer(2),"w_infinity":sp.Integer(-1),
                "j_infinity":sp.Integer(0),"j_equals_w":sp.Rational(-1,2)}
    sample_ranks = {}
    for name, aval in {"generic":sp.Integer(3),**boundary}.items():
        for evalue in [0,1]:
            values = [sp.expand(f.subs({r:2,alpha:aval,eps:evalue,s:1}))
                      for f in forms]
            products = [sp.Poly(values[i]*values[j], U,V,t)
                        for i in range(6) for j in range(i,6)]
            mons = sorted(set().union(*(set(p.monoms()) for p in products)))
            mat = sp.Matrix([[p.coeff_monomial(mon) for p in products] for mon in mons])
            rank = mat.rank()
            assert rank==18, (name,evalue,rank)
            sample_ranks[f"{name}_eps{evalue}"] = rank
    check((sv).subs(alpha,2),sw.subs(alpha,-1),sj.subs(alpha,0),
          (sw-sj).subs(alpha,sp.Rational(-1,2)))
    a=sp.symbols("a",integer=True,nonnegative=True)
    check(4*a*a+10*a+6-(2*a+2)-4*(a+1)**2)
    print(json.dumps({
        "status":"PASS","symbolic_identity_checks":checks,
        "six_section_minor":"r^9","condition_minor":str(condition_minor),
        "parameters":"r != 0, alpha != 1; eps=0 actual windows also require alpha != -2",
        "boundaries":"alpha=2,-1,0,-1/2 retained",
        "quadric_product_sample_ranks":sample_ranks,
        "kernel_bad_set_bound":"two intersecting lines Gamma_v and Gamma_j",
        "Hilbert":"4(a+1)^2 for all a>=0, by cuspidal conductor proof",
        "scope":"exact identities and ten exact rank samples; geometry is in the manuscript"
    },ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
