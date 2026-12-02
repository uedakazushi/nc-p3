#!/usr/bin/env python3
"""Exact identities for general nodal non-two-torsion both-near centres.

2026-12-02 / v1. Run from the repository root with Python and SymPy.
The manuscript proves the geometry, cohomology, and exclusion; these checks
verify algebraic identities, not a formal proof or a new AS example.
"""

from __future__ import annotations

import json
import sympy as sp

from verify_cubic_cone_genus_two_nodal_models import section_matrix, zero
import cubic_cone_genus_two_coefficients as coefficients

t, U, V = coefficients.t, coefficients.U, coefficients.V


def main() -> None:
    r, mu = sp.symbols("r mu", nonzero=True)
    v, w, j = -mu*r, mu/r**2, -r/mu
    n, m, k = t-v, t-w, t-j
    forms = [n*U**2, n*m*k*U*V, t*m*V**2, t**2*m*V**2,
             t**3*m*V**2, (t**4-r)*m*V**2]
    basis = section_matrix(forms)
    zero(basis[:, [1, 5, 8, 9, 10, 11]].det()-1)

    q = sp.symbols("a0:12")
    b = sum(q[2+i]*t**i for i in range(4))
    d = sum(q[6+i]*t**i for i in range(6))
    conditions = sp.Matrix([
        q[0]-mu*r*q[1], q[2]+mu*q[5], q[6]-mu/r*q[11],
        b.subs(t, v), b.subs(t, w), d.subs(t, w),
    ]).jacobian(q)
    zero(*(conditions*basis.T))
    zero(conditions[:, [0, 2, 3, 4, 6, 7]].det()
         +mu**4*(1+r**3)/r**5)

    q0, q1 = sp.symbols("q0 q1")
    translation = q0*(t*t-1/r)+q1*t
    translated_kernel = sp.Poly(sp.expand((t-r)*translation), t)
    zero(translated_kernel.nth(0)-translated_kernel.nth(3))
    zero(sp.Poly(sp.expand(m*k), t).nth(0)+1/r)
    assert sp.Poly(sp.expand(m*k), t).nth(2) == 1

    z, eta, u = sp.symbols("z eta u")
    vertex = [sp.expand(f.subs({t: v+z, U: 1, V: eta})) for f in forms]
    zero(vertex[0]-z, vertex[2]-(v+z)*(v-w+z)*eta**2)
    partner = [sp.expand(f.subs({t: w+z, U: u, V: 1})) for f in forms]
    zero(partner[0]-(w-v+z)*u**2, partner[2]-(w+z)*z)
    for f in vertex:
        zero(f.subs({z: 0, eta: 0}),
             sp.diff(f.subs(z, 0), eta).subs(eta, 0))
    for f in partner:
        zero(f.subs({z: 0, u: 0}),
             sp.diff(f.subs(z, 0), u).subs(u, 0))
    zero(v-w+mu*(1+r**3)/r**2,
         v-j-r*(1-mu**2)/mu,
         w-j-(mu**2+r**3)/(mu*r**2))
    assert sp.gcd_list([t, t*t, t**3, t**4-r]) == 1
    assert coefficients.fibre_coefficients(basis, sp.oo).extract(
        [0, 1, 5], range(3)) == sp.eye(3)
    zero(forms[3]-t*forms[2], n*k*U*forms[2]-t*V*forms[1])

    A, B, C, D, E, F = sp.symbols("A B C D E F")
    ell = sp.Poly(sp.expand(n*m*k*k), t)
    zero(ell.nth(0)+r, ell.nth(4)-1)
    L = F+ell.nth(3)*E+ell.nth(2)*D+ell.nth(1)*C
    quadrics = [C*E-D*D, D*F-E*E+r*C*C, A*L-B*B]
    sub = dict(zip([A, B, C, D, E, F], forms))
    zero(*(q.subs(sub, simultaneous=True) for q in quadrics),
         L.subs(sub, simultaneous=True)-n*m*m*k*k*V*V,
         forms[1]*m*k*V-L.subs(sub, simultaneous=True)*U)
    relation_minor = sp.Matrix([
        [sp.Poly(q, A, B, C, D, E, F).coeff_monomial(h)
         for h in [C*E, D*F, A*F]] for q in quadrics])
    assert relation_minor.det() == 1

    curve = {C: t, D: t*t, E: t**3, F: t**4-r}
    zero(*(q.subs(curve, simultaneous=True) for q in quadrics[:2]))
    affine_node = quadrics[0].subs(D, E*E-r*C*C)
    zero(affine_node-(C*E-(E*E-r*C*C)**2))
    assert sp.Poly(affine_node, C, E).coeff_monomial(C*E) == 1

    av, cv = sp.symbols("av cv")
    for root in [v, j]:
        line = {A: av, B: 0, C: root*cv, D: root**2*cv,
                E: root**3*cv, F: (root**4-r)*cv}
        zero(*(q.subs(line, simultaneous=True) for q in quadrics))
    zero(v*j*(j-v)-r**3*(mu**2-1)/mu)
    local_curve = {C: 1, D: t, E: t*t, F: (t**4-r)/t}
    local_L = sp.cancel(L.subs(local_curve, simultaneous=True))
    zero(local_L-n*m*k*k/t,
         sp.diff(local_L, t).subs(t, w)-(w-v)*(w-j)**2/w,
         quadrics[2].subs(local_curve, simultaneous=True)-(A*local_L-B*B))
    local_A = n*u*u/(t*m)
    local_B = n*k*u/t
    zero(local_A*local_L-local_B*local_B)

    # A permitted rational point on the boundary j=w (mu^2=-r^3).
    boundary = {r: sp.Integer(-4), mu: sp.Integer(8)}
    zero((w-j).subs(boundary),
         (local_L-n*m**3/t).subs(boundary))
    assert (r*mu*(1+r**3)*(mu**2-1)*(mu-r**3)).subs(boundary) != 0
    boundary_basis = basis.subs(boundary)
    assert boundary_basis.rank() == 6
    # The generic branch and this boundary have exactly three quadric relations.
    for params in [{r: sp.Integer(1), mu: sp.Integer(2)}, boundary]:
        values = [sp.expand(f.subs(params)) for f in forms]
        products = [sp.Poly(values[i]*values[h], U, V, t)
                    for i in range(6) for h in range(i, 6)]
        monomials = sorted(set().union(*(set(p.monoms()) for p in products)))
        matrix = sp.Matrix([[p.coeff_monomial(mon) for p in products]
                            for mon in monomials])
        assert matrix.rank() == 18

    a = sp.symbols("a", integer=True, nonnegative=True)
    # Surface intersection calculation and the two-branch conductor subtraction.
    zero((8*a*a+14*a+4-(-6*a-6))/2+1-(4*a*a+10*a+6),
         4*a*a+10*a+6-(2*a+2)-4*(a+1)**2)
    print(json.dumps({
        "status": "PASS",
        "parameters": "r*mu*(1+r^3)*(mu^2-1)!=0; actual both-near windows also require mu!=r^3",
        "retained_boundary": "j=w iff mu^2=-r^3",
        "six_section_minor": "1",
        "condition_minor": "-mu^4*(1+r^3)/r^5",
        "quadrics": ["CE-D^2", "DF-E^2+r*C^2", "A*L-B^2"],
        "L_polynomial_coefficients": [str(sp.factor(ell.nth(i))) for i in range(5)],
        "quadric_relation_sample_ranks": [18, 18],
        "kernel_bad_set_bound": "Gamma_v union Gamma_j, two intersecting lines",
        "Hilbert": "4*(a+1)^2 for every a>=0, by the manuscript conductor proof",
        "scope": "exact identities and two rank samples; scheme geometry and all-input exclusion are proved in the manuscript"
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
