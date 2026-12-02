#!/usr/bin/env python3
"""Exact identities for the two nodal vertex-near centre configurations.

2026-12-02 / v1. Run from the repository root:
    python computations/verify_cubic_cone_genus_two_vertex_near_ci.py

Parameters r and epsilon remain indeterminates in all identities. Epsilon=1
means a proper partner pair, epsilon=0 an infinitely near partner pair.
This supports the geometric manuscript proof; it is not a formal proof of
normality, cohomology, or the absence of AS windows.
"""

from __future__ import annotations

import json

import sympy as sp

from verify_cubic_cone_genus_two_nodal_models import section_matrix, zero
import cubic_cone_genus_two_coefficients as coefficients

t, U, V = coefficients.t, coefficients.U, coefficients.V


def main():
    r = sp.symbols("r", nonzero=True)
    epsilon = sp.symbols("epsilon")
    w, v = r**-2, -r
    n, m = t+r, t-w
    forms = [n*U*(U-epsilon*r*r*t*V), n*n*m*U*V,
             t*m*V*V, t*t*m*V*V, t**3*m*V*V, (t**4-r)*m*V*V]
    basis = section_matrix(forms)
    zero(basis[:, [1, 5, 8, 9, 10, 11]].det()-1)

    variables = sp.symbols("a0:12")
    b = sum(variables[2+i]*t**i for i in range(4))
    d = sum(variables[6+i]*t**i for i in range(6))
    conditions = sp.Matrix([
        variables[0]-r*variables[1], variables[2]+variables[5],
        variables[6]-variables[11]/r, b.subs(t, v), d.subs(t, w),
        b.subs(t, w)+epsilon*(w+r)*variables[1],
    ]).jacobian(variables)
    zero(*(conditions*basis.T))
    zero(conditions[:, [0, 2, 3, 4, 6, 7]].det()-(1+r**3)/r**5)

    # Both nodal translations preserve the kernel chart, and their w evaluation
    # is nonzero: t(w)=w. Thus the stated centre normalization covers both types.
    h = n*m
    q0, q1 = sp.symbols("q0 q1")
    translation = q0*h+q1*t
    translated_kernel = sp.Poly(sp.expand((t-r)*translation), t)
    zero(translated_kernel.coeff_monomial(1)-translated_kernel.coeff_monomial(t**3))

    # Exact local ideals and simple proper partner points.
    z, eta, u = sp.symbols("z eta u")
    at_vertex = [sp.expand(f.subs({t: v+z, U: 1, V: eta})) for f in forms]
    zero(at_vertex[0]-z*(1-epsilon*r*r*(v+z)*eta),
         at_vertex[2]-(v+z)*(v-w+z)*eta*eta)
    for f in at_vertex:
        zero(f.subs(z, 0).subs(eta, 0),
             sp.diff(f.subs(z, 0), eta).subs(eta, 0))
    at_partner = [sp.expand(f.subs({t: w+z, U: u, V: 1, epsilon: 0})) for f in forms]
    zero(at_partner[0]-(w+r+z)*u*u,
         at_partner[2]-(w+z)*z)
    for f in at_partner:
        zero(f.subs(z, 0).subs(u, 0),
             sp.diff(f.subs(z, 0), u).subs(u, 0))
    proper = sp.Matrix([forms[0], forms[2]]).subs({V: 1, epsilon: 1})
    zero(proper.jacobian([t, U]).subs({t: w, U: 0}).det()-w*(w+r),
         proper.jacobian([t, U]).subs({t: w, U: 1}).det()+w*(w+r))
    assert sp.gcd_list([t, t*t, t**3, t**4-r]) == 1
    assert coefficients.fibre_coefficients(basis, sp.oo).extract(
        [0, 1, 5], range(3)) == sp.eye(3)
    zero(forms[3]-t*forms[2], n*n*U*forms[2]-t*V*forms[1])

    A, B, C, D, E, F = sp.symbols("A B C D E F")
    Z = (A, B, C, D, E, F)
    L = F+(3*r-w)*E+(3*r*r-3/r)*D+(r**3-3)*C
    J = E+2*r*D+r*r*C
    quadrics = [C*E-D*D, D*F-E*E+r*C*C,
                A*L-B*B+epsilon*r*r*B*J]
    substitution = dict(zip(Z, forms))
    zero(*(q.subs(substitution, simultaneous=True) for q in quadrics),
         L.subs(substitution, simultaneous=True)-n**3*m*m*V*V,
         J.subs(substitution, simultaneous=True)-t*n*n*m*V*V)
    # The three quadrics are linearly independent over the full parameter field.
    monomials = [C*E, D*F, A*F]
    relation_minor = sp.Matrix([[sp.Poly(q, *Z).coeff_monomial(mon)
                                for mon in monomials] for q in quadrics])
    assert relation_minor.det() == 1

    # The base curve is a nodal quartic with the same normalization parameter.
    curve = {C: t, D: t*t, E: t**3, F: t**4-r}
    zero(quadrics[0].subs(curve, simultaneous=True),
         quadrics[1].subs(curve, simultaneous=True))
    affine_node = quadrics[0].subs(D, E*E-r*C*C)
    zero(affine_node-(C*E-(E*E-r*C*C)**2))
    assert sp.Poly(affine_node, C, E).coeff_monomial(C*E) == 1
    assert sp.Poly(affine_node, C, E).coeff_monomial(C*C) == 0
    assert sp.Poly(affine_node, C, E).coeff_monomial(E*E) == 0

    # The exceptional line Gamma and both partner charts.
    a, c = sp.symbols("a c")
    gamma = {A: a, B: 0, C: c, D: -r*c, E: r*r*c, F: (1-r**3)*c}
    zero(*(q.subs(gamma, simultaneous=True) for q in quadrics))
    affine_curve = {C: 1, D: t, E: t*t, F: (t**4-r)/t}
    local_L = sp.cancel(L.subs(affine_curve, simultaneous=True))
    local_J = sp.cancel(J.subs(affine_curve, simultaneous=True))
    zero(local_L-n**3*m/t, local_J-n*n,
         sp.diff(local_L, t).subs(t, w)-(w+r)**3/w)
    local_equation = quadrics[2].subs(affine_curve, simultaneous=True)
    for root, sign in [(0, 1), (r*r*(w+r)**2, -1)]:
        zero(sp.diff(local_equation, B).subs({t: w, B: root, epsilon: 1})
             -sign*r*r*(w+r)**2)
    zero(local_equation.subs(epsilon, 0)-(A*local_L-B*B))

    print(json.dumps({
        "status": "PASS",
        "parameters": "r != 0, r^3 != -1; epsilon=1 or 0",
        "centre_exception": "r^3=1 retained for epsilon=1, forbidden only for epsilon=0 in standard-window geometry",
        "six_section_minor": "1",
        "six_condition_minor": "(1+r^3)/r^5",
        "base_quartic": ["C*E-D^2", "D*F-E^2+r*C^2"],
        "third_quadric": "A*L-B^2+epsilon*r^2*B*J",
        "vertex_near_base_ideal": "(t+r, (V/U)^2)",
        "partner_near_local_equation": "A*ell-B^2",
        "scope": "exact identities supporting all non-flex two-torsion 2+2 centre exclusions; no formal proof or AS example"
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
