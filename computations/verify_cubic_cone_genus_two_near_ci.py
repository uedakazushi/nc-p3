#!/usr/bin/env python3
"""Exact identities for a nodal two-torsion infinitely near partner pair.

2026-12-02 / v1. Run from the repository root:
    python computations/verify_cubic_cone_genus_two_near_ci.py

Requires Python 3 and SymPy. Parameters r and rho remain indeterminates.
The geometric proof is in
sections/sectional_seventeen_cubic_cone_genus_two_near_ci.tex.
These checks certify polynomial identities and local coefficients, not the
cohomology, proper-birational descent, or formal proof of the geometric theorem.
"""

from __future__ import annotations

import json

import sympy as sp

from verify_cubic_cone_genus_two_nodal_models import section_matrix, zero
import cubic_cone_genus_two_coefficients as coefficients

t, U, V = coefficients.t, coefficients.U, coefficients.V


def main():
    r, rho = sp.symbols("r rho", nonzero=True)
    w = r**-2
    v, n, m = -r, t+r, t-w
    h = n*m
    forms = [n*U*U, n*h*U*V, t*m*V*(U-rho*V),
             t*h*V*V, t*t*h*V*V, (t**3-1)*h*V*V]
    basis = section_matrix(forms)
    zero(basis[:, [1, 5, 4, 9, 10, 11]].det()-1)

    variables = sp.symbols("a0:12")
    section = sum(a*t**k*U**(2-j)*V**j
                  for a, (j, k) in zip(variables, coefficients.INPUT_KEYS))
    conditions = sp.Matrix([
        variables[0]-r*variables[1], variables[2]+variables[5],
        variables[6]-variables[11]/r,
        section.subs({t: v, U: rho, V: 1}),
        section.subs({t: w, U: 0, V: 1}),
        sp.diff(section, U).subs({t: w, U: 0, V: 1}),
    ]).jacobian(variables)
    zero(*(conditions*basis.T))
    # The general six-section theorem supplies independence of the conditions;
    # this explicit nonzero six-minor checks that assertion in this chart.
    zero(conditions[:, [0, 2, 3, 6, 7, 8]].det()-(1+r**3)/r**5)

    # Two proper centres and the exact (z,u^2) ideal at the near pair.
    affine = sp.Matrix(forms).subs(V, 1)
    at_vertex = sp.Matrix([forms[0], forms[2]]).subs(U, 1)
    zero(at_vertex.jacobian([t, V]).subs({t: v, V: 0}).det()-r*(r+w))
    zero(affine[[2, 3], :].jacobian([t, U]).subs({t: v, U: rho}).det()
         +r*r*(r+w)**2)
    z, u = sp.symbols("z u")
    local = [sp.expand(f.subs({t: w+z, U: u, V: 1})) for f in forms]
    zero(local[0]-(w+r+z)*u*u,
         local[3]-(w+z)*(w+r+z)*z)
    for f in local:
        zero(f.subs(z, 0).subs(u, 0),
             sp.diff(f.subs(z, 0), u).subs(u, 0))
    assert sp.gcd_list([t, t*t, t**3-1]) == 1
    assert coefficients.fibre_coefficients(basis, sp.oo).extract(
        [0, 1, 5], range(3)) == sp.eye(3)
    zero(forms[4]-t*forms[3], (t+r)*U*forms[3]-t*V*forms[1])

    A, B, C, D, E, F = sp.symbols("A B C D E F")
    Z = (A, B, C, D, E, F)
    L = F+(2*r-w)*E+(r*r-2/r)*D
    P, J, alpha = E-w*D, E+r*D, rho/r
    quadrics = [A*L-B*B,
                -A*P+B*C+alpha*B*D-alpha*C*J-alpha**2*r*D*D,
                P*(B+alpha*J)-L*(C+alpha*D)]
    substitution = dict(zip(Z, forms))
    zero(*(q.subs(substitution, simultaneous=True) for q in quadrics))
    G = D**3+D*E*F-E**3
    zero(L*quadrics[1]+P*quadrics[0]+(B-alpha*J)*quadrics[2]-alpha**2*G,
         D*E*L-P*J*J-G)
    relation_minor = sp.Matrix([[sp.Poly(q, *Z).coeff_monomial(a)
                                for a in [A*F, B*C, C*F]] for q in quadrics])
    zero(relation_minor.det()+1)

    zero(L.subs(substitution, simultaneous=True)-(t+r)*h*h*V*V,
         P.subs(substitution, simultaneous=True)-t*(t-w)*h*V*V,
         forms[1]*h*V-U*L.subs(substitution, simultaneous=True),
         forms[2]*h*V-(U-rho*V)*P.subs(substitution, simultaneous=True))

    # At D=1, coordinates (A,B,C,P,L) exhibit exactly the A1 equation AL-B^2.
    p, ell = sp.symbols("p ell")
    change = {D: 1, E: p+w,
              F: ell-(2*r-w)*(p+w)-(r*r-2/r)}
    local_quadrics = sp.Matrix([q.subs(change, simultaneous=True) for q in quadrics])
    y = {A: 0, B: 0, C: -rho/(r+w), p: 0, ell: 0}
    zero(*local_quadrics.subs(y), local_quadrics[0]-(A*ell-B*B))
    jac = local_quadrics[1:, :].jacobian([C, p]).subs(y)
    zero(jac.det()+alpha*alpha*(r+w)**2)

    # The aligned rho=0 boundary has exactly the displayed three scroll minors.
    boundary = [sp.expand(q.subs(rho, 0)) for q in quadrics]
    zero(boundary[0]-(A*L-B*B), boundary[1]-(B*C-A*P),
         boundary[2]-(B*P-L*C))
    for polynomial in [m*n*n, m*t, -n*n*(1-r*r*t), t*(1-r*r*t)]:
        polynomial = sp.Poly(polynomial, t)
        zero(polynomial.coeff_monomial(1)+polynomial.coeff_monomial(t**3))
    # Independent exact degree-two product rank over QQ(r) in this boundary.
    bforms = [sp.expand(f.subs(rho, 0)) for f in forms]
    products = [sp.Poly(bforms[i]*bforms[j], t, U, V)
                for i in range(6) for j in range(i, 6)]
    monomials = sorted(set().union(*(set(q.monoms()) for q in products)))
    product_matrix = sp.Matrix([[q.coeff_monomial(mon) for q in products]
                               for mon in monomials])
    assert product_matrix.to_DM().convert_to(sp.QQ.frac_field(r)).rank() == 18

    print(json.dumps({
        "status": "PASS",
        "parameters": "r != 0, r^3 != -1; rho != 0 for the CI exclusion",
        "geometric_boundary": "r^3 = 1 is forbidden for this near pair by the existing double-centre theorem",
        "six_section_minor": "1",
        "six_condition_minor": "(1+r^3)/r^5",
        "near_base_ideal": "(t-w, (U/V)^2)",
        "local_A1_equation": "A*L-B^2",
        "local_elimination_minor": "-(rho/r)^2*(r+r^(-2))^2",
        "aligned_boundary_quadratic_relation_dimension": 3,
        "scope": "exact identities for the manuscript proof; no formal proof or new AS example"
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
