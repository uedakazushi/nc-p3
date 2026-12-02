#!/usr/bin/env python3
"""Exact symbolic checks for the two general marked nodal proper families.

2026-12-02 / v1320.  Run from the repository root:
    python computations/verify_cubic_cone_genus_two_nodal_models.py

Requires Python 3 and SymPy.  Uses the shared F2 coordinates and coefficient
conventions; it does not implement another 216 by 100 operator or read scratch
files.  All model checks retain r and the second parameter as indeterminates.
No fixed-r model is used to infer coverage.

The proofs, including the geometric steps not certified by symbolic algebra,
are in sections/sectional_seventeen_cubic_cone_genus_two_nodal_pencil.tex,
..._nodal_ci.tex and ..._ci_projection.tex.  The checks support the two-quadric
pencil and its Weil-divisor identities, the three-quadric complete intersection,
the off-line charts, the intersection arithmetic for Theta, and the universal
three-element fibre algebra.  They are not formal proofs of cohomology or
normality and do not assert an AS example.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_coefficients as coefficients

t, U, V = coefficients.t, coefficients.U, coefficients.V


def zero(*expressions):
    for expression in expressions:
        assert sp.cancel(expression) == 0, sp.factor(expression)


def section_matrix(forms):
    """Independent SymPy extraction in the shared twelve-section convention."""
    matrix = sp.Matrix([
        [sp.Poly(form, t, U, V).coeff_monomial(t**k*U**(2-j)*V**j)
         for j, k in coefficients.INPUT_KEYS] for form in forms])
    for i, form in enumerate(forms):
        zero(form-sum(matrix[i, n]*t**k*U**(2-j)*V**j
                      for n, (j, k) in enumerate(coefficients.INPUT_KEYS)))
    return matrix


def node_conditions(r, lam, centres):
    """Symbolic conditions via substitution, independent of QQ-nullspace code."""
    variables = sp.symbols("a0:12")
    section = sum(a*t**k*U**(2-j)*V**j
                  for a, (j, k) in zip(variables, coefficients.INPUT_KEYS))
    equations = [variables[0]-lam*r*r*variables[1],
                 variables[2]+lam*r*variables[5],
                 variables[6]-lam*variables[11]]
    equations += [section.subs({t: q, U: u, V: 1}) for q, u in centres]
    return sp.Matrix(equations).jacobian(variables)


def base_minor(forms, indices, parameter, root, infinity=False):
    local = sp.Matrix([forms[i] for i in indices]).subs(U if infinity else V, 1)
    variable = V if infinity else U
    point = {t: parameter, variable: root}
    zero(*local.subs(point))
    return local.jacobian([t, variable]).subs(point).det()


def verify_pencil_and_divisors():
    r, mu = sp.symbols("r mu", nonzero=True)
    c = 1+r**3
    v, w = -mu*r, mu/r**2
    m, n, s = t-w, t-v, t*t+w*t+r*r
    j = -r/mu
    theta = (mu*mu-(mu*mu+1)*r**3)/r**2
    k = theta/mu
    forms = [n*U**2-c*t*U*V, t*m*U*V, m*s*U*V,
             t*m*n*V**2, t*t*m*n*V**2, (1-mu*t**3)*m*n*V**2]
    basis = section_matrix(forms)
    conditions = node_conditions(r, mu/r, [(v, 0), (w, 0), (w, 1)])
    zero(*(conditions*basis.T))
    zero(basis[:, [1, 4, 5, 9, 10, 11]].det()+mu)
    zero(conditions[:, [0, 2, 3, 6, 7, 8]].det()-mu**4*c/r**5)
    evaluation = sp.Matrix([[v*v-1/r, v], [w*w-1/r, w]])
    zero(evaluation.det()-mu*c*(mu*mu-1)/r**3)

    # Base support, four simple local ideals, infinity, and the rational inverse.
    assert sp.gcd_list([t, t*t, 1-mu*t**3]) == 1
    zero(forms[0].subs(t, v)+c*v*U*V)
    zero(forms[0].subs(t, w)-(w-v)*U*(U-V))
    zero(forms[0].subs(V, 0)-(t-v)*U**2)
    zero(base_minor(forms, [0, 1], v, 0, True)-v*(v-w))
    zero(base_minor(forms, [0, 3], v, 0)-c*v*v*(v-w))
    zero(base_minor(forms, [0, 3], w, 0)-w*(w-v)**2)
    zero(base_minor(forms, [0, 3], w, 1)+w*(w-v)**2)
    leading = coefficients.fibre_coefficients(basis, sp.oo)
    zero(leading.extract([0, 2, 5], range(3)).det()+mu)
    zero(forms[4]-t*forms[3], U*forms[3]-(t-v)*V*forms[1])

    # The two stages of the U-degree proof of exactly two relations.
    E = -m*(t-j)**2
    EX = c*(1-2*r**3)/(mu*r*r)*t+c*(mu**-2-1)*t*t
    EY = -c*mu**-2*t
    homogeneous = 1-mu*r*r*t
    zero(s-k*t-n*(t-j), w*j*j-1/mu)
    zero(t*EX+s*EY-c*t*E/m)
    zero(t*(-s*homogeneous)+s*(t*homogeneous))
    for polynomial in [E, EX, EY, -s*homogeneous, t*homogeneous]:
        polynomial = sp.Poly(polynomial, t)
        zero(polynomial.coeff_monomial(t**3)+mu*polynomial.coeff_monomial(1))

    x, y, z, p, q, h = sp.symbols("x y z p q h")
    Z = (x, y, z, p, q, h)
    Ep = (2*mu*mu/r-r*r)*p+(mu**3/r**2-2*mu*r)*q+mu*h
    QA = (x*Ep+(mu*z-theta*y)**2+c*mu*(1-2*r**3)/r**2*y*p
          +c*(1-mu*mu)*y*q-c*z*p)
    L1 = mu*(r**6-1)/r**2*p+(mu*mu-1)*q-r*r*h
    L2 = p-mu*r*r*q
    QB = y*L1+z*L2
    substitution = dict(zip(Z, forms))
    zero(QA.subs(substitution, simultaneous=True),
         QB.subs(substitution, simultaneous=True))
    AA, AB = sp.hessian(QA, Z)/2, sp.hessian(QB, Z)/2
    AF = AA+AB
    a, b = sp.symbols("a b")
    crossing = (a*AA+b*AB)[:3, 3:]
    zero(-crossing.det()**2+c**4*mu**2*(mu*mu-1)**2*a*a*(a-b)**4/64)
    assert (a*AA+b*AB)[3:, 3:] == sp.zeros(3)
    e0 = sp.Matrix([1, 0, 0, 0, 0, 0])
    f0 = sp.Matrix([0, 0, 0, mu*r**4, r*r, mu*mu*r**6-1])
    ep = sp.Matrix([r*r, mu, theta, 0, 0, 0])
    fp = sp.Matrix([0, 0, 0, -mu*r, r*r, mu*mu+r**3])
    K, T = sp.Matrix.hstack(e0, f0), sp.Matrix.hstack(ep, fp)
    zero(*(AB*K), *(AF*T), *(T.T*AB*T))
    zero(2*(e0.T*AF*f0)[0]-c*c*mu*(mu*mu-1))
    zero(AF.extract([0, 2], [3, 5]).det()-mu*r**3/4)
    # A uniform rank-two crossing minor also gives rank(G)=4.
    zero(AB.extract([1, 2], [3, 5]).det()-r*r/4)

    # Cubics and the components of the two Weil divisors.
    C0 = p**3-mu*q**3-p*q*h
    C1 = p*q*z-y*(q*q+w*p*q+r*r*p*p)
    zero(C0.subs(substitution, simultaneous=True),
         C1.subs(substitution, simultaneous=True), p*q*QB-L2*C1-r*r*y*C0)
    for point in [f0, fp]:
        zero(C0.subs(dict(zip(Z, point)), simultaneous=True))
    for plane in [sp.Matrix.hstack(e0, ep, fp), sp.Matrix.hstack(f0, ep, fp)]:
        zero(*(plane.T*AA*plane), *(plane.T*AB*plane))
    ell = L1+k*L2
    h_on_ell = sp.solve(ell, h)[0]
    zero((QA-Ep*(x-r*r*y/mu)).subs(z, k*y).subs(h, h_on_ell))
    bottom = sp.Matrix([ell, Ep]).jacobian([p, q, h])
    zero(bottom[:, [0, 2]].det()-r*c*(mu*mu-1))
    zero(*(bottom*fp[3:, :]))
    QA_on = QA.subs({q: t*p, h: p*(1/t-mu*t*t), z: s*y/t}, simultaneous=True)
    bracket = n*n*y*y-m*p*t*x-c*p*t*y
    zero(QA_on-mu*mu*(t-j)**2*bracket/t**2)
    zero(n.subs(t, j)-r*(mu*mu-1)/mu)
    zero((p-mu*r*r*q).subs({p: fp[3], q: fp[4]})+mu*r*c)

    # Q is a rank-three quadric cone, uniformly on the permitted parameter set.
    beta = sp.symbols("beta")
    cone = sp.expand(QA.subs({p: beta*f0[3], q: beta*f0[4], h: beta*f0[5]}))
    A0 = c*c*mu*(mu*mu-1)
    linear = sp.cancel((cone-A0*x*beta-(mu*z-theta*y)**2)/beta)
    zero(cone.subs(x, x-linear/A0)-A0*x*beta-(mu*z-theta*y)**2)
    cone_matrix = sp.hessian(cone, (x, beta, y, z))/2
    zero(cone_matrix.det(),
         cone_matrix.extract([0, 1, 3], [0, 1, 3]).det()+A0*A0*mu*mu/4)
    # The local non-Cartier argument uses the node ce+df and the two independent
    # linear generators (c,d); normality and the divisor-class implication are
    # proved in the text, not inferred from a numerical local computation.
    aa, bb, cc, dd, ee, ff = sp.symbols("a b c0 d e f")
    normal_forms = [aa*bb+cc*dd, cc*ee+dd*ff]
    zero(normal_forms[0].subs({aa: 1, bb: -cc*dd}))
    assert sp.Poly(normal_forms[1], cc, dd, ee, ff).total_degree() == 2
    assert sp.Matrix([cc, dd]).jacobian([cc, dd, ee, ff]).rank() == 2
    return {"status": "PASS", "parameters": "r*mu*(1+r^3)*(mu^2-1) != 0",
            "evaluation_minor": "mu*(1+r^3)*(mu^2-1)/r^3",
            "six_section_minor": "-mu", "six_condition_minor": "mu^4*(1+r^3)/r^5",
            "pencil_determinant": "-(1+r^3)^4*mu^2*(mu^2-1)^2*a^2*(a-b)^4/64",
            "F_crossing_minor": "mu*r^3/4", "G_crossing_minor": "r^2/4",
            "divisor_identities": ["div(C0)=X+Q+2*Pi", "div(ell)=Q+Pi+Pi_prime"],
            "scope": "symbolic identities for the geometric proofs, including non-Cartier local equations"}


def verify_ci_and_theta():
    r, rho = sp.symbols("r rho")
    w = r**-2
    h = (t+r)*(t-w)
    forms = [(t+r)*U*(U-r*r*t*V), (t+r)*h*U*V,
             t*(t-w)*V*(U-rho*V), t*h*V**2, t*t*h*V**2, (t**3-1)*h*V**2]
    basis = section_matrix(forms)
    conditions = node_conditions(r, 1/r, [(-r, rho), (w, 0), (w, 1)])
    zero(*(conditions*basis.T), basis[:, [1, 5, 4, 9, 10, 11]].det()-1)
    zero(conditions[:, [0, 2, 3, 6, 7, 8]].det()-(1+r**3)/r**5)
    assert sp.gcd_list([t, t*t, t**3-1]) == 1
    zero(forms[2].subs(t, -r)-r*(r+w)*V*(U-rho*V))
    zero(forms[0].subs(t, w)-(r+w)*U*(U-V))
    zero(forms[0].subs(V, 0)-(t+r)*U**2)
    zero(base_minor(forms, [0, 2], -r, 0, True)-r*(r+w))
    zero(base_minor(forms, [2, 3], -r, rho)+r*r*(r+w)**2)
    zero(base_minor(forms, [0, 3], w, 0)-w*(r+w)**2)
    zero(base_minor(forms, [0, 3], w, 1)+w*(r+w)**2)
    assert coefficients.fibre_coefficients(basis, sp.oo).extract([0, 1, 5], range(3)) == sp.eye(3)
    zero(forms[4]-t*forms[3], (t+r)*U*forms[3]-t*V*forms[1])
    # Every descended translation has the required two-point proportionality.
    q0, q1 = sp.symbols("q0 q1")
    translation = q0*h+q1*t
    zero(translation.subs(t, -r)+r**3*translation.subs(t, w))

    A, B, C, D, E, F = sp.symbols("A B C D E F")
    Z = (A, B, C, D, E, F)
    L, P, J = F+(2*r-w)*E+(r*r-2/r)*D, E-w*D, E+r*D
    alpha = rho/r
    sigma = alpha*(alpha+r*r)
    quadrics = [A*L-B*B+r*r*B*J,
                -A*P+B*C+alpha*B*D-(alpha+r*r)*C*J-sigma*r*D*D,
                P*(B+alpha*J)-L*(C+alpha*D)]
    substitution = dict(zip(Z, forms))
    zero(*(q.subs(substitution, simultaneous=True) for q in quadrics))
    G = D**3+D*E*F-E**3
    zero(L*quadrics[1]+P*quadrics[0]+(B-(alpha+r*r)*J)*quadrics[2]-sigma*G,
         D*E*L-P*J*J-G)
    assert sp.gcd(D*E, D**3-E**3) == 1
    relation_minor = sp.Matrix([[sp.Poly(q, *Z).coeff_monomial(m)
                                for m in [A*F, B*C, C*F]] for q in quadrics])
    assert relation_minor.det() == -1
    at_L_zero = {F: -(2*r-w)*E-(r*r-2/r)*D}
    zero(quadrics[0].subs(at_L_zero)-B*(r*r*J-B),
         quadrics[2].subs(at_L_zero)-P*(B+alpha*J))
    zero((P*(B+alpha*J)).subs(B, 0)-alpha*P*J,
         (P*(B+alpha*J)).subs(B, r*r*J)-(alpha+r*r)*P*J)

    # Exact chart formulae behind bar S -> D being an isomorphism off Gamma.
    L_pull, P_pull = (g.subs(substitution, simultaneous=True) for g in [L, P])
    zero(L_pull-(t+r)*h*h*V**2, P_pull-t*(t-w)*h*V**2,
         forms[1]*h*V-U*L_pull, forms[2]*h*V-(U-rho*V)*P_pull)
    jacobian = sp.Matrix(quadrics).jacobian([B, C, F])
    for root in [0, 1]:
        point = {D: 1, E: w, F: w*w-r*r,
                 B: root*r*r*(r+w), C: (root-rho)/(r+w)}
        zero(*(q.subs(point) for q in quadrics),
             jacobian.det().subs(point)-(1-2*root)*sigma*(r+w))
    eta, slope = sp.symbols("eta slope")
    exceptional = [sp.cancel(q.subs({t: -r+eta*slope, U: 1, V: eta})/eta)
                   for q in forms]
    zero(*(q.subs(eta, 0)-value for q, value in
           zip(exceptional, [slope, 0, r*(r+w), 0, 0, 0])))

    # Intersection arithmetic in the two H1 inductions and the conductor exact
    # sequence.  Their geometric exactness is a proof obligation in the text.
    pairing = sp.diag(2, 0, -1, -1, -1, -1)
    pairing[0, 1] = pairing[1, 0] = 1
    H = sp.Matrix([2, 1, -1, -1, -1, -1])
    kernel_line = sp.Matrix([1, 1, 0, 0, 0, 0])
    canonical = sp.Matrix([-2, 0, 1, 1, 1, 1])
    fibre = sp.Matrix([0, 1, 0, 0, 0, 0])
    vertex = sp.Matrix([1, -2, -1, 0, 0, 0])
    auxiliary = sp.Matrix([0, 1, 1, 0, 0, 0])
    def intersection(a, b):
        return (a.T*pairing*b)[0]
    assert intersection(H, H) == 8 and intersection(H, canonical) == -6
    assert intersection(H, kernel_line) == 7 and intersection(H, auxiliary) == 3
    assert intersection(H, vertex) == 0
    assert intersection(kernel_line-2*fibre, vertex) == -1
    assert kernel_line-2*fibre == vertex+auxiliary
    n = sp.symbols("n", integer=True)
    Ln = n*H+kernel_line
    chi = 1+intersection(Ln, Ln-canonical)/2
    zero(chi-(4*n*n+10*n+6), chi-chi.subs(n, n-1)-8*n-6,
         chi-(2*n+2)-4*(n+1)**2)
    return {"status": "PASS", "parameters": "r*(1+r^3) != 0; all rho",
            "complete_intersection_and_off_line_scope": "rho != 0,-r^3",
            "basis_minor": 1, "condition_minor": "(1+r^3)/r^5",
            "cubic_identity_factor": "rho*(rho+r^3)/r^2",
            "exceptional_line_jacobians": "+/- rho*(rho+r^3)*(r+r^-2)/r^2",
            "theta_hilbert_function": "4*(n+1)^2",
            "scope": "coefficient, chart and intersection identities; cohomology proved in the manuscript"}


def verify_fibre_associativity():
    a, b, c, d, e, f, g, h, i = sp.symbols("a b c d e f g h i")
    Mu = sp.Matrix([[0, c, f], [1, a, d], [0, b, e]])
    Mv = sp.Matrix([[0, f, i], [0, d, g], [1, e, h]])
    q1, q2, q3 = f+d*e-b*g, b*d+e*e-c-a*e-b*h, i+a*g+d*h-d*d-g*e
    expected = sp.Matrix([[0, (e-a)*q1-d*q2-b*q3, (h-d)*q1-g*q2-e*q3],
                          [0, q1, q3], [0, q2, -q1]])
    zero(*(Mu*Mv-Mv*Mu-expected))
    return {"status": "PASS", "scope": "universal three-element fibre algebra",
            "nonzero_quadric_step": "proved by the dimension contradiction in the manuscript"}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--json", type=Path, help="optional compact verification report")
    args = parser.parse_args()
    result = {}
    for name, verification in [("general_nodal_pencil_and_divisors", verify_pencil_and_divisors),
                               ("general_nodal_ci_and_theta", verify_ci_and_theta),
                               ("universal_fibre_associativity", verify_fibre_associativity)]:
        result[name] = verification()
        print(f"PASS {name}", flush=True)
    if args.json:
        args.json.write_text(json.dumps({"version": "v1320", "results": result}, indent=2)+"\n")
    print("SCOPE: exact rational-function identities for the stated general marked nodal models; "
          "geometric normality, cohomology and twenty-mark exclusion are proved in the manuscript.")


if __name__ == "__main__":
    main()
