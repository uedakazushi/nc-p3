#!/usr/bin/env python3
"""Eight deterministic coefficient witnesses, with independent exact checks.

2026-12-02 / v2.  Run from the repository root:
    python computations/verify_cubic_cone_genus_two_coefficients.py
    python computations/verify_cubic_cone_genus_two_coefficients.py --case node_lambda1_partner1
Use --json PATH to regenerate inputs and compact certificates; no large N
coefficient tables or output files are required for the default verification.

Every sample has a unique symmetric quadratic lift (operator rank 99), ten
independent quadratic entries, and a degree-eight determinant irreducible
over QQ.  A nonzero 16 by 16 minor of its quartic-minor coefficient matrix
violates the necessary bound 15 for twenty marks with bijective cubic
evaluation.  This excludes each sample, not the entire parameter branch.
The open condition is relative to the rank-99 stratum of rank <= 99.

Actual base-locus resolution is checked ONLY for node_lambda1_partner1,
node_flex_chain and node_lambda1_rho2 among the selected four-input systems.
Separately the full
six-section system for node_lambda2_partner2 is checked to be free after its
four blowups, birational, and to have precisely two quadratic relations.
QQ irreducibility alone is not absolute irreducibility.
No valid four-window or AS example is asserted.  The geometric quartic
bound is already proved, for example in the interpolation/closed-condition
paragraph of sections/sectional_seventeen_quartic_elliptic_four_sections.tex.
"""

from __future__ import annotations

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_coefficients as c

CASES = {
    "node_lambda1_partner1": dict(kind="node", parameter=1, r=1,
                                 cluster="proper", second_t=1),
    "node_lambda2_partner2": dict(kind="node", parameter=2, r=1,
                                 cluster="proper", second_t=2),
    "cusp_finite_tau_minus2": dict(kind="cusp", parameter=-2, r=1,
                                   cluster="proper", second_t=1),
    "node_flex_split": dict(kind="node", parameter=2, r=-1, cluster="split"),
    "node_flex_chain": dict(kind="node", parameter=2, r=-1, cluster="chain"),
    "cusp_flex_split": dict(kind="cusp", parameter=1, r=None, cluster="split"),
    "cusp_flex_chain": dict(kind="cusp", parameter=1, r=None, cluster="chain"),
    "node_lambda1_rho2": dict(kind="node", parameter=1, r=1,
                             cluster="proper", second_t=1, vertex_u=2),
}
# Fixed seed 1, primitive positive kernel convention, lexicographic monomials,
# and the explicitly specified minor rows below determine these residues.
EXPECTED_16 = {
    "node_lambda1_partner1": 668519,
    "node_lambda2_partner2": 787084,
    "cusp_finite_tau_minus2": 60957,
    "node_flex_split": 418505,
    "node_flex_chain": 429287,
    "cusp_flex_split": 81515,
    "cusp_flex_chain": 345482,
    "node_lambda1_rho2": 752584,
}
BASE_CHECKED = {"node_lambda1_partner1", "node_flex_chain", "node_lambda1_rho2"}


def monomials(degree, variables=4):
    if variables == 1:
        return [(degree,)]
    return [(i,)+rest for i in range(degree, -1, -1)
            for rest in monomials(degree-i, variables-1)]


def input_expressions(W):
    return [sum(W[i, n]*c.U**(2-j)*c.V**j*c.t**k
                for n, (j, k) in enumerate(c.INPUT_KEYS)) for i in range(4)]


def verify_descent(W, data):
    """Check projective gluing in the old ruling coordinate, by substitution."""
    F = sp.Matrix(input_expressions(W))
    r, parameter = data["r"], data["parameter"]
    if data["kind"] == "node":
        leading = c.fibre_coefficients(W, sp.oo)
        F_infinity = leading*sp.Matrix([(-r*c.U)**2, -r*c.U*c.V, c.V**2])
        difference = F.subs(c.t, 0)-parameter*F_infinity
        assert leading.rank() == 3
    else:
        derivative = F.diff(c.t).subs(c.t, 0)
        if r is not None:
            derivative += c.U/r*F.subs(c.t, 0).diff(c.U)
        difference = derivative-parameter*F.subs(c.t, 0)
    assert all(sp.expand(q) == 0 for q in difference)
    assert c.fibre_coefficients(W, 0).rank() == 3
    qprime = c.fibre_coefficients(W, sp.oo if r is None else r)[:, 0]
    assert any(qprime)


def quartic_certificate(N, name):
    """Reconstruct all 2-minors independently of the coefficient operator."""
    polynomials, metadata, seen = [], [], set()
    for a, b in combinations(range(4), 2):
        for d, e in combinations(range(4), 2):
            raw = sp.Poly(sp.expand(N[a, d]*N[b, e]-N[a, e]*N[b, d]), *c.X,
                          domain=sp.ZZ)
            if raw.is_zero:
                continue
            content, polynomial = raw.primitive()
            if polynomial.LC() < 0:
                content, polynomial = -content, -polynomial
            if polynomial.as_expr() in seen:
                continue
            seen.add(polynomial.as_expr())
            polynomials.append(polynomial)
            metadata.append({"matrix_rows": [a, b], "matrix_columns": [d, e],
                             "dividing_content": int(content)})
    mon4 = monomials(4)
    coefficients = sp.Matrix([[int(q.coeff_monomial(m)) for m in mon4]
                              for q in polynomials])
    rows = list(range(12))+([13, 15, 16, 17] if name.endswith("chain")
                           else [13, 14, 15, 16])
    columns = ([4, 5, 7, 1, 2, 6, 10, 11, 12, 13, 14, 15, 16, 17, 0, 8]
               if name == "node_lambda1_rho2" else list(range(16)))
    square = coefficients.extract(rows, columns)
    # Full integer determinant is independent of modular elimination.
    determinant = int(square.det(method="domain-ge")) % c.PRIME
    assert determinant == EXPECTED_16[name] != 0
    assert c.determinant_mod(square) == determinant
    # Rebuild each selected minor directly as a determinant, using its metadata.
    for index in rows:
        item = metadata[index]
        raw = N.extract(item["matrix_rows"], item["matrix_columns"]).det()
        normalized = sp.Poly(sp.expand(raw/item["dividing_content"]), *c.X, domain=sp.ZZ)
        assert normalized == polynomials[index]
    rank_mod = len(c.modular_pivots(coefficients)[0])
    assert rank_mod == 19
    return {"prime": c.PRIME, "size": 16, "row_indices": rows,
            "column_indices": columns, "column_monomials": [mon4[i] for i in columns],
            "selected_minors": [metadata[i] for i in rows],
            "determinant_mod_prime": determinant,
            "distinct_nonzero_primitive_minors": len(polynomials),
            "quartic_coefficient_rank_mod_prime": rank_mod,
            "conclusion": "quartic span over QQ >= 16; twenty-mark condition impossible"}


def verify_proper_base_locus(W, vertex_u=0):
    """Complete affine/projective cover and reduced local ideals for four points."""
    t, U, V = c.t, c.U, c.V
    F = sp.Matrix(input_expressions(W))
    v_chart = sp.groebner(list(F.subs(V, 1)), U, t, domain=sp.QQ)
    u_chart = sp.groebner(list(F.subs(U, 1)), V, t, domain=sp.QQ)
    if vertex_u == 0:
        expected_v = [U**2-U, U*(t-1), t**2-1]
        expected_u = [V-(t+1)/2, t**2-1]
    elif vertex_u == 2:
        expected_v = [U**2-U+t-1, U*t-U-2*t+2, t**2-1]
        expected_u = [4*V**2-2*V-t-1, V*t+V-t-1, t**2-1]
    else:
        raise ValueError("Only the two specified proper witnesses are checked.")
    assert v_chart == sp.groebner(expected_v, U, t, domain=sp.QQ)
    assert u_chart == sp.groebner(expected_u, V, t, domain=sp.QQ)
    for q, u in [(-1, sp.oo), (-1, vertex_u), (1, 0), (1, 1)]:
        local = F.subs(U, 1) if u == sp.oo else F.subs(V, 1)
        variable, value = (V, 0) if u == sp.oo else (U, u)
        point = {t: q, variable: value}
        assert local.subs(point) == sp.zeros(4, 1)
        assert local.jacobian([t, variable]).subs(point).rank() == 2
    assert c.fibre_coefficients(W, sp.oo).rank() == 3
    return {"scope": "exactly four proper reduced base points; one simple blowup each resolves",
            "V1_groebner": [str(q.as_expr()) for q in v_chart.polys],
            "U1_groebner": [str(q.as_expr()) for q in u_chart.polys],
            "four_local_jacobian_ranks": [2]*4, "infinity_coefficient_rank": 3}


def verify_chain_base_locus(W, data):
    """Only one length-four cluster; verify its successive simple centres."""
    t, U, V = c.t, c.U, c.V
    w, z, z1, z2, z3 = sp.symbols("w z z1 z2 z3")
    v, mu, nu = data["vertex"], data["mu"], data["nu"]
    F = sp.Matrix(input_expressions(W))
    u_chart = sp.groebner(list(F.subs({U: 1, V: w})), t, w, domain=sp.QQ)
    v_chart = sp.groebner(list(F.subs(V, 1)), t, U, domain=sp.QQ)
    expected = sp.groebner([t-v-w**2/mu+nu*w**3/mu**3, w**4], t, w, domain=sp.QQ)
    assert u_chart == expected and [q.as_expr() for q in v_chart.polys] == [1]
    assert c.fibre_coefficients(W, sp.oo).rank() == 3

    def strict_transform(polynomials, substitution, divisor, variables):
        return sp.Matrix([sp.Poly(sp.cancel(q.subs(substitution)/divisor), *variables,
                                  domain=sp.QQ).as_expr() for q in polynomials])

    local = F.subs({t: v+z, U: 1, V: w})
    first = strict_transform(local, {z: w*z1}, w, (w, z1))
    second = strict_transform(first, {w: z1*z2}, z1, (z1, z2))
    third = strict_transform(second, {z2: mu+z1*z3}, z1, (z1, z3))
    for transformed, exceptional, variable, centre in [
            (first, w, z1, 0), (second, z1, z2, mu), (third, z1, z3, nu)]:
        common = sp.Poly(sp.gcd_list(list(transformed.subs(exceptional, 0))), variable).monic()
        assert common.as_expr() == variable-centre
    assert third.subs({z1: 0, z3: nu}) == sp.zeros(4, 1)
    assert third.jacobian([z1, z3]).subs({z1: 0, z3: nu}).rank() == 2
    return {"scope": "one length-four cluster; four specified simple blowups resolve",
            "U1_groebner": [str(q.as_expr()) for q in u_chart.polys],
            "V1_groebner": [str(q.as_expr()) for q in v_chart.polys],
            "successive_exceptional_base_values": ["0", str(mu), str(nu)],
            "last_centre_jacobian_rank": 2, "infinity_coefficient_rank": 3}


def verify_nonsegre_two_quadrics():
    """The full six-section space, independent of the selected four-input W."""
    t, U, V = c.t, c.U, c.V
    z = [(t+2)*U**2-2*t*U*V, (t+2)*U**2-t**2*U*V,
         3*(t+2)*U**2+(4-2*t**3)*U*V,
         -t*(t**2-4)*V**2, -t**2*(t**2-4)*V**2,
         (t**2-4)*(2*t**3+8*t-1)*V**2]
    basis, constraints, _, data = c.cluster_space(
        kind="node", parameter=2, r=1, cluster="proper", second_t=2)
    explicit = sp.Matrix([[sp.Poly(p, t, U, V).coeff_monomial(t**k*U**(2-j)*V**j)
                           for j, k in c.INPUT_KEYS] for p in z])
    assert explicit == basis and data["picard_compatible"]
    assert constraints*basis.T == sp.zeros(constraints.rows, 6)
    # The last three sections vanish only when V=0 or t=+-2.
    assert sp.gcd_list([-t, -t**2, 2*t**3+8*t-1]) == 1
    assert [sp.expand(p.subs(t, -2)) for p in z[:3]] == [4*U*V, -4*U*V, 20*U*V]
    assert [sp.factor(p.subs(t, 2)) for p in z[:3]] == [4*U*(U-V), 4*U*(U-V), 12*U*(U-V)]
    assert z[0].subs(V, 0) == (t+2)*U**2
    for value, infinity, root in [(-2, True, 0), (-2, False, 0),
                                  (2, False, 0), (2, False, 1)]:
        variable = V if infinity else U
        local = sp.Matrix([p.subs(U, 1) if infinity else p.subs(V, 1) for p in z])
        point = {t: value, variable: root}
        assert local.subs(point) == sp.zeros(6, 1)
        assert local.jacobian([t, variable]).subs(point).rank() == 2
    leading = sp.Matrix([[sp.Poly(p, t, U, V).coeff_monomial(t**(1+2*j)*U**(2-j)*V**j)
                          for j in range(3)] for p in z])
    assert leading.rank() == 3
    assert sp.expand(z[4]-t*z[3]) == 0
    assert sp.expand(U*z[3]+(t+2)*V*(z[0]-z[1])) == 0

    pairs = list(combinations_with_replacement(range(6), 2))
    keys = [(j, k) for j in range(5) for k in range(3+2*j)]
    products = [sp.Poly(sp.expand(z[i]*z[j]), t, U, V) for i, j in pairs]
    matrix = sp.Matrix([[p.coeff_monomial(t**k*U**(4-j)*V**j)
                         for p in products] for j, k in keys])
    rows = [0, 4, 3, 9, 10, 8, 11, 12, 17, 18, 16, 19, 15, 26, 27, 25, 28, 29, 24]
    columns = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 14, 15, 16, 17, 18, 19, 20]
    residue = c.determinant_mod(matrix.extract(rows, columns))
    assert residue == 486987
    relations = sp.Matrix([
        [16, -8, -8, -16, 2, -2, 1, 2, -4, -6, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0],
        [16, -8, -8, -3, 2, 0, 1, 2, -20, 0, -2, 1, 0, -2, 0, 0, 0, 0, 0, 0, 0],
    ])
    assert relations.rank() == 2 and matrix*relations.T == sp.zeros(35, 2)
    Z = sp.symbols("z0:6")
    quadrics = [sum(relations[r, k]*Z[i]*Z[j] for k, (i, j) in enumerate(pairs))
                for r in range(2)]
    for q in quadrics:
        assert sp.Poly(sp.expand(q.subs(dict(zip(Z, z)), simultaneous=True)), t, U, V).is_zero
    A, B = [sp.hessian(q, Z)/2 for q in quadrics]
    a, b = sp.symbols("a b")
    assert sp.factor((a*A+b*B).det()) == -sp.Rational(9, 4)*(a-b)**4*(a+b)**2
    assert (A+B).rank() == (A-B).rank() == 4
    line = sp.Matrix([[1, 0], [-1, 0], [5, 0], [0, -2], [0, 1], [0, 21]])
    assert line.rank() == 2 and (A+B)*line == sp.zeros(6, 2)
    line_point = line*sp.Matrix([a, b])
    assert all(sp.expand(q.subs(dict(zip(Z, line_point)), simultaneous=True)) == 0 for q in quadrics)
    return {"scope": "full descended six-section space, not the selected four-input system",
            "multiplication_shape": [35, 21], "rank_over_QQ": 19,
            "minor_rows": rows, "minor_columns": columns,
            "prime": c.PRIME, "determinant_mod_prime": residue,
            "quadratic_relations": [str(q) for q in quadrics],
            "base_locus": "four simple proper centres; one blowup each resolves",
            "rational_inverse": "t=z4/z3, U/V=-(t+2)*(z0-z1)/z3",
            "pencil_determinant": "-9/4*(a-b)^4*(a+b)^2", "singular_member_ranks": [4, 4],
            "kernel_of_sum_columns": line.tolist(),
            "not_asserted": "a twenty-mark window or AS existence"}


def verify_case(name):
    basis, constraints, kappa, data = c.cluster_space(**CASES[name])
    assert basis.rows == 6 and data["picard_compatible"]
    W = c.choose_input(basis, seed=1)
    assert constraints*W.T == sp.zeros(constraints.rows, 4)
    verify_descent(W, data)
    x = [c.input_section(W.row(i)) for i in range(4)]
    operator = c.coefficient_operator(x, kappa)
    assert operator.shape == (216, 100)
    assert operator == c.direct_operator(W, kappa)
    kernel, rank_certificate = c.exact_kernel(operator)
    assert rank_certificate["rank"] == 99 and len(kernel) == 1
    if name == "node_lambda1_rho2":
        assert rank_certificate["determinant_mod_prime"] == 885074
    vector = kernel[0]
    N = c.matrix_polynomial(vector)
    # A separate whole-matrix substitution also checks the recovered lift.
    direct = N.subs(dict(zip(c.X, input_expressions(W))), simultaneous=True)*sp.Matrix(
        [c.expression(q, 1) for q in kappa])
    assert all(sp.Poly(sp.expand(q), c.t, c.U, c.V, domain=sp.QQ).is_zero for q in direct)
    full_quadratic_determinant = sp.Matrix(10, 10, vector).det(method="domain-ge")
    assert full_quadratic_determinant != 0
    determinant = sp.Poly(N.det(method="domain-ge"), *c.X, domain=sp.QQ)
    assert not determinant.is_zero and determinant.total_degree() == 8
    _, factors = determinant.factor_list()
    factor_degrees = [[q.total_degree(), multiplicity] for q, multiplicity in factors]
    assert factor_degrees == [[8, 1]]
    quartic = quartic_certificate(N, name)
    if name == "node_lambda1_partner1":
        base = verify_proper_base_locus(W)
    elif name == "node_lambda1_rho2":
        base = verify_proper_base_locus(W, vertex_u=2)
    elif name == "node_flex_chain":
        base = verify_chain_base_locus(W, data)
    else:
        base = {"scope": "not checked; no base-point-freeness assertion for this sample"}
    vertex_input = W[:, c.INPUT_KEYS.index((0, 1))]
    vertex_rank = N.subs(dict(zip(c.X, vertex_input))).rank()
    result = {"case": name, "seed": 1, "chart_and_cluster": data, "space_dimension": 6,
            "W": W.tolist(), "operator_shape": [216, 100],
            "all_100_columns_directly_checked": True,
            "operator_rank_certificate": rank_certificate,
            "rational_kernel_dimension": 1, "direct_kernel_substitution_zero": True,
            "quadratic_coefficient_rank": 10, "determinant_factor_degrees_over_QQ": factor_degrees,
            "quartic_certificate": quartic, "common_input_rank": int(vertex_rank),
            "base_locus_verification": base}
    if name == "node_lambda2_partner2":
        result["full_six_section_counterexample"] = verify_nonsegre_two_quadrics()
    return result


def json_scalar(value):
    if isinstance(value, sp.Integer):
        return int(value)
    if isinstance(value, sp.Basic):
        return str(value)
    raise TypeError(type(value).__name__)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", choices=list(CASES), action="append", help="repeat to select samples")
    parser.add_argument("--json", type=Path, help="optional regenerated inputs and compact certificates")
    args = parser.parse_args()
    results = []
    for name in args.case or CASES:
        result = verify_case(name)
        results.append(result)
        r = result["operator_rank_certificate"]
        q = result["quartic_certificate"]
        print(f"PASS {name}: rank=99, det99 mod {c.PRIME}={r['determinant_mod_prime']}; "
              f"quadrics=10, det factors over QQ=[(8,1)], det16={q['determinant_mod_prime']}; "
              f"resolved base locus={'checked' if name in BASE_CHECKED else 'not checked'}", flush=True)
        if "full_six_section_counterexample" in result:
            print("PASS full six-section counterexample: multiplication rank=19, det19=486987, "
                  "two quadratic relations, four resolved proper centres, rational inverse, singular pencil.",
                  flush=True)
    if args.json:
        args.json.write_text(json.dumps({"version": 1, "prime": c.PRIME, "samples": results},
                                       default=json_scalar, ensure_ascii=False, indent=2)+"\n")
    print(f"SCOPE: {len(results)} selected finite samples and their quartic obstruction; "
          "no branch-wide exclusion or AS certification.")


if __name__ == "__main__":
    main()
