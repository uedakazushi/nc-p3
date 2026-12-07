#!/usr/bin/env python3
"""Exact symbolic checks for the alpha=0 central PBW boundary family.

Exact verifier, 2026-12-07. Run from the repository root with
    python computations/verify_central_pbw_boundary_family.py
Reuses the repository's tensor constructor
and gamma map.  It checks identities and representative finite ranks;
the CI/AS argument, completeness of automorphisms, and conjugacy proof
are supplied separately in sections/central_pbw_components.tex.
"""

import json

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_bisymmetric import gamma, permute


def polynomial_tensor(polynomial, variables):
    """Symmetric-tensor representative of a commutative quadratic."""
    result = sp.zeros(len(variables) ** 2, 1)
    polynomial = sp.Poly(polynomial, variables)
    for i, x in enumerate(variables):
        result[len(variables) * i + i] = polynomial.coeff_monomial(x ** 2)
        for j in range(i + 1, len(variables)):
            coefficient = polynomial.coeff_monomial(x * variables[j]) / 2
            result[len(variables) * i + j] = coefficient
            result[len(variables) * j + i] = coefficient
    return result


def relations(s, beta):
    pure = [{((i + 1) % 3, (i + 2) % 3): 1,
             ((i + 2) % 3, (i + 1) % 3): 1,
             (i, i): s, (3, 3): -beta[i]} for i in range(3)]
    return pure, sp.Matrix(16, 6, lambda row, col:
                           (base.L + pure)[col].get(divmod(row, 4), 0))


def check_dual_and_ci_identity():
    s = sp.Symbol("s")
    beta = sp.symbols("beta0:3")
    x = sp.symbols("X0:3")
    t = sp.Symbol("T")
    q = [x[i] ** 2 - s * x[(i + 1) % 3] * x[(i + 2) % 3]
         for i in range(3)]
    qt = t ** 2 - sum(beta[i] * x[(i + 1) % 3] * x[(i + 2) % 3]
                      for i in range(3))
    dual_columns = sp.Matrix.hstack(*(polynomial_tensor(f, (*x, t))
                                     for f in q + [qt]))
    _, original = relations(s, beta)
    f = sp.diag(-1, -1, -1, 1)
    twisted = sp.kronecker_product(sp.eye(4), f) * original
    assert all(sp.expand(a) == 0 for a in twisted.T * dual_columns)
    for column in range(6):
        matrix = sp.Matrix(4, 4, twisted[:, column])
        assert matrix == matrix.T
    assert original.extract([12, 13, 14, 6, 8, 1], range(6)).det() != 0

    a = [v ** 2 for v in x]
    b = [s * x[(i + 1) % 3] * x[(i + 2) % 3] for i in range(3)]
    telescoping = q[0] * a[1] * a[2] + b[0] * q[1] * a[2] + b[0] * b[1] * q[2]
    assert sp.expand(telescoping - (1 - s ** 3) * sp.prod(x) ** 2) == 0
    assert sp.expand((s ** 3 + 2) ** 3 - 27 * s ** 3
                     - (s ** 3 - 1) ** 2 * (s ** 3 + 8)) == 0
    return {"symbolic_dual_pairing_6_by_4": "zero",
            "CI_product_identity": "(1-s^3)*(X0*X1*X2)^2",
            "Hesse_boundary_factorization": "(s^3-1)^2*(s^3+8)"}


def check_fourier():
    zeta = sp.Symbol("zeta")
    modulus = sp.Poly(zeta ** 2 + zeta + 1, zeta)

    def red(expression):
        return sp.Poly(sp.expand(expression), zeta).rem(modulus).as_expr()

    beta = sp.Matrix(sp.symbols("beta0:3"))
    x = sp.Matrix(sp.symbols("X0:3"))
    y = sp.Matrix(sp.symbols("Y0:3"))
    t = sp.Symbol("T")
    fourier = sp.Matrix([[1, 1, 1], [1, zeta, zeta ** 2],
                        [1, zeta ** 2, zeta]])
    conjugate = fourier.subs(zeta, zeta ** 2).applyfunc(red)
    assert (fourier * conjugate).applyfunc(red) == 3 * sp.eye(3)
    assert red(fourier.det() ** 2 + 27) == 0
    ell = fourier * x
    q = sp.Matrix([x[i] ** 2 + 2 * x[(i + 1) % 3] * x[(i + 2) % 3]
                   for i in range(3)])
    assert (sp.Matrix([v ** 2 for v in ell]) - conjugate * q).applyfunc(red) == sp.zeros(3, 1)
    inverse_coordinates = conjugate * y / 3
    qt = t ** 2 - sum(beta[i] * inverse_coordinates[(i + 1) % 3]
                      * inverse_coordinates[(i + 2) % 3] for i in range(3))
    transformed_beta = -fourier * beta / 9
    expected_qt = t ** 2 - sum(transformed_beta[i] * y[(i + 1) % 3]
                               * y[(i + 2) % 3] for i in range(3))
    difference = sp.Poly(red(qt - expected_qt), tuple(y) + (t,))
    remainder = difference.as_expr() - sum(difference.coeff_monomial(v ** 2) * v ** 2 for v in y)
    assert sp.expand(remainder) == 0

    # Check the primal graded map x=F*y, not only a dual congruence.
    _, old = relations(-2, beta)
    _, new = relations(0, transformed_beta)
    linear = sp.diag(fourier, 1)
    change_of_relations = sp.diag(fourier, -3 * conjugate)
    primal = sp.kronecker_product(linear.T, linear.T) * old - new * change_of_relations
    assert primal.applyfunc(red) == sp.zeros(16, 6)

    # The diagonal reduction s=-2*eta is checked with eta=zeta.
    _, eta_old = relations(-2 * zeta, beta)
    reduced_beta = sp.Matrix([beta[0], zeta ** 2 * beta[1], zeta ** 2 * beta[2]])
    _, eta_new = relations(-2, reduced_beta)
    diagonal = sp.diag(zeta, 1, 1, 1)
    relation_scale = sp.diag(zeta, 1, 1, 1, zeta, zeta)
    assert (sp.kronecker_product(diagonal, diagonal) * eta_old
            - eta_new * relation_scale).applyfunc(red) == sp.zeros(16, 6)
    assert (-fourier * sp.ones(3, 1) / 9).applyfunc(red) == sp.Matrix([-sp.Rational(1, 3), 0, 0])
    return {"cyclotomic_arithmetic": "Q[zeta]/(zeta^2+zeta+1)",
            "dual_Fourier_identity": True,
            "primal_graded_relation_identity_16_by_6": True,
            "all_beta_transform": "beta'=-F*beta/9",
            "eta_diagonal_reduction": True}


def check_torus_lifts():
    a, z, u = sp.symbols("a z u", nonzero=True)
    swap12 = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    swap01 = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    first = sp.diag(a, z, 1 / z)
    second = sp.diag(z, z, 1 / z)
    assert swap12 * first * swap12 == sp.diag(a, 1 / z, z)
    assert swap01 * second == second * swap01
    torus_u = sp.diag(1, u, 1 / u)
    assert torus_u * (sp.diag(1, z, 1 / z) * swap12) * torus_u.inv() == sp.diag(1, u ** 2 * z, 1 / (u ** 2 * z)) * swap12
    for beta, generators in [((1, 0, 0), (first, swap12)),
                              ((1, 1, 0), (second, swap01)),
                              ((1, 1, 1), (-sp.eye(3), swap12, swap01))]:
        _, d = relations(0, beta)
        involution = sp.diag(-1, -1, -1, 1)
        relation_matrix = sp.kronecker_product(sp.eye(4), involution) * d
        annihilator = sp.Matrix.hstack(*relation_matrix.T.nullspace())
        for generator in generators:
            lift = sp.diag(generator, 1)
            pairing = annihilator.T * sp.kronecker_product(lift, lift) * relation_matrix
            assert all(sp.simplify(entry) == 0 for entry in pairing)
    return {"full_H_lifts_preserve_relations": True,
            "r1_inversion_and_reflection_conjugation": True,
            "r2_abelian_direct_product": True}


def check_boundary_tensor_ranks():
    result = []
    for s, beta in [(0, (1, 1, 1)), (0, (1, 0, 0)),
                    (0, (1, 1, 0)), (0, (0, 0, 0)), (-2, (1, 1, 1))]:
        pure, relation_matrix = relations(s, beta)
        w = base.potential(pure)
        symmetric = gamma(w)
        for swap in ((1, 0, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2)):
            assert permute(symmetric, swap) == symmetric
        ranks = [base.flatten(w, left, right).rank() for left, right in
                 [((0, 1), (2, 3)), ((1, 2), (3, 0)), ((0, 2), (1, 3))]]
        singles = [base.flatten(w, (i,), tuple(j for j in range(4) if j != i)).rank()
                   for i in range(4)]
        assert ranks == [6, 6, 6] and singles == [4, 4, 4, 4]
        assert relation_matrix.row_join(base.flatten(w, (0, 1), (2, 3))).rank() == 6
        result.append({"s": s, "beta": beta, "pair_ranks": ranks, "singleton_ranks": singles})
    return result


def main():
    result = {"status": "PASS", "arithmetic": "exact rational, symbolic polynomial, cyclotomic",
              "duality_and_CI": check_dual_and_ci_identity(),
              "Fourier": check_fourier(), "stabilizer_lifts": check_torus_lifts(),
              "representative_tensors": check_boundary_tensor_ranks(),
              "scope": "Identities and finite tensor ranks only; AS, completeness, and full conjugacy classification use the separate proof."}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
