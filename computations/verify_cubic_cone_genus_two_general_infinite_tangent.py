#!/usr/bin/env python3
"""Primitive coefficient certificates for the full tangent space at P_a.

2026-12-03 / v1.  Uses the canonical general_model, sets g12=1, and
imposes the necessary node determinant / cusp trace without removing
zero diagonal entries.  Both residual infinity+h and double infinity
are retained.  The all-degree conclusion is proved in the accompanying
TeX; this script verifies its finite polynomial and two-jet identities.
Only r, tau and r-tau are inverted.  Requires SymPy and the canonical
cubic_cone_genus_two_ramified_triangular_infinite module on PYTHONPATH.
"""
from __future__ import annotations

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import sympy as sp
import cubic_cone_genus_two_ramified_triangular_infinite as primitive


def normalized_model(kind='node', double=False, verify=True):
    """The stated nontriangular chart; the finite root h is not normalized."""
    original = primitive.general_model(kind, double, verify=verify)
    r, tau, u, v, w = primitive.r, primitive.tau, primitive.u, primitive.v, primitive.w
    substitutions = {primitive.UPPER_RIGHT: sp.Integer(1)}
    if kind == 'node':
        substitutions[v] = u*w-r/tau
    else:
        substitutions[w] = 1/r-1/tau-u
    data = dict(original)
    for key in ('joint_matrix', 'coefficient_frame', 'constraints'):
        data[key] = original[key].subs(substitutions, simultaneous=True).applyfunc(sp.factor)
    for key in ('inputs', 'old_kernel'):
        data[key] = [sp.factor(value.subs(substitutions, simultaneous=True))
                     for value in original[key]]
    data['finite_root'] = None if double else primitive.h
    if verify:
        assert data['joint_matrix'][0, 1] == 1
        if kind == 'node':
            assert sp.factor(data['joint_matrix'].det()-r/tau) == 0
        else:
            assert sp.factor(sp.trace(data['joint_matrix'])-1/r+1/tau) == 0
        assert (data['constraints']*data['coefficient_frame']).applyfunc(sp.factor).is_zero_matrix
        assert data['coefficient_frame'][data['free_columns'], :] == sp.diag(-1, 1, 1, 1, 1)
    return data


def verify_one(kind, double):
    data = normalized_model(kind, double)
    r, tau, t, U, V = primitive.r, primitive.tau, primitive.t, primitive.U, primitive.V
    eps = data['weight']
    nu = 3 if kind == 'node' else 1
    inputs = data['inputs']
    A = tau-t
    assert sp.expand(inputs[0]-A*U**2) == 0
    betas, deltas = [], []
    for g in inputs[1:]:
        polynomial = sp.Poly(g, U, V)
        beta = polynomial.coeff_monomial(U*V)
        delta = sp.cancel(polynomial.coeff_monomial(V**2)/t**eps)
        assert sp.factor(g-beta*U*V-t**eps*delta*V**2) == 0
        assert sp.Poly(beta, t).degree() <= 3
        assert sp.Poly(delta, t).degree() <= 3
        assert sp.factor(beta.subs(t, r)) == 0
        bp, dp = sp.Poly(beta, t), sp.Poly(delta, t)
        joint = data['joint_matrix']
        assert sp.factor(bp.nth(nu)-joint[0, 0]*bp.nth(0)-dp.nth(0)) == 0
        assert sp.factor(dp.nth(nu)-joint[1, 0]*bp.nth(0)-joint[1, 1]*dp.nth(0)) == 0
        betas.append(beta)
        deltas.append(delta)

    # If a linear combination beta_* vanishes identically, the two
    # checked joint equations give delta_0=delta_nu=0.  The remaining
    # delta coefficients are exactly t^eps(c0+c1*t), in either type.
    coefficients = sp.symbols('delta0:4')
    pure = sum(coefficients[i]*t**i for i in range(4)).subs(
        {coefficients[0]: 0, coefficients[nu]: 0})
    assert sp.expand(pure-t**eps*(coefficients[eps]+coefficients[eps+1]*t)) == 0

    # Every quadratic expression in beta_i has a double zero at r.
    for i, j in combinations_with_replacement(range(4), 2):
        product = betas[i]*betas[j]
        assert sp.factor(product.subs(t, r)) == 0
        assert sp.factor(sp.diff(product, t).subs(t, r)) == 0

    # The U^(2N-2)V^2 coefficient is
    # (tau-t)t^(2eps)(c0+c1*t) + Q(beta_1,...,beta_4).
    # Its two jets force c0=c1=0 everywhere in the allowed base chart.
    c0, c1 = sp.symbols('pure_c0 pure_c1')
    expression = A*t**(2*eps)*(c0+c1*t)
    jets = sp.Matrix([expression.subs(t, r), sp.diff(expression, t).subs(t, r)])
    jet_matrix = jets.jacobian((c0, c1))
    jet_determinant = sp.factor(jet_matrix.det())
    expected = (tau-r)**2*r**(4*eps)
    assert sp.factor(jet_determinant-expected) == 0
    return {'kind': kind, 'double_infinite_root': double,
            'joint_matrix': [[str(x) for x in row] for row in data['joint_matrix'].tolist()],
            'finite_other_root': None if double else str(primitive.h),
            'all_parameter_H5_frame': 'PASS: free coefficient minor -1',
            'beta_zero_at_double_centre': 'PASS',
            'pure_V2_joint_implication': 'delta_*=t^eps(c0+c1*t)',
            'quadratic_beta_products_double_zero': 'PASS',
            'two_jet_determinant': str(jet_determinant),
            'domain': 'r*tau*(r-tau)!=0; h and diagonal entries unrestricted',
            'scope': 'Finite identities for the written all-degree tangent-space proof.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = []
    for kind in ('node', 'cusp'):
        for double in (False, True):
            results.append(verify_one(kind, double))
            print(f'PASS: {kind}, double infinity={double}, full tangent coefficient certificates.', flush=True)
    if args.json:
        args.json.write_text(json.dumps({'date': '2026-12-03', 'version': 1,
                                         'models': results}, ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
