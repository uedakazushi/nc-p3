#!/usr/bin/env python3
"""Exact uniform exclusion of both fixed-data scalar joint-gluing lines.

2026-12-02 / v1.  Requires Python 3, SymPy and python-flint.  Reuses the
scalar relation certificate and the Jordan polynomial-minor engine.  The
new compact data contain low-degree polar frames and annihilators, plus
one explicitly checked node residual replacement.  No scratch cache or
expanded determinant is an input.  The projected 84-by-21/28 minor map
and a 34-by-3 linear lift map replace the full 280-by-55/66 minor map.

All polynomial identities and selected determinant gcds are exact.
Special fibres are recomputed from their full kernels or excluded by the
intrinsic module-duality checker; the generic kernel is never substituted
at a rank jump.  This concerns two fixed-geometric-data scalar lines,
not arbitrary scalar gluing strata or the full AS classification.
"""
from __future__ import annotations

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_coefficients as c
import verify_cubic_cone_genus_two_joint_polar_scalar as scalar
import verify_cubic_cone_genus_two_joint_polar_special as special
import verify_cubic_cone_genus_two_joint_jordan as jordan
from cubic_cone_genus_two_scalar_projection import check_projected_support

L = scalar.LAM
DATA = Path(__file__).with_name('cubic_cone_genus_two_joint_scalar_uniform_data.json')


def support_bound(matrix, name, rank, allowed, trials=10):
    """Certify rank >= rank outside the zero set of allowed.

    Upper bounds are supplied by identities in check_family.  A rational
    factor caused only by the first minor choices is removed by choosing
    another full minor at that exact root.  Every determinant is then
    reconstructed with the proved polynomial degree bound.
    """
    gcd, certificate = jordan.rank_gcd(matrix, rank, trials=trials)
    radical = s.Poly(gcd, L).sqf_part().monic().as_expr()
    if s.rem(allowed, radical, L) != 0:
        units, reduced, _, _, _ = jordan.reduce_units(matrix)
        for factor, _ in s.factor_list(radical, L)[1]:
            p = s.Poly(factor, L)
            if p.degree() != 1:
                continue
            value = -p.nth(0)/p.nth(1)
            if allowed.subs(L, value) == 0:
                continue
            rows, columns = c.modular_pivots(reduced.subs(L, value))
            assert units+len(rows) == rank, (name, value, 'unlisted rank drop')
            determinant = jordan.interpolated_det(reduced.extract(rows, columns))
            gcd = s.Poly(s.gcd(gcd, determinant), L).monic().as_expr()
            certificate['minors'].append({
                'rows': rows, 'columns': columns,
                'pivot_specialization': str(value),
                'determinant_coefficients': [str(q) for q in s.Poly(determinant, L).all_coeffs()]})
        radical = s.Poly(gcd, L).sqf_part().monic().as_expr()
    assert s.rem(allowed, radical, L) == 0, (name, s.factor(gcd), allowed)
    print(name, 'rank >=', rank, '; minor gcd', s.factor(gcd), flush=True)
    return gcd, {'matrix': name, 'rank_lower_bound': rank,
                 'selected_minor_gcd': str(s.factor(gcd)), 'certificate': certificate}


def check_family(kind, basic, data):
    _, W, sections, kappa, E = scalar.input_chart(kind)
    B, A = scalar.operators(sections, kappa)
    linear = s.Matrix(scalar.decode(basic['linear_basis'], 20))
    residual = s.Matrix(scalar.decode(basic['residual_basis'], 150))
    if 'residual_override' in data:
        override = data['residual_override']
        replacement = jordan.load_matrix(override['row'])
        assert kind == 'node' and override['row_index'] == 0
        assert replacement.shape == (1, 150)
        residual[0, :] = replacement
    assert linear.shape == (4, 20) and residual.shape == (8, 150)
    products = [scalar.symmetric_product(list(linear.row(i)), list(linear.row(j)), i == j)
                for i, j in combinations_with_replacement(range(4), 2)]
    Q = s.Matrix(products).col_join(residual).T
    jordan.zero_product(B, linear.T)
    jordan.zero_product(A, Q)
    reports = []
    factors = []

    def bound(matrix, name, rank, allowed, trials=10):
        g, report = support_bound(matrix, kind+':'+name, rank, s.sympify(allowed), trials)
        factors.append(g)
        reports.append(report)

    bound(W, 'input-frame', 5, 1)
    bound(E, 'negative-section-plane', 2, 1)
    bound(linear, 'linear-kernel-frame', 4, 1)
    bound(B, 'linear-operator', 16, 1)
    qframe = L*(L-1)*(L-2) if kind == 'node' else L*(2*L+3)
    bound(Q, 'quadratic-kernel-frame', 18, qframe)
    qa = L*(4*L+1) if kind == 'node' else L*(L+2)
    bound(A, 'quadratic-operator', 132, qa)
    # On the intersection of these opens, AQ=0 and the 18 independent
    # columns of Q give the matching upper bound and identify the full K.

    D = s.zeros(50, 16)
    for i, (a, b) in enumerate(c.PAIRS):
        for j in range(5):
            for u in range(4):
                for w in range(4):
                    D[5*i+j, 4*u+w] = ((linear[w, 5*b+j] if a == u else 0)
                                                +(linear[w, 5*a+j] if b == u else 0))
    T = jordan.load_matrix(data['polar_annihilator'])
    assert T.shape == (34, 50)
    jordan.zero_product(T, D)
    product_hessians = s.Matrix.hstack(*(scalar.hessian(q) for q in products))
    jordan.zero_product(T, product_hessians)
    bound(D, 'derivative-image', 16, L-1 if kind == 'node' else L, trials=30)
    bound(T, 'polar-annihilator-frame', 34, L*(L-1) if kind == 'node' else 1)
    R = s.Matrix.hstack(*(scalar.hessian(list(residual.row(i))) for i in range(8)))
    Z = jordan.dm(T).matmul(jordan.dm(R)).to_Matrix()
    frame = jordan.load_matrix(data['polar_frame'])
    d = 10 if kind == 'node' else 11
    assert frame.shape == (d, 40) and Z.shape == (34, 40)
    jordan.zero_product(Z, frame.T)
    bound(frame, 'polar-kernel-frame', d, L-1 if kind == 'node' else 1)
    zp = (L*(L-1)*(2*L+1)*(4*L+1) if kind == 'node'
          else L*(L+2)*(2*L+5))
    bound(Z, 'polar-operator', 40-d, zp)
    # Z frame^t=0 and the frame rank give the matching upper bound.

    ZE = jordan.dm(Z).matmul(jordan.dm(s.kronecker_product(s.eye(8), E.T))).to_Matrix()
    J = scalar.exact_polynomial_kernel(ZE)
    assert J.shape == (4, 16)
    assert len(c.modular_pivots(J.subs(L, 3))[0]) == 4
    jordan.zero_product(ZE, J.T)
    # The four generically independent polynomial columns make all 13-minors
    # vanish identically.  Thus rank(ZE)<=12 at every specialization.
    ep = L*(L-1)*(L-2)*(L+1)*(4*L+1) if kind == 'node' else L*(L+2)
    bound(ZE, 'E-supported-polar-operator', 12, ep)
    projected = check_projected_support(kind, Z, frame, E)
    extra = s.sympify(projected['additional_exception_polynomial'].replace('lambda', 'lam'),
                     locals={'lam': L})
    factors.append(extra)
    total = s.Poly(s.prod(factors), L).sqf_part().monic().as_expr()
    expected = (L*(L-2)*(L-1)*(L+1)*(2*L-1)*(2*L+1)*(4*L+1)
                *(49*L-47)*(2*L**2-1) if kind == 'node'
                else L*(L+2)*(2*L-1)*(2*L+3)*(2*L+5)*(4*L-1))
    assert s.rem(expected, total, L) == 0, (kind, s.factor(total))
    jump = s.Rational(-1, 4) if kind == 'node' else s.Integer(-2)
    assert scalar.rational_kernel(A.subs(L, jump)).rows == 19
    print(kind, 'open support exclusion; exceptional polynomial:', s.factor(total), flush=True)
    return {'kind': kind, 'exception_polynomial': str(s.factor(total)),
            'quadratic_kernel_dimension': 18, 'polar_kernel_dimension': d,
            'E_supported_dimension': 4, 'matrix_rank_certificates': reports,
            'projected_support': projected, 'quadratic_kernel_jump': str(jump),
            'quadratic_kernel_dimension_at_jump': 19,
            'node_residual_replacement_applied': kind == 'node'}


def check_rational_fibres(kind):
    values = ([1, -1, 2, s.Rational(1, 2), s.Rational(-1, 2),
               s.Rational(-1, 4), s.Rational(47, 49)] if kind == 'node'
              else [0, -2, s.Rational(-3, 2), s.Rational(-5, 2),
                    s.Rational(1, 2), s.Rational(1, 4)])
    duality_values = ([s.Rational(-1, 2)] if kind == 'node'
                     else [s.Rational(-5, 2), s.Rational(1, 4)])
    result = []
    for value in values:
        if value in duality_values:
            from verify_cubic_cone_genus_two_joint_projection_duality import analyze
            answer = analyze(kind, [value, 0, 0, value], name='scalar_'+str(value))
            assert answer['constant_symmetrizer_dimension'] == 0
            result.append({'parameter': str(value), 'criterion': 'intrinsic module duality',
                           'symmetrizer_dimension': 0})
            print(kind, value, 'PASS intrinsic module duality', flush=True)
        else:
            answer = special.analyze(kind, [value, 0, 0, value], 'scalar_'+str(value))
            result.append({'parameter': str(value), 'criterion': answer['support_criterion'],
                           'quadratic_dimension': answer['quadratic_dimension'],
                           'polar_dimension': answer['tensor_kernel_dimension']})
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--kind', choices=('node', 'cusp', 'all'), default='all')
    ap.add_argument('--opens-only', action='store_true',
                    help='Verify only the polynomial opens; do not claim whole-line exclusion.')
    ap.add_argument('--json', type=Path)
    args = ap.parse_args()
    basic = json.loads(scalar.DATA.read_text())['data']
    data = json.loads(DATA.read_text())
    assert data['version'] == 1
    results = []
    for kind in (('node', 'cusp') if args.kind == 'all' else (args.kind,)):
        report = check_family(kind, basic[kind], data['families'][kind])
        if not args.opens_only:
            report['rational_fibres'] = check_rational_fibres(kind)
            if kind == 'node':
                from verify_cubic_cone_genus_two_joint_projection_duality import analyze_quadratic_scalar_node
                report['quadratic_fibres'] = analyze_quadratic_scalar_node()
                print('node: PASS both roots of 2*lambda^2-1 by intrinsic duality and conjugation', flush=True)
            report['conclusion'] = 'Every admissible parameter of this fixed-data scalar line is excluded from the stated actual-window branch.'
        results.append(report)
    if args.json:
        args.json.write_text(json.dumps({'version': 1, 'date': '2026-12-02',
                                        'results': results}, indent=2, default=str)+'\n')
    print('PASS: scalar polynomial-open certificates' if args.opens_only else
          'PASS: uniform exclusions of the requested fixed-data scalar gluing lines', flush=True)


if __name__ == '__main__':
    main()
