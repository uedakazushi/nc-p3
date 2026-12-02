#!/usr/bin/env python3
"""Uniform common zero of all linear/quadratic vector relations.

2026-12-03 / v2.  At least one residual root is infinity.
The six charts are node (all r) / cusp (r=1), finite root h=0 / h=1
or a double root at infinity (binary multiplier=0, product=1).
Nonzero h reduces to h=1 by the already verified U-scaling.  The scalar
residue equations are imposed.  The standard direction space is fixed.

The original coefficient operators, polynomial kernel identities, a fixed
maximal-minor value and every free coordinate are checked exactly.  Thus
specialisation of a generic frame is NOT presumed complete.  Its
completeness at every allowed geometric parameter follows from the
verified maximal minor and free-coordinate units.  All degree-1 and
degree-2 vector relations vanish at P_a=[1:0:0:0:0].  This is not a claim
about higher-degree relation completeness or unconditional source fibres.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_infinite_root_relations import relations
from cubic_cone_genus_two_ramified_residual_root_support import assert_denominator_supported


def expected_minor(kind, finite_root, degree, parameters, multiplier=1):
    if multiplier == 0:
        if kind == 'node':
            r, lam = parameters
            return (lam**24*r**39*(lam-1)**3*(lam+1)**2 if degree == 1 else
                    lam**117*r**170*(lam-1)**10*(lam+1)**8)
        T, = parameters
        return (32*T**42*(T-1)**3 if degree == 1 else
                -16777216*T**196*(T-1)**10)
    if kind == 'node':
        r, lam = parameters
        if degree == 1:
            return (lam**20*r**42 if finite_root == 0 else lam**24*r**39)*(lam-1)**3*(lam+1)**2
        return (-lam**99*r**178*(lam-1)**10*(lam+1)**8 if finite_root == 0 else
                -2*lam**115*r**172*(lam-1)**9*(lam+1)**7)
    T, = parameters
    if degree == 1:
        return (16*T**14 if finite_root == 0 else 32*T**45)*(T-1)**3
    return (-2097152*T**71*(T-1)**10 if finite_root == 0 else
            16777216*T**209*(T-1)**9)


def verify():
    results = []
    for kind in ('node', 'cusp'):
        for multiplier, finite_root in ((1, 0), (1, 1), (0, 1)):
            row = {'kind': kind, 'binary_multiplier': multiplier, 'binary_product': finite_root,
                   'root_chart': 'double_infinity' if multiplier == 0 else 'one_infinity',
                   'relation_degrees': []}
            for degree in (1, 2):
                result = relations(kind, finite_root, degree, verify_model=True, multiplier=multiplier)
                data, parameters = result['data'], result['parameters']
                cert, frame, matrix = result['certificate'], result['frame'], result['matrix']
                # polynomial_kernel has checked the original operator times
                # the entire frame transpose, not just its selected rows.
                assert cert['rank'] == (16 if degree == 1 else 36)
                assert frame.shape == ((4, 20) if degree == 1 else (24, 60))
                assert matrix.shape == ((4, 4) if degree == 1 else (4, 24))
                expected = expected_minor(kind, finite_root, degree, parameters, multiplier)
                assert s.expand(cert['determinant']-expected) == 0
                assert_denominator_supported(result['denominator'], data['excluded'], parameters)
                assert_denominator_supported(expected, data['excluded'], parameters)
                for coordinate in cert['free_coordinates']:
                    assert coordinate != 0
                    assert_denominator_supported(coordinate, data['excluded'], parameters)
                # An independent original determinant calculation is already
                # part of relations(); its complete selected rows/columns
                # are retained in this reproducible certificate.
                a, b, c, d, e = data['variables']
                point = {a: 1, b: 0, c: 0, d: 0, e: 0}
                assert matrix.subs(point).is_zero_matrix
                assert all(s.Poly(entry, a, b, c, d, e).coeff_monomial(a**degree) == 0
                           for entry in matrix)
                row['relation_degrees'].append({
                    'degree': degree, 'operator_shape': list(result['operator'].shape),
                    'operator_rank': cert['rank'], 'relation_dimension': frame.rows,
                    'original_maximal_minor_rows': cert['rows'],
                    'original_maximal_minor_columns': cert['columns'],
                    'original_maximal_minor': str(s.factor(expected)),
                    'operator_denominator': str(s.factor(result['denominator'])),
                    'free_coordinates': [str(s.factor(q)) for q in cert['free_coordinates']],
                    'all_specialisations_complete': 'PASS',
                    'all_pure_a_coefficients_zero': 'PASS',
                    'common_zero_P_a': 'PASS'})
            results.append(row)
    return {'date': '2026-12-03', 'version': 2,
        'scope': 'at least one residual root infinity; finite nonzero distinct r,tau; scalar gluing; standard ramified pencil',
        'node_domain': 'r!=0, lambda!=0,+/-1, tau=r/lambda^2',
        'cusp_domain': 'r=1, T!=0,1, lambda=(T-1)/(2T)',
        'root_coverage': 'one infinite root: h=0 and h!=0 scaled to h=1; double infinity: binary multiplier=0, product=1',
        'common_point': '[1:0:0:0:0]', 'results': results,
        'window_obstruction': 'An actual centre has L(C) invertible, hence differs from P_a. Every quadratic relation vanishes at P_a, so the actual opposite quadratic matrix vanishes at its projected point, contradicting the span of all ten quadrics.',
        'limits': 'Exact degree-one/two relation spaces and their common zero. No higher-degree completeness or unconditional source-fibre claim.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: complete linear/quadratic relation spaces have the common zero P_a in all six charts.')


if __name__ == '__main__':
    main()
