#!/usr/bin/env python3
"""Uniform source support on the one-cubic cusp residual-root branch.

2026-12-03 / v1.  T!=0,1, m=2J+1!=0, rho=(T-1)(5T+1)!=0.
Rebuilds the original 4 linear and 24 quadratic relation columns, proves
the six-component linear rank cover by exact coefficient identities, and
restricts original mixed minors to obtain two lines plus at most three
points.  All denominator-zero fibres left by the coefficient certificates
are checked with J symbolic.  No numerical sampling, cache, or generic
Groebner basis is used as a substitute for these special-fibre checks.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_residual_root_relations import (
    relations, verify_cusp_source_bound,
)
from cubic_cone_genus_two_ramified_residual_root_support import (
    assert_denominator_supported, cubic_support_memberships,
    homogeneous_membership, mixed_minors_ring,
)


def support_targets(variables, tau, J):
    A, b, c, d, E = variables
    n = tau**2
    m, j = 2*J+1, J*(J+1)
    kappa = 1/tau
    nu = (tau-1)*(2*tau+1)/tau**2
    beta = 3*(tau+1)/(tau*(5*tau+1))
    Q = c**2-m*c*d/n+j*d**2/n**2-nu*d*E
    F = (A+j*b/n**2)*d**2+b*c**2
    return {
        'n': n, 'kappa': kappa, 'nu': nu, 'beta': beta, 'Q': Q,
        'cubics': [E*b**2, E*c*(A+kappa*E), E*d*(A+kappa*E),
                   E*Q, d*Q, F+kappa*E*d**2],
        'restrictions': [
            ('C', {c: 0, d: 0, E: 0}, (A, b),
             b**2*(n**2*A+J*m*b)*(n**2*A+(J+1)*m*b), []),
            ('D', {b: 0, d: 0, E: 0}, (A, c), c**4, []),
            ('E_axis', {b: 0, c: 0, d: 0}, (A, E), A*E**2*(A-beta*E), []),
            ('K', {A: -kappa*E, b: 0}, (c, d, E), E**4,
             [Q*s.prod(pair) for pair in combinations_with_replacement((c, d, E), 2)]),
        ],
    }


def restriction_certificates(L, N, data, parameters, allowed, *, omit_K=False):
    result = []
    for name, substitution, remaining, target, extra in data['restrictions']:
        if omit_K and name == 'K':
            continue
        result_ring, polynomials = mixed_minors_ring(L, N, substitution, remaining, parameters)
        original_count = len(polynomials)
        polynomials += [result_ring.from_expr(s.cancel(value)) for value in extra]
        denominator, _ = homogeneous_membership(polynomials, target, result_ring, remaining, 4)
        assert_denominator_supported(denominator, allowed, parameters)
        result.append({'branch': name, 'target': str(s.factor(target)),
                       'original_mixed_minor_count': original_count,
                       'denominator': str(denominator), 'exact_identity': 'PASS'})
    return result


def verify():
    linear = relations('cusp', 1)
    quadratic = relations('cusp', 2)
    data = linear['data']
    T, J = data['tau'], data['root_shift']
    a, b, c, d, e = data['variables']
    A, E = s.symbols('A E')
    variables = (A, b, c, d, E)
    m, j = 2*J+1, J*(J+1)
    shift = {a: A+j*b/T**4, e: E+j*b/T**2}
    L = linear['matrix'].subs(shift, simultaneous=True).applyfunc(s.factor)
    N = quadratic['matrix'].subs(shift, simultaneous=True).applyfunc(s.factor)
    source_bound = verify_cusp_source_bound(linear, quadratic)
    print('PASS: original relation frames and cusp source bound.', flush=True)

    generic = support_targets(variables, T, J)
    special_values = [-s.Integer(1), s.Rational(1, 3), -s.Rational(1, 3), -s.Rational(1, 2)]
    extra_factor = (T+1)*(3*T-1)*(3*T+1)*(2*T+1)
    assert s.Poly(extra_factor, T).degree() == len(special_values)
    assert len(set(special_values)) == len(special_values)
    assert all(extra_factor.subs(T, value) == 0 for value in special_values)
    base_factor = T*(T-1)*(5*T+1)*m
    allowed = base_factor*extra_factor
    cubic_denominators = cubic_support_memberships(L, variables, (T, J), generic['cubics'])
    for denominator in cubic_denominators:
        assert_denominator_supported(denominator, allowed, (T, J))
    generic_restrictions = restriction_certificates(L, N, generic, (T, J), allowed)
    print('PASS: generic coefficient identities and all denominator factors.', flush=True)

    # These identities have no root-shift denominator; the two actual lines
    # persist throughout the stated parameter chart.
    for root in (J, J+1):
        substitution = {A: -root*m*b/T**4, c: root*d/T**2, E: 0}
        _, polynomials = mixed_minors_ring(L, N, substitution, (b, d), (T, J))
        assert not polynomials

    special_certificates = []
    for value in special_values:
        assert base_factor.subs(T, value) != 0
        specialized_L = L.subs(T, value)
        specialized_N = N.subs(T, value)
        specialized = support_targets(variables, value, J)
        denominators = cubic_support_memberships(specialized_L, variables, (J,), specialized['cubics'])
        for denominator in denominators:
            assert_denominator_supported(denominator, m, (J,))
        exceptional_K = value == -s.Rational(1, 2)
        restrictions = restriction_certificates(specialized_L, specialized_N,
                                               specialized, (J,), m, omit_K=exceptional_K)
        entry = {'tau': str(value), 'cubic_denominators': list(map(str, denominators)),
                 'restriction_certificates': restrictions}
        if exceptional_K:
            # At nu=0 the K-component meets the surviving point P2.  Work
            # over QQ[J,c,d,z]/(z*m-1), not over a J-function field alone.
            _, polynomials = mixed_minors_ring(specialized_L, specialized_N,
                                               {A: 2, b: 0, E: 1}, (c, d), (J,))
            z = s.symbols('z')
            basis = s.groebner([polynomial.as_expr() for polynomial in polynomials]
                               + [specialized['Q'].subs(E, 1), z*m-1],
                               c, d, z, J, order='grevlex')
            assert basis.reduce(c)[1] == basis.reduce(d)[1] == 0
            assert specialized['beta'] == 2
            entry['K_E1'] = {'groebner_basis': list(map(str, basis)),
                              'consequences': ['c=0', 'd=0'],
                              'only_parameter_localizer': 'z*(2*J+1)-1',
                              'remaining_point': 'P2=[2:0:0:0:1]'}
        special_certificates.append(entry)
        print(f'PASS: full J-fibre T={value}.', flush=True)

    return {
        'date': '2026-12-03', 'version': 1,
        'scope': 'Cusp r=1, finite T!=0,1, residual roots J,J+1; m*(5*T+1)!=0',
        'source_bound': source_bound,
        'original_relation_frames': [
            {'degree': degree, 'rank': relation['certificate']['rank'],
             'columns': relation['matrix'].cols,
             'rank_minor': str(relation['certificate']['determinant']),
             'operator_clearing_denominator': str(relation['denominator']),
             'frame_and_operator_denominator_audit': 'PASS'}
            for degree, relation in [(1, linear), (2, quadratic)]
        ],
        'six_curve_targets': list(map(lambda value: str(s.factor(value)), generic['cubics'])),
        'six_curve_generic_denominators': list(map(str, cubic_denominators)),
        'generic_restrictions': generic_restrictions,
        'extra_denominator_zero_fibres': list(map(str, special_values)),
        'special_fibre_certificates': special_certificates,
        'two_residual_line_mixed_minors': 'identically zero, PASS',
        'noncyclic_cover': ['L_J', 'L_(J+1)', 'P0=[1:0:0:0:0]',
                            'P1=[0:0:0:0:1]', 'P2=[3*(T+1)/(T*(5*T+1)):0:0:0:1]'],
        'line_equations': 'E=0, c=k*d/T^2, A=-k*(2*J+1)*b/T^4, k=J,J+1',
        'cubic_condition_bound_after_any_actual_projection': 11,
        'quadric_condition_bound_after_any_actual_projection': 9,
        'claim_status': 'Exact symbolic verification of the stated set-theoretic support cover; no claim about nonreduced thickness.',
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--json', type=Path)
    arguments = parser.parse_args()
    result = verify()
    if arguments.json:
        arguments.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: general cusp residual-root source support, every allowed T and J.')


if __name__ == '__main__':
    main()
