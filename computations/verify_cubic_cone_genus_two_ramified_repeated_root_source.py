#!/usr/bin/env python3
"""Direct repeated-root source bounds and the h=0 noncyclic support.

2026-12-03 / v1.  Node: all finite nonzero r; cusp: the normalized r=1
chart.  D3 lies in c=d=0 for every h; source mu<=2 for h!=0.  At h=0,
two independent cubics and a three-concurrent-line/one-point D2 cover
supply the inputs to the centre-evaluation exclusion without a mu<=2
assumption.  Only original relation identities are used.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_repeated_root_relations import relations
from cubic_cone_genus_two_ramified_residual_root_support import (
    assert_denominator_supported, cubic_support_memberships,
    homogeneous_membership, mixed_minors_ring,
)


def verify_source_bound(kind, linear=None, quadratic=None):
    linear = linear or relations(kind, 1)
    quadratic = quadratic or relations(kind, 2)
    data = linear['data']
    r, lam, h = data['r'], data['parameter'], data['root']
    n = data['constants'][0]
    a, b, c, d, e = data['variables']
    A, E = s.symbols('A E')
    L, N = linear['matrix'], quadratic['matrix']
    change = s.eye(4)
    if kind == 'node':
        change[2, 1], change[2, 3] = (1+r**3)/r, r
        PL = change*L
        M = (-PL[:, 1]).row_join(-PL[:, 3]/lam**2).row_join(PL[:, 2]).row_join(PL[:, 0])
    else:
        T = data['tau']
        change[2, 1] = change[2, 3] = 1
        PL = change*L
        M = PL[:, 0].row_join((PL[:, 2]-PL[:, 3])/(2*T*T)).row_join(PL[:, 1]).row_join(2*PL[:, 2]/T**2)
    M = M.subs({a: A+h*h*b/n**2, e: E+h*h*b/n}, simultaneous=True).applyfunc(s.factor)
    assert (M[:, 0]-s.Matrix([d, 0, 0, -c])).is_zero_matrix
    delta = data['tau']-r
    assert (M[:, 1]-s.Matrix([2*h*b, 0, delta*E, n*A-E])).applyfunc(s.cancel).is_zero_matrix
    assert s.factor(M.extract((0, 2), (0, 1)).det()-delta*d*E) == 0
    assert s.factor(M.extract((2, 3), (0, 1)).det()-delta*c*E) == 0

    if kind == 'node':
        expected = [-lam**2*r**2*b, r**3*(lam-1)*d, lam*r**3*(lam+1)*c]
        coefficient = lam**3*r**2
        assert s.factor(M[1, 3].subs(b, 0)-coefficient*(r*A+lam*E)) == 0
        candidate = {a: -lam/r, b: 0, c: 0, d: 0, e: 1}
        point = {A: -lam/r, b: 0, c: 0, d: 0, E: 1}
        last = s.factor(M.extract((2, 3), (1, 3)).det().subs(point))
        assert s.factor(last+r*(lam-1)**2*(lam+1)**2*(lam**2+r**3)) == 0
        columns, rows = (3, 1), (1, 2)
        witness = s.factor(L[:, columns[0]].row_join(N[:, columns[1]]).extract(rows, (0, 1)).det().subs(candidate))
        assert s.factor(witness-lam**5*r**2*(lam+1)**2) == 0
        parameter_exception = 'lambda^2+r^3=0'
    else:
        expected = [4*T*T*b, (T-1)*d, -4*T**3*c]
        assert s.factor(M[1, 3].subs(b, 0)+4*T**3*(T*A+E)) == 0
        point = {A: -1/T, b: 0, c: 0, d: 0, E: 1}
        last = s.factor(M.extract((2, 3), (1, 3)).det().subs(point))
        assert s.factor(last-4*T*(T-1)**2*(2*T+1)) == 0
        candidate = {T: -s.Rational(1, 2), a: 2, b: 0, c: 0, d: 0, e: 1}
        columns, rows = (2, 2), (1, 2)
        witness = s.factor(L[:, columns[0]].row_join(N[:, columns[1]]).extract(rows, (0, 1)).det().subs(candidate))
        assert witness == -s.Rational(1, 16)
        parameter_exception = 'T=-1/2'
    for actual, wanted in zip((M[1, 2], M[2, 2], M[0, 3].subs({b: 0, d: 0})), expected):
        assert s.factor(actual-wanted) == 0
    # For h!=0 the first two minor implications force b=d=0; R4 then
    # forces c=0.  They have only already excluded factors.
    for target, minor in [
        (b*b, M.extract((0, 1), (1, 2)).det()),
        (d*d, M.extract((0, 2), (0, 2)).det().subs(b, 0)),
        (c*c, M.extract((0, 3), (0, 3)).det().subs({b: 0, d: 0})),
    ]:
        ratio = s.cancel(minor/target)
        assert ratio != 0
        for part in s.fraction(ratio):
            assert_denominator_supported(part, h*data['excluded'], data['parameters'])
    return {'kind': kind, 'all_h_D3_cover': 'c=d=0', 'source_mu_bound_for_h_nonzero': 2,
            'linear_rank_one_parameter_exception': parameter_exception,
            'quadratic_witness': {'linear_column': columns[0], 'quadratic_column': columns[1],
                                  'rows': list(rows), 'value': str(witness)},
            'original_relation_frames': [{'degree': degree,
                'rank_minor': str(s.factor(relation['certificate']['determinant'])),
                'original_maximal_minor_recomputed': relation['certificate']['original_maximal_minor_recomputed']}
                for degree, relation in [(1, linear), (2, quadratic)]]}


def verify_zero_root(kind):
    linear, quadratic = relations(kind, 1, root=0), relations(kind, 2, root=0)
    data = linear['data']
    L, N = linear['matrix'], quadratic['matrix']
    a, b, c, d, e = data['variables']
    parameters, allowed = data['parameters'], data['excluded']
    n, rho, sigma, eta, zeta = data['constants']
    if kind == 'node':
        r, lam = parameters
        kappa = lam/r
        nu = -lam*(lam-1)*(lam**2+r**3)/r**3
        assert s.factor(sigma.subs(lam, -r**3)+(r**6-1)**2/r**8) == 0
    else:
        T = data['tau']
        kappa, nu = 1/T, (T-1)*(2*T+1)/T**2
        assert sigma.subs(T, -s.Rational(1, 5)) != 0
    Q, ell = c*c-nu*d*e, n*rho*a-sigma*e
    chart_certificates = []
    for label, matrix, targets in [
        ('E_nonzero', L, [e*b*c, e*b*d, e*c*(a+kappa*e), e*d*(a+kappa*e), e*Q, b*e*ell]),
        ('E_zero', L.subs(e, 0), [a*d*d, b*c*c, d*c*c]),
    ]:
        denominators = cubic_support_memberships(matrix, data['variables'], parameters, targets)
        for denominator in denominators:
            assert_denominator_supported(denominator, allowed, parameters)
        chart_certificates.append({'chart': label, 'targets': list(map(str, targets)),
                                   'denominators': list(map(str, denominators))})
    restriction_certificates = []
    for label, substitution, remaining, target, extra in [
        ('D', {b: 0, d: 0, e: 0}, (a, c), c**4, []),
        ('E_axis', {b: 0, c: 0, d: 0}, (a, e), a*e*e*ell, []),
        ('K_c', {a: -kappa*e, b: 0}, (c, d, e), c*e**3,
         [Q*s.prod(pair) for pair in combinations_with_replacement((c, d, e), 2)]),
        ('K_d', {a: -kappa*e, b: 0}, (c, d, e), d*e**3,
         [Q*s.prod(pair) for pair in combinations_with_replacement((c, d, e), 2)]),
    ]:
        ring, polynomials = mixed_minors_ring(L, N, substitution, remaining, parameters)
        polynomials += [ring.from_expr(s.cancel(value)) for value in extra]
        denominator, _ = homogeneous_membership(polynomials, target, ring, remaining, 4)
        assert_denominator_supported(denominator, allowed, parameters)
        restriction_certificates.append({'branch': label, 'target': str(target), 'denominator': str(denominator)})
    # Keeping the entire line C avoids every nonessential denominator in
    # its mixed-minor restriction and is sufficient for the quadric bound.
    H0 = data['H']
    assert not H0.has(data['normalization_variable'])
    substitution = dict(zip(data['variables'], data['inputs']))
    assert s.factor(H0.subs(substitution, simultaneous=True)) == 0
    assert s.factor(s.Poly(s.expand(H0), *data['variables']).coeff_monomial(a*a*d)-n*n) == 0
    return {'kind': kind, 'root': 0, 'cubic_memberships': chart_certificates,
            'mixed_memberships': restriction_certificates,
            'noncyclic_cover': ['L={a=c=e=0}', 'B={c=d=ell=0}', 'C={c=d=e=0}', 'P1=[0:0:0:0:1]'],
            'three_lines_concurrent_at': '[0:1:0:0:0]',
            'quadratic_condition_bound': 8, 'cubic_condition_bound': 11,
            'two_independent_original_cubic_annihilators': 'F and H0; a^2*d coefficient of H0 equals n^2!=0',
            'rho_zero_and_nu_zero_retained': True,
            'all_centre_input': 'Together with D3-plane and actual-window module identification, cubic centre evaluation excludes h=0.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = {'date': '2026-12-03', 'version': 1, 'source_bounds': [], 'zero_root_support': []}
    for kind in ('node', 'cusp'):
        result['source_bounds'].append(verify_source_bound(kind))
        result['zero_root_support'].append(verify_zero_root(kind))
        print(f'PASS: {kind} repeated-root source bounds and h=0 support.', flush=True)
    if args.json:
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: all finite repeated-root source bounds and both h=0 branches.')


if __name__ == '__main__':
    main()
